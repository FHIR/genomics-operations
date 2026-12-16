"""Compute MolecConseq records for structural variants already in Mongo (not TCGA patients,
whose records come from the synthetic data generator).

Rules, per SV x gene:
- genes: the server's find-the-gene on the SV +/- 5 kb (windows of at most 10 Mb); for an inversion,
  only genes with a breakpoint within 5 kb (a gene wholly inside one is intact);
- VEP (Ensembl REST, the record's build, RefSeq transcripts) on the SV clipped to the gene +/- 5 kb,
  sent as a VCF line with a symbolic allele; a CNV is sent as DEL (CN < 2) or DUP (CN > 2);
- keep that gene's transcripts only: the MANE one (else VEP's canonical), plus the transcript with
  the worst consequence if different;
- no HGVS; source = VEP; loss_of_function_variant when a consequence is on LOF_TERMS
  (feature_truncation only together with coding_sequence_variant).

Skipped: germline records with GT ./. ; CNVs with CN missing or 2; SVs that already have
MolecConseq records (so a rerun inserts only what's new).

Usage (from the repo root, with secrets.env sourced):
    python utilities/backfill_sv_consequences.py --out <file.json>            # dry run
    python utilities/backfill_sv_consequences.py --out <file.json> --write    # insert into MongoDB
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from collections import Counter
from pathlib import Path

import pymongo
import requests

FIND_THE_GENE = "https://fhir-gen-ops.herokuapp.com/utilities/find-the-gene"
VEP = {"GRCh37": "https://grch37.rest.ensembl.org", "GRCh38": "https://rest.ensembl.org"}
PAD = 5000
WINDOW = 10_000_000
SO = "http://sequenceontology.org"
LOF_TERMS = {"transcript_ablation", "feature_truncation", "feature_ablation", "exon_loss_variant", "stop_gained",
             "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "start_lost", "stop_lost"}
LOF = [{"system": SO, "code": "SO:0002054", "display": "loss_of_function_variant"}]

ACCESSION = {
    "GRCh37": ["NC_000001.10", "NC_000002.11", "NC_000003.11", "NC_000004.11", "NC_000005.9", "NC_000006.11",
               "NC_000007.13", "NC_000008.10", "NC_000009.11", "NC_000010.10", "NC_000011.9", "NC_000012.11",
               "NC_000013.10", "NC_000014.8", "NC_000015.9", "NC_000016.9", "NC_000017.10", "NC_000018.9",
               "NC_000019.9", "NC_000020.10", "NC_000021.8", "NC_000022.10", "NC_000023.10", "NC_000024.9"],
    "GRCh38": ["NC_000001.11", "NC_000002.12", "NC_000003.12", "NC_000004.12", "NC_000005.10", "NC_000006.12",
               "NC_000007.14", "NC_000008.11", "NC_000009.12", "NC_000010.11", "NC_000011.10", "NC_000012.12",
               "NC_000013.11", "NC_000014.9", "NC_000015.10", "NC_000016.10", "NC_000017.11", "NC_000018.10",
               "NC_000019.10", "NC_000020.11", "NC_000021.9", "NC_000022.11", "NC_000023.11", "NC_000024.10"],
}

session = requests.Session()
CACHE: Path


def request(method: str, url: str, **kw) -> requests.Response:
    for attempt in range(6):
        try:
            r = session.request(method, url, timeout=120, **kw)
        except requests.RequestException:
            time.sleep(2 ** attempt)
            continue
        if r.status_code in (429, 500, 502, 503, 504):
            time.sleep(float(r.headers.get("Retry-After", 2 ** attempt)))
            continue
        if not r.ok:
            raise requests.HTTPError(f"{r.status_code} {r.text[:300]}", response=r)
        return r
    raise RuntimeError(f"{method} {url} failed after retries")


def cached(kind: str, key, fetch):
    path = CACHE / kind / (hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()[:24] + ".json")
    if path.exists():
        return json.loads(path.read_text())
    value = fetch()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))
    return value


def accession(build: str, chrom: str) -> str:
    c = chrom.removeprefix("chr")
    return ACCESSION[build][({"X": 23, "Y": 24}.get(c) or int(c)) - 1]


def genes_in(build: str, chrom: str, low: int, high: int) -> dict:
    """Genes intersecting [low, high) (0-based), keyed by HGNC id."""
    out = {}
    for lo in range(max(low, 0), high, WINDOW):
        rng = f"{accession(build, chrom)}:{lo}-{min(lo + WINDOW, high)}"
        for g in cached("genes", rng, lambda rng=rng: request("GET", FIND_THE_GENE, params={"range": rng}).json()):
            out[g["geneId"]] = g
    return out


def consequence_ranks(build: str) -> dict:
    def fetch():
        r = request("GET", f"{VEP[build]}/info/variation/consequence_types", params={"rank": 1},
                    headers={"Accept": "application/json"})
        return {c["SO_term"]: [c["SO_accession"], int(c["consequence_ranking"])] for c in r.json()}
    return cached("ensembl", ["consequence_types", build], fetch)


def vep(build: str, lines: list[str]) -> dict:
    out = {}
    for i in range(0, len(lines), 200):
        batch = lines[i:i + 200]

        for res in cached("vep", [build, batch], lambda batch=batch: vep_post(build, batch)):
            out[res["id"]] = res
    return out


def vep_post(build: str, batch: list[str]) -> list:
    """VEP rejects a whole batch over one bad line: split until the bad line is isolated, then skip it."""
    try:
        return request("POST", f"{VEP[build]}/vep/homo_sapiens/region", params={"refseq": 1, "canonical": 1},
                       headers={"Content-Type": "application/json", "Accept": "application/json"},
                       json={"variants": batch}).json()
    except requests.HTTPError as exc:
        if exc.response is None or exc.response.status_code != 400:
            raise
        if len(batch) == 1:
            print(f"  VEP rejected: {batch[0]}: {str(exc)[:200]}")
            return []
        mid = len(batch) // 2
        return vep_post(build, batch[:mid]) + vep_post(build, batch[mid:])


def sv_type(v: dict) -> str | None:
    if v["SVTYPE"] != "CNV":
        return v["SVTYPE"]
    cn = v.get("CN")
    if cn is None or cn == 2:
        return None
    return "DEL" if cn < 2 else "DUP"


def unversioned(acc: str) -> str:
    return acc.split(".")[0]


def main() -> int:
    global CACHE
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="where to write the computed records (JSON)")
    ap.add_argument("--cache", default=".cache/sv_backfill")
    ap.add_argument("--write", action="store_true", help="insert the records into MongoDB")
    args = ap.parse_args()
    CACHE = Path(args.cache)

    db = pymongo.MongoClient(os.environ["MONGO_URI"])[os.environ.get("MONGO_DB") or "FHIRGenomicsData"]
    svs = list(db.Variants.find({"SVTYPE": {"$exists": True}, "patientID": {"$not": {"$regex": "^TCGA-"}}}))
    done = set(db.MolecConseq.distinct("variantID", {"variantID": {"$in": [v["_id"] for v in svs]}}))
    skipped = Counter()

    # one VEP line per SV x gene, grouped by build
    jobs = {}  # line id -> (sv, gene)
    lines = {"GRCh37": [], "GRCh38": []}
    for v in svs:
        if v["_id"] in done:
            skipped["already has MolecConseq"] += 1
            continue
        if v.get("genomicSourceClass") == "germline" and v.get("GT") == "./.":
            skipped["germline ./."] += 1
            continue
        t = sv_type(v)
        if t is None:
            skipped["CNV with CN missing or 2"] += 1
            continue
        build, chrom = v["genomicBuild"], v["CHROM"].removeprefix("chr")
        # Mongo SV records: POS = VCF POS - 1 (VCF POS for INS), END = VCF INFO END
        vcf_pos = v["POS"] if t == "INS" else v["POS"] + 1
        end = max(v.get("END") or vcf_pos, vcf_pos)
        for gid, g in genes_in(build, v["CHROM"], vcf_pos - 1 - PAD, end + PAD).items():
            coords = g.get(f"build{build[-2:]}Coordinates")
            if not coords:
                continue
            gs, ge = (int(x) for x in coords.split(":")[1].split("-"))
            w0, w1 = gs + 1 - PAD, ge + PAD  # gene +/- 5 kb, 1-based inclusive
            if t == "INS":
                pos, stop = vcf_pos, vcf_pos
            else:  # the affected bases are vcf_pos+1 .. end; clip them to the window
                first, last = max(vcf_pos + 1, w0), min(end, w1)
                if first > last:
                    continue
                if t == "INV" and not (w0 <= vcf_pos + 1 <= w1 or w0 <= end <= w1):
                    skipped["SV x gene: gene wholly inside an inversion"] += 1
                    continue
                pos, stop = first - 1, last
            lid = f"{v['_id']}:{g['geneSymbol']}"
            jobs[lid] = (v, g)
            lines[build].append(f"{chrom} {pos} {lid} N <{t}> . . SVTYPE={t};END={stop}")

    results = {}
    for build, ls in lines.items():
        if ls:
            results.update(vep(build, ls))

    records, per_type = [], Counter()
    for lid, (v, g) in jobs.items():
        ranks = consequence_ranks(v["genomicBuild"])
        tx = set(g["transcripts"]) | {unversioned(t) for t in g["transcripts"]}
        mane = set(g.get("MANE") or []) | {unversioned(t) for t in g.get("MANE") or []}
        tcs = [t for t in results.get(lid, {}).get("transcript_consequences", [])
               if t.get("transcript_id", "").startswith(("NM_", "XM_", "NR_", "XR_"))
               and (t["transcript_id"] in tx or unversioned(t["transcript_id"]) in tx)]
        if lid not in results:
            skipped["SV x gene rejected by VEP"] += 1
            continue
        if not tcs:
            skipped["SV x gene: VEP returned none of the gene's transcripts"] += 1
            continue

        def is_mane(t):
            return t["transcript_id"] in mane or unversioned(t["transcript_id"]) in mane

        def rank(t):
            return min(ranks.get(c, ["", 999])[1] for c in t["consequence_terms"])
        primary = next((t for t in tcs if is_mane(t)), None) or next((t for t in tcs if t.get("canonical")), None)
        worst = min(tcs, key=lambda t: (rank(t), not is_mane(t), not t["transcript_id"].startswith("NM_"),
                                        not t.get("canonical")))
        chosen = [primary] if primary else []
        if not primary or worst["transcript_id"] != primary["transcript_id"]:
            chosen.append(worst)
        for t in chosen:
            terms = t["consequence_terms"]
            c = {"patientID": v["patientID"], "variantID": v["_id"], "transcriptRefSeq": t["transcript_id"],
                 "MANE": is_mane(t), "source": "VEP",
                 "featureConsequence": [{"system": SO, "code": ranks.get(term, [""])[0], "display": term} for term in terms],
                 "impact": t.get("impact")}
            lof = {x for x in terms if x in LOF_TERMS}
            if "feature_truncation" in lof and "coding_sequence_variant" not in terms:
                lof.discard("feature_truncation")
            if lof:
                c["functionalEffect"] = LOF
            records.append(c)
            per_type[(v["SVTYPE"], t.get("impact"), bool(lof))] += 1

    Path(args.out).write_text(json.dumps(records, indent=1, default=str))
    print(f"SVs: {len(svs)}; SV x gene: {len(jobs)}; records: {len(records)} for "
          f"{len({r['variantID'] for r in records})} SVs; written to {args.out}")
    for k, n in skipped.items():
        print(f"  skipped {k}: {n}")
    for (svtype, impact, lof), n in sorted(per_type.items(), key=str):
        print(f"  {svtype:4} {impact:9} {'LOF' if lof else '   '} {n}")
    if args.write:
        print("inserted", len(db.MolecConseq.insert_many(records).inserted_ids) if records else 0)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Add Reactome links to the TCGA pathway diagrams in public/data/pathways/.

Each pathway file gets a `reactome` field: the Reactome pathway its diagram header links to.
Each drawn gene (`inDiagram: true`) gets a `reactome` field: the Reactome pathway the gene
panel links to, the most specific one that contains the gene and sits within the pathway's
Reactome scope (below). A gene with no such pathway gets no field, and no link.

Choosing a gene's pathway:
- Candidates are Reactome's lowest-level pathways containing the gene's protein, plus any
  higher-level pathway named after the gene (e.g. "Signaling by EGFR", above "GRB2 events in
  EGFR signaling"), kept only if the pathway or one of its ancestors is in the TCGA pathway's
  scope.
- Pathways about normal biology are preferred to disease pathways (e.g. a mutant's variant).
- Then a pathway named after the gene (e.g. "Signaling by EGFR" for EGFR) is preferred.
- Then the one sharing the most genes with the TCGA diagram wins, so the link opens on the most
  familiar context; ties go to the lower Reactome ID.

Data: Reactome's bulk download files (pathway names, hierarchy, and UniProt to pathway, at the
lowest level and at all levels), with gene symbols mapped to UniProt accessions by the HGNC complete set. The Reactome
release number comes from ContentService. A few downloads; nothing is cached between runs.

Run by hand from the mtb-app folder, then review the git diff of the pathway files:
    python scripts/build_reactome_links.py

Rerun only when the pathway files change: Reactome IDs are stable across releases.
Uses only the Python standard library. Reactome data: CC BY 4.0 (https://reactome.org/license).
"""

import csv
import io
import json
import re
import sys
import time
import urllib.request
from collections import defaultdict
from datetime import date
from pathlib import Path

PATHWAYS_DIR = Path(__file__).resolve().parent.parent / "public" / "data" / "pathways"
REACTOME_DOWNLOAD = "https://reactome.org/download/current"
REACTOME_VERSION_URL = "https://reactome.org/ContentService/data/database/version"
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
DISEASE_ROOT = "R-HSA-1643685"  # Reactome's top-level "Disease" pathway
# Reactome refuses Python's default user agent
HEADERS = {"User-Agent": "mtb-app-reactome-links/1.0"}
ATTEMPTS = 5

# TCGA pathway id -> (header link stId, scope stIds). MYC has no Reactome pathway, so no links.
# RTK/RAS: RAS sits under MAPK family signaling, not under the receptor tyrosine kinases.
# PI3K: the header opens the cancer pathway; genes link to the normal AKT and mTOR pathways too.
REACTOME_SCOPES = {
    "rtk-ras": ("R-HSA-9006934", ["R-HSA-9006934", "R-HSA-5683057"]),
    "pi3k": ("R-HSA-2219528", ["R-HSA-2219528", "R-HSA-1257604", "R-HSA-165159"]),
    "cell-cycle": ("R-HSA-1640170", ["R-HSA-1640170"]),
    "tp53": ("R-HSA-3700989", ["R-HSA-3700989"]),
    "nrf2": ("R-HSA-9755511", ["R-HSA-9755511"]),
    "wnt": ("R-HSA-195721", ["R-HSA-195721"]),
    "notch": ("R-HSA-157118", ["R-HSA-157118"]),
    "hippo": ("R-HSA-2028269", ["R-HSA-2028269"]),
    "tgf-beta": ("R-HSA-9006936", ["R-HSA-9006936"]),
}


def download(url):
    """The text at `url`, retrying network errors and timeouts."""
    request = urllib.request.Request(url, headers=HEADERS)
    for attempt in range(ATTEMPTS):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read().decode("utf-8")
        except OSError:
            if attempt == ATTEMPTS - 1:
                raise
            time.sleep(10 * (attempt + 1))


def tsv_rows(url):
    return [row for row in csv.reader(io.StringIO(download(url)), delimiter="\t") if row]


class Reactome:
    """Human pathways, their hierarchy, and which proteins each lowest-level pathway contains."""

    def __init__(self):
        self.names = {row[0]: row[1] for row in tsv_rows(f"{REACTOME_DOWNLOAD}/ReactomePathways.txt") if row[2] == "Homo sapiens"}
        self.parents = defaultdict(set)
        for parent, child in tsv_rows(f"{REACTOME_DOWNLOAD}/ReactomePathwaysRelation.txt"):
            if child in self.names:
                self.parents[child].add(parent)
        self.lowest_of = defaultdict(set)  # UniProt accession -> lowest-level pathways
        for row in tsv_rows(f"{REACTOME_DOWNLOAD}/UniProt2Reactome.txt"):
            if row[1] in self.names:
                self.lowest_of[row[0].split("-")[0]].add(row[1])  # isoform accessions count as the protein
        self.all_of = defaultdict(set)  # UniProt accession -> pathways at every level
        self.proteins_in = defaultdict(set)  # pathway -> UniProt accessions, at every level
        for row in tsv_rows(f"{REACTOME_DOWNLOAD}/UniProt2Reactome_All_Levels.txt"):
            accession, st_id = row[0].split("-")[0], row[1]
            if st_id in self.names:
                self.all_of[accession].add(st_id)
                self.proteins_in[st_id].add(accession)
        self._lineage = {}

    def lineage(self, st_id):
        """The pathway and all its ancestors."""
        if st_id not in self._lineage:
            found = {st_id}
            for parent in self.parents.get(st_id, ()):
                found |= self.lineage(parent)
            self._lineage[st_id] = found
        return self._lineage[st_id]


def hgnc_uniprot():
    """Approved gene symbol -> UniProt accessions, from the HGNC complete set."""
    rows = list(csv.DictReader(io.StringIO(download(HGNC_URL)), delimiter="\t"))
    return {row["symbol"]: [acc for acc in row["uniprot_ids"].split("|") if acc] for row in rows}


def choose_pathway(symbol, accessions, scope, diagram_genes, reactome, symbol_of):
    named = re.compile(rf"(?<![A-Za-z0-9]){re.escape(symbol)}(?![A-Za-z0-9])")
    candidates = {
        st_id for accession in accessions
        for st_id in reactome.lowest_of.get(accession, set()) | {
            st_id for st_id in reactome.all_of.get(accession, ()) if named.search(reactome.names[st_id])
        }
        if reactome.lineage(st_id) & set(scope)
    }
    if not candidates:
        return None

    def rank(st_id):
        genes = {symbol_of.get(accession) for accession in reactome.proteins_in[st_id]}
        return (
            DISEASE_ROOT in reactome.lineage(st_id),
            not named.search(reactome.names[st_id]),
            -len(genes & diagram_genes),
            int(st_id.split("-")[-1]),
        )

    best = min(candidates, key=rank)
    return {"stId": best, "name": reactome.names[best]}


def main():
    release = download(REACTOME_VERSION_URL).strip()
    reactome = Reactome()
    uniprot_of = hgnc_uniprot()
    symbol_of = {accession: symbol for symbol, accessions in uniprot_of.items() for accession in accessions}
    retrieved = date.today().isoformat()
    index = json.loads((PATHWAYS_DIR / "index.json").read_text(encoding="utf-8"))
    for entry in index["pathways"]:
        file_path = PATHWAYS_DIR / entry["file"]
        pathway = json.loads(file_path.read_text(encoding="utf-8"))
        pathway.pop("reactome", None)
        for gene in pathway["genes"]:
            gene.pop("reactome", None)
        drawn = [gene for gene in pathway["genes"] if gene.get("inDiagram")]
        scope_entry = REACTOME_SCOPES.get(pathway["id"])
        if scope_entry:
            header_id, scope = scope_entry
            pathway["reactome"] = {"stId": header_id, "name": reactome.names[header_id], "release": release, "retrieved": retrieved}
            diagram_genes = {gene["symbol"] for gene in drawn}
            unlinked = []
            for gene in drawn:
                chosen = choose_pathway(gene["symbol"], uniprot_of.get(gene["symbol"], []), scope, diagram_genes, reactome, symbol_of)
                if chosen:
                    gene["reactome"] = chosen
                else:
                    unlinked.append(gene["symbol"])
            print(f"{pathway['id']}: {len(drawn) - len(unlinked)} of {len(drawn)} drawn genes linked; no link: {', '.join(unlinked) or 'none'}", file=sys.stderr)
        else:
            print(f"{pathway['id']}: no Reactome pathway, no links", file=sys.stderr)
        file_path.write_text(json.dumps(pathway, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()

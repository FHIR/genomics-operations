# How a case synthesis is made

This folder holds the case syntheses shown on the mtb-app's **AI Synthesis** tab, one Markdown file per patient, named `<MRN>.md`. This README describes how they are written, so that they can be revised, and written again when a patient's data changes, the same way each time.

## 1. Purpose and scope

A synthesis brings one patient's clinical record and genomic findings together into a short brief for a molecular tumor board. It covers who the patient is and where they are in treatment, what the tumor's genomic findings mean, what's missing, and which treatment options and clinical trials the evidence supports.

- It is a **research demonstration** on synthetic patients and is **not for clinical use**. Every synthesis says so at the top.
- It reports what labels, knowledge bases and guidelines support for this patient, and may recommend for or against an option when the evidence supports doing so.
- For the demo, syntheses are written in advance, not generated live. The tab's Generate button shows a short progress display (`SynthesisView.tsx`) and then loads the stored file (`synthesisService.ts`). A live AI call could later replace `fetchSynthesis` without changing the tab.
- A patient with no file here shows "Synthesis not available for this patient in the demo."
- Every patient in the app's case list gets a synthesis, including patients whose cases wouldn't usually be brought to a tumor board (e.g. localized disease after surgery). For those, Reason for visit states the decision the record points to, such as surveillance or adjuvant therapy.

Current files: `HCC1143.md`, `L2345.md`, `MRN1234.md`, `TCGA-DD-A1EH.md`.

## 2. Inputs

Everything in a synthesis should come from the following sources, the same data the app shows on its other tabs. Use only what would be available for a real patient. What describes how the demo data was built is not an input: the scenario notes in `clinical-data/<MRN>/`, and for patients built by the synthetic data generator (the TCGA-derived lung and colorectal patients), its case catalog, build notes and run reports. The case catalog lists each patient's key findings and implications, so reading it would mean taking the answers instead of deriving them.

| Input | Where it comes from | Used for |
|---|---|---|
| Clinical record | The patient's record on the clinical FHIR server (the Case Summary and Imaging tabs). For the original cases, the bundle is also in `clinical-data/<MRN>/<MRN>-transaction-bundle.json`; for generated patients, read it from the server | Case summary, current status, prior treatment, information gaps |
| Tumor biomarkers | The record's tumor mutational burden (TMB), microsatellite instability (MSI), PD-L1, mismatch-repair (MMR) IHC and tumor markers, where present | Tissue-agnostic options (§2.3), immunotherapy, information gaps |
| Genetic reports | The bundle's genomic reports, with their reported variants and implications (the Reported variants card) | Genomic findings as reported by the lab |
| Genomic data | The genomics server's operations (the Genomics Explorer tab), for the genes in §2.1 | Genomic findings and their evidence |
| Co-occurrence evidence | `public/data/CIViC_Cooccurrence_KB.csv` | Combination therapy for co-occurring alterations |
| Cancer genes | `public/data/OncoKB_CancerGeneList.tsv` | Which genes to search for cancer drivers, and each gene's role (§2.5) |

### 2.1 Which genes to search

The presets named below are the Explorer's; the same genes can be searched by calling the operations in §2.4 directly.

**Minimum, for every synthesis:**

- **Reported genes:** the genes of the patient's reported variants (the Explorer's Reported genes preset).
- **Gene lists:** every gene list in `public/data/MTB_KB_GeneLists.csv` for the patient's diagnosis (the Explorer's Actionable Gene List and Extended Gene List presets). Hepatocellular carcinoma has only an Extended Gene List. The ACMG Secondary Findings list is not part of the minimum.
- **Always-search genes:** the tumor-agnostic list in §2.3, searched for every patient whatever the tumor type.

### 2.2 Searching beyond the minimum

The minimum is a floor, not a ceiling. Whoever writes the synthesis (person or AI) is empowered to query any part of the patient's genome, as often and as widely as they judge necessary, guided by the literature, labels, trials, guidelines and clinical reasoning. The operations in §2.4 can be called directly, for any range in the patient's genome build; no further permission is needed. There is no limit on the number of queries or how much of the genome they cover; the only stopping rule is the loop below. Every query goes in the search log (below), which records why it was made but is not a gate on making it.

**The loop.** Gathering findings and looking up evidence (§4, steps 2–8) repeat until they stop raising new questions:

1. Search the minimum genes.
2. Read the evidence for what was found and for the patient's disease setting: drug labels, CIViC, guidelines, the literature, and trials.
3. Note every genomic question the evidence raises. For example, a resistance mechanism the literature describes after the patient's current therapy, or a trial's genomic eligibility criteria.
4. Query the genome to answer each question. Add any new finding to the genomic findings and go back to step 2.
5. Stop when the evidence raises no question that hasn't been queried.

**What can be queried.** Not only whole genes:

| Question | How |
|---|---|
| Any variant in a gene | `get-feature-coordinates` for the gene's range, then the simple and structural variant searches |
| A specific variant (e.g. EGFR C797S) | `normalize-variant` to get its canonical form, then `$find-subject-specific-variants` |
| A region (e.g. MET exon 14 splice sites, the TERT promoter) | The variant searches over that range |
| A structural event (fusion partner, copy-number change) | `$find-subject-structural-intersecting-variants` over each partner gene |
| A class of variant (e.g. frameshifts) | Search the gene, then filter by `$find-subject-molecular-consequences` |

Some questions can't be answered from variants: MSI, TMB, protein expression (IHC), or fusions confirmed by RNA testing. Unless the record has them, they go under Information gaps.

**Not found vs. not tested.** A search that returns nothing doesn't by itself mean the finding is absent. Call `$find-study-metadata` with the same `ranges` as the search. For each of the patient's tests it returns:

- the test date, specimen and **genome build** (search with coordinates in that build)
- the **variant types** (`dnaChangeType`) the test can detect. A test without CNV or structural variant types can't rule out an amplification or fusion.
- **`regionStudied`**: the parts of the range the test studied
- **`uncallableRegions`**: the parts of the range where the test couldn't make a call

A finding is **absent** only if its location is within a studied region, not within an uncallable region, and covered by a test that detects that variant type. Otherwise it's **not tested** (or not callable), and goes under Information gaps.

A genetic report's region studied can be narrower than the test. For example, a whole-exome test whose report covers only a 228-gene panel. Use `$find-study-metadata` for what the test studied, and the report for what it reported. A test's studied regions can also be narrower than its genes: a panel that studied only MET's exons can rule out an exon 14 point mutation but not an intronic splice-site variant outside the studied regions.

**Tests that can't be tied to the record.** If a tumor test's specimen or date doesn't match a specimen or procedure in the clinical record (e.g. a test dated years before the diagnosis), its acquired findings can't be assumed to come from this tumor. Report them under Genomic findings as unconfirmed, and under Information gaps ask for the specimen to be confirmed. Don't base a treatment option on them alone.

**Variant types the server doesn't hold.** If a report includes a variant type that the test's `dnaChangeType` on the server doesn't list (e.g. a fusion), the report is the only source for it. That's not a disagreement to reconcile. Use the reported finding as recorded, partner genes included, and note that it couldn't be checked against the genomic data.

**Copy number recorded only for large changes.** Some tests record copy-number changes only for high-level gains and deep (two-copy) losses. Low-level gains and single-copy losses then aren't in the data and can't be ruled out. If the patient's copy-number records include only large changes, say so where it matters (e.g. a tumor suppressor with one hit, where a single-copy loss would make a second).

**Search log.** Every lookup is recorded in a companion file, `<MRN>.searches.md`, next to the synthesis: genome queries, and also label, CIViC, ClinVar, trial and literature lookups. The app doesn't show it. Each entry gives:

- what was queried (gene, variant, or range and build; or the source and search terms)
- why (the minimum list, or the label, trial, guideline or paper that raised it)
- the result, and the date

The References section's "Genes searched" line summarizes the log.

### 2.3 Always-search genes (tumor-agnostic)

The loop in §2.2 starts from the patient's tumor type and findings, so it can miss an option that depends only on a genomic finding. For example, suppose a trial enrolls any tumor type with a CFTR frameshift. Nothing about a lung cancer patient leads to CFTR. Disease-based trial searches won't surface it, and CFTR isn't on any gene list. The patient's CFTR frameshift would only be found if CFTR were searched for everyone.

So these options are found from the other direction, and their genes are kept on a list searched for every patient:

1. **Find tumor-agnostic options:** FDA tissue-agnostic approvals, and recruiting ClinicalTrials.gov trials open to any solid tumor (or any cancer) whose eligibility rests on a genomic finding (basket and biomarker-driven trials).
2. **Pull out the genes and what's required:** gene, variant class (e.g. "frameshift", "fusion", "V600E"), and origin if specified (somatic or germline).
3. **Add them to the list below**, each with its source and the date checked. Remove entries whose approval is withdrawn or whose trial has stopped recruiting.
4. **When writing a synthesis**, search every gene on the list. A match counts only if it meets the entry's variant class and origin. A germline CFTR variant doesn't meet a trial for somatic frameshifts.

The list is refreshed before a batch of syntheses is written. A tumor-agnostic option found while working on one patient (in a trial search, say) is added to the list then, so it is searched for every later patient as well.

| Gene | Required finding | Source | Checked |
|---|---|---|---|
| NTRK1, NTRK2, NTRK3 | Fusion | FDA labels: Vitrakvi (larotrectinib) 2026-05-22, Rozlytrek (entrectinib) 2026-10-08, Augtyro (repotrectinib) 2024-06-13 | 2026-11-16 |
| BRAF | V600E | FDA labels: Tafinlar (dabrafenib) 2026-05-20 with Mekinist (trametinib) 2026-05-07 | 2026-11-16 |
| RET | Fusion | FDA label: Retevmo (selpercatinib) 2026-09-11 | 2026-11-16 |
| MLH1, MSH2, MSH6, PMS2 | Supports MSI-H/dMMR, which the labels require to be established by an FDA-authorized test | FDA labels: Keytruda (pembrolizumab, IV) 2026-10-16 and Keytruda Qlex (pembrolizumab and berahyaluronidase alfa, subcutaneous) 2026-10-16, Jemperli (dostarlimab) 2026-10-19 | 2026-11-16 |
| ERBB2 | Amplification may point to HER2-positive disease, but the label requires HER2 IHC 3+ | FDA label: Enhertu (fam-trastuzumab deruxtecan) 2026-05-15 | 2026-11-16 |

Labels retrieved from openFDA on 2026-11-16. One more tissue-agnostic indication can't be found by searching genes: tumor mutational burden-high (TMB-H, ≥13 mutations/Mb; Keytruda) needs a TMB measurement. If the record doesn't have one, it goes under Information gaps.

**TMB and MSI from the record.** When the record has a TMB value or an MSI result, judge TMB-H and MSI-H from it instead of listing them as gaps. The labels require these to be established by an FDA-authorized test. If the record doesn't say which test produced the value, list the option and add confirmation with an FDA-authorized test under its considerations.

**Trials.** Recruiting tumor-agnostic trials are surveyed in [`tumor-agnostic-trials.md`](tumor-agnostic-trials.md) (2026-11-16: 34 genes with trials, plus CCND3 added 2026-12-14; e.g. KRAS G12 variants, MTAP loss, NRG1 fusions, PIK3CA H1047R, TP53 Y220C, CCNE1 amplification). All of them are in the OncoKB cancer gene list, so the driver sweep (§2.5) already searches them for every patient. The survey is used as a checklist instead: compare the patient's findings against it, and confirm each matching trial's required finding before listing it. A gene belongs in the table above only if it's outside the OncoKB list (so the sweep wouldn't search it) or has an FDA tissue-agnostic label.

### 2.4 Operations

Genomics server `https://fhir-gen-ops.herokuapp.com`; subject = the patient's MRN.

| Operation | Returns |
|---|---|
| `subject-operations/metadata-operations/$find-study-metadata` | The patient's tests: date, specimen, genome build, and the variant types each can detect. With `ranges`, also each test's studied and uncallable regions within those ranges |
| `utilities/get-feature-coordinates?gene=<symbol>` | The gene's range in GRCh37 and GRCh38, plus its transcripts |
| `utilities/normalize-variant?variant=<HGVS or SPDI>` | A variant's canonical form, for the specific-variant search |
| `subject-operations/genotype-operations/$find-subject-variants` | Simple variants (SNVs, indels) in a range |
| `subject-operations/genotype-operations/$find-subject-specific-variants` | Whether the patient has particular variants |
| `subject-operations/genotype-operations/$find-subject-structural-intersecting-variants` | Structural variants (deletions, duplications, inversions, copy-number changes) overlapping a range |
| `subject-operations/phenotype-operations/$find-subject-molecular-consequences` | Each variant's effect on the gene's protein |
| `subject-operations/phenotype-operations/$find-subject-tx-implications` | Therapeutic implications (CIViC, and the report's own) |
| `subject-operations/phenotype-operations/$find-subject-dx-implications` | Diagnostic implications, including ClinVar pathogenicity |

**Genes the server has no coordinates for.** If `get-feature-coordinates` returns nothing for a gene, look the gene up in HGNC ([genenames.org](https://www.genenames.org/), REST at rest.genenames.org). HGNC gives its previous symbols (e.g. NHERF1, previously SLC9A3R1), Ensembl gene ID and NCBI Gene ID. Take the gene's coordinates in the build needed from Ensembl (grch37.rest.ensembl.org for GRCh37), or from NCBI Gene for loci with no Ensembl gene (e.g. the T-cell receptor loci TRA, TRB, TRD and TRG). Record the source in the search log.

**Use the operations for the patient's variants, and the knowledge bases directly for what the variants mean.** The reference implementation holds only a small snapshot of CIViC and ClinVar, and molecular consequences only for some variants. So it's fine, and often better, to:

- query **CIViC** directly (civicdb.org API) for therapeutic implications. The API returns at most 100 evidence items per page, so page through the results; a common variant (e.g. BRAF V600E) has more than 100, and reading only the first page can miss level A items. Also search by gene: evidence recorded under a combined molecular profile (e.g. "BRAF V600E OR BRAF V600K") isn't found by searching the variant's name. Keep a combined profile's items when one of its variants is the patient's
- query **ClinVar** directly (NCBI E-utilities) for pathogenicity and somatic oncogenicity
- compute **molecular consequences** directly (e.g. Ensembl VEP or SnpEff) for variants the server has none for

The operations remain the source for which variants the patient has, and for what was studied (`$find-study-metadata`). Cite the knowledge base queried and the date, as in §3.

**Failed liftover.** When a patient's tests are in different genome builds, the server lifts each query range over to the other build. Some ranges can't be lifted over, and the server then returns HTTP 422 "Failed LiftOver" for the whole request, so one bad range in a batch fails every gene in it. Per the Genomics Reporting IG's [liftover guidance](https://build.fhir.org/ig/HL7/genomics-reporting/operations.html#liftover), the client then adjusts the query region. Search the failing gene on its own; if it still fails, widen its range slightly, or split it into parts to isolate the segment that can't be lifted over and search the rest. Record any part left unsearched in the search log, and treat it as not tested.

**Search by gene, not by chromosome.** Request time grows with the number of variants returned (about 0.3 seconds per variant, tested 2026-11-06), and the server's host ends any request at 30 seconds with HTTP 503 while the query keeps running. For an exome-sized patient (HG00406), a 1-Mb range took 12 seconds and a 10-Mb range timed out, so whole-chromosome queries aren't practical. The server-side consequence filter (`$find-subject-molecular-consequences` with `featureConsequences`) cut the 1-Mb query to 5 seconds. Real exome or genome volumes would need a bulk operation on the server.

**Be gentle with the server.** It's a shared reference implementation. Send one request at a time, batch ranges (about 20 genes per request), pause between requests, and stop if it starts returning errors (e.g. HTTP 503). The variant searches handle about 20 genes per request, but `$find-study-metadata` with `ranges` doesn't: under load it returns HTTP 503 even for a few ranges. Send it one gene at a time (up to 3 when the server is quiet), and retry a failing gene a few times before recording its regions as not retrieved.

### 2.5 Finding cancer drivers

A cancer driver is an alteration that helps drive the tumor's growth, whether or not any treatment targets it yet. Drivers are searched across all cancer genes, not just the minimum, and are summarized in the Cancer drivers section (§5). Most won't be druggable today. Recording them now means they can be rechecked as evidence grows (§8).

**Cancer genes:** `public/data/OncoKB_CancerGeneList.tsv`, the OncoKB Cancer Gene List (version v7.8, downloaded 2026-12-04 from https://www.oncokb.org/api/v1/utils/cancerGeneList.txt; free for academic research). Its download date, version and checksum are in `OncoKB_CancerGeneList.tsv.manifest.json`. It's the same file the oncogenicity predictor uses for gene roles, so the two agree. Its `Gene Type` column gives each gene's role. Genes typed ONCOGENE, TSG or ONCOGENE_AND_TSG are searched (860 genes in this download). Genes typed INSUFFICIENT_EVIDENCE or NEITHER, or with no type, are not.

**Driver rule.** A somatic variant in a cancer gene is a driver if it's classified oncogenic or likely oncogenic in ClinVar's somatic oncogenicity classifications, or is at a Cancer Hotspots hotspot, whatever the gene's role (e.g. TP53 R248Q, a missense hotspot in a tumor suppressor). A variant in a tumor suppressor is also a driver if ClinVar classifies it pathogenic or likely pathogenic (germline classification): until ClinVar accepted somatic classifications, only germline ones could be submitted, so many known loss-of-function variants have only those (e.g. TP53 R283P). Otherwise, it's a driver when the variant fits the gene's role:

| Gene role | Variant counts as a driver when it's | Determined with |
|---|---|---|
| Tumor suppressor (TSG) | Loss of function: truncating (stop-gained, frameshift), splice-site, or a structural variant that disrupts the gene (table below) | `$find-subject-molecular-consequences` (or VEP); structural variant search |
| Oncogene | Activating: amplification, a fusion, or a known activating deletion (table below) | Structural variant search |
| Both | Either of the above | |

**Structural variants.** An intersecting search returns every structural variant whose span covers the gene, so a single large event can appear under hundreds of genes. Reduce the results to distinct events first, then interpret each by where its breakpoints fall:

| Event | Tumor suppressor | Oncogene |
|---|---|---|
| Deletion inside the gene (both breakpoints in it) | Driver if it removes coding exons (check with VEP); not if intronic only | Driver only if it's a known activating deletion (e.g. EGFR exons 2–7, EGFRvIII; MET exon 14 splice region) |
| Deletion of the whole gene | Driver only if (a) copy number shows both copies lost, (b) the event is focal (under about 5 Mb), or (c) there's a second hit (e.g. a truncating variant) in the same gene. Otherwise report it as a possible single-copy loss, not a driver | Not a driver |
| Deletion with one breakpoint in the gene | Driver (the gene is broken) | Check the other breakpoint: if it's in another gene, a possible fusion (candidate driver) |
| Duplication inside the gene (both breakpoints in it) | Driver if it duplicates coding exons (it can disrupt the reading frame) | Not a driver unless a known activating duplication |
| Duplication covering the whole gene | Not a driver | Amplification if the genetic report or the copy-number data calls it a gain (give the copy number); otherwise not a driver |
| Inversion or translocation with a breakpoint in the gene | Driver (the gene is broken) | A possible fusion (candidate driver), especially if the other breakpoint is in a known fusion partner |
| Inversion spanning the gene with no breakpoint in it | Not a driver (the gene is moved, intact) | Not a driver |

**Copy number is positional.** A copy-number record is known by its coordinates and copy number, not by a gene: one record covers a chromosome segment, and every gene on that segment returns the same record. So a gene search can return a record that also covers its neighbours, and that's expected. Report a gain or loss for the genes it covers (from the report, or from the gene's position in the segment), with the copy number and whether the segment is focal or broad. Don't treat each gene it covers as a separate event.

**Amplification thresholds.** Don't apply a copy-number threshold of your own. An amplification called in the patient's data matches CIViC or label evidence for that gene's amplification as the source names it. Give the copy number so the reader can judge. Apply a threshold only where a trial's or label's eligibility states one (e.g. a trial defining MET amplification as a copy number or ratio), and then say whether the patient meets it.

The Genomics Explorer lists every structural variant that spans a gene, so genes merely spanned by a large event show rows there. When a reader would see such a gene in the Explorer, especially a gene they'd care about (e.g. one in the patient's germline panel or gene lists), say in Genomic findings that it's spanned, not broken, and why it isn't counted.

Breakpoints just outside a gene (in its promoter or regulatory region) aren't counted. Note them only if the literature describes that mechanism for the gene. If the test doesn't detect a variant type (e.g. no translocations in `dnaChangeType`), those events are not tested and go under Information gaps.

Other variants in cancer genes (for example a missense variant of unknown effect in a TSG) are not called drivers. Germline variants are not drivers in this sense; they stay in Genomic findings.

**Exome-sized patients.** A whole-exome or genome test can return dozens of variants in cancer genes, most of unknown effect. Genomic findings lists the reported variants, the drivers, and any variant with therapeutic, diagnostic or trial relevance. The rest are recorded in the search log only, and the Genes searched line says how many were reviewed and not listed.

*Known limitation:* there's no comprehensive free source for activating variants in oncogenes. ClinVar's somatic classifications and Cancer Hotspots cover only part of them, so some activating variants may be missed. Where variant allele frequencies are missing or a placeholder (e.g. the same value for every variant), the synthesis can't say whether a driver is clonal (present in all tumor cells) or subclonal.

**Pathways:** every Pathway cell in the driver table (§5) comes from a source and links to [Reactome](https://reactome.org), so readers can open the detailed pathway:

- **Gene drawn in a TCGA pathway file** (`public/data/pathways/`, Sanchez-Vega et al., *Cell* 2018; `inDiagram: true`): use the pathway's `name` exactly as `index.json` spells it (e.g. "RTK/RAS", "TGFβ"), so it matches the Explorer's Pathways view. Link it to the gene's own `reactome` pathway in that file, which is the pathway the Pathways view's gene link opens; a drawn gene with none links to the file's `reactome` pathway. MYC has no Reactome pathway: name it, with no link.
- **Gene not drawn in any pathway file:** look up the gene's Reactome pathways (ContentService `/data/mapping/UniProt/<accession>/pathways?species=9606`; `/data/event/<stId>/ancestors` gives each one's parents). Choose the one that best fits the gene's role in this cancer, preferring normal-biology pathways to disease ones and skipping ones unrelated to cancer (e.g. ARID1A's "Somatic hypermutation of immunoglobulin genes"). Name it by that pathway, or by a parent of it if the parent reads more clearly to a clinician (e.g. ARID1A: "SWI/SNF chromatin remodelers", the parent of "Formation of the canonical BAF (cBAF) complex"), and link the pathway named.
- **Gene in no Reactome pathway, or in none that fits** (e.g. PTPRD, whose Reactome pathways are all about synapses): "Other", with no link.
- **A row covering several genes** (e.g. a broad copy-number gain): if all its genes are drawn in one TCGA pathway file, name that pathway and link it as for the row's first gene; otherwise write "Several", with no link, and give each gene's TCGA pathway, if any, in the search log.
- **Link form:** `[RTK/RAS](https://reactome.org/PathwayBrowser/#/R-HSA-177929&FLG=EGFR)`: the Reactome stable ID, then `&FLG=` and the gene, which Reactome highlights.
- **Search log:** one entry per driver with the pathway named, its Reactome ID, and the date looked up.

## 3. Evidence sources

**Look up, don't recall.** Background knowledge (a person's experience, or an AI model's training) may suggest what to look for: which genes matter, which drugs might apply, what resistance to expect. It is never the source of a fact in the synthesis. Every fact must come from a source looked up while writing this synthesis and cited with the date it was retrieved: the patient's data, label indications, evidence levels, trial status and eligibility, and literature. A training-based AI's knowledge also stops at a cutoff date, and anything newer reaches the synthesis only through a lookup. Anything that can't be verified goes under Information gaps rather than being stated from memory.

The exception is **general biology**: standard explanations of what a gene or pathway does (e.g. "PTEN loss activates PI3K signaling") may come from background knowledge, so the prose can explain without citing every sentence. Nothing specific to the patient (their variants, the variants' classification, evidence levels, or what applies to them) may come from memory.

| Source | What it's used for | How it's cited |
|---|---|---|
| FDA prescribing information (openFDA) | Whether a therapy is labeled for this patient's disease, setting and alteration | Brand name (generic name), label date, and the date the label was retrieved |
| CIViC | Therapeutic evidence for a variant, with its evidence level (A–E) and disease. Accepted and Submitted evidence items count alike; only Rejected items are excluded | Evidence item IDs (civicdb.org/evidence/&lt;id&gt;) |
| CIViC co-occurring-variant profiles (via `CIViC_Cooccurrence_KB.csv`) | Evidence for a combination of variants | Molecular profile ID, evidence item ID and level, and the date the knowledge base was retrieved |
| ClinVar | Whether a variant is pathogenic (germline) or oncogenic (somatic oncogenicity classifications) | "ClinVar records for &lt;variant&gt;" |
| OncoKB Cancer Gene List | Which genes are cancer genes, and whether each is an oncogene or tumor suppressor (§2.5) | OncoKB Cancer Gene List, and the date downloaded |
| Cancer Hotspots (cancerhotspots.org) | Whether an oncogene variant is a recurrent hotspot (§2.5) | Cancer Hotspots, and the date retrieved |
| TCGA pathways (Sanchez-Vega et al., *Cell* 2018) | Grouping drivers by pathway (§2.5) | The citation, as in `public/data/pathways/README.md` |
| Reactome (reactome.org; CC BY 4.0) | Naming and linking each driver's pathway (§2.5) | Reactome, its release number (ContentService `/data/database/version`), and the date retrieved |
| ClinicalTrials.gov | Trials the patient might join | NCT IDs, the date searched, and recruitment status |
| Professional guidelines (e.g. ASCO) | Recommendations that aren't on a drug label, such as germline testing or hepatitis B management | Title, journal, year and DOI |
| Published literature (e.g. PubMed) and conference abstracts (e.g. ASCO, ESMO, AACR) | Mechanisms (such as resistance after a therapy), the genomic questions to query (§2.2), and new evidence not yet in labels or knowledge bases (the Emerging evidence section, §5). Not by itself a basis for listing a treatment option (see the rules below) | Title, journal or meeting, year and DOI or abstract number |
| FDA announcements (approvals, including accelerated approvals) | Approvals not yet reflected in the label retrieved from openFDA | Title and date of the announcement |

**Recent evidence.** Knowledge bases, labels and guidelines lag behind publication by months, and an AI's training stops at its cutoff date. So a definitive result published last month would be missed unless it's searched for. For each finding that matters (one that's actionable, or would be if evidence existed), and for the patient's disease setting, search for recent evidence:

- PubMed and the web, for the variant (or gene) in the patient's tumor type, limited to the search window
- FDA approval announcements
- abstracts from major oncology meetings (ASCO, ESMO, AACR)

The **search window** reaches back to the earliest of: the AI's training cutoff (if an AI is writing), the date `CIViC_Cooccurrence_KB.csv` and the CIViC data were retrieved, and the dates of the labels a decision rests on: those whose indications support a ranked option or a recommendation against one. A label cited only to show that a drug isn't indicated for the patient doesn't set the window. Never leave a label out of the citations to shorten the window. Record the window and the searches in the search log. What's found goes in Emerging evidence (§5). Searches can miss things, and some papers can be read only as abstracts, so the synthesis states the window searched rather than claiming nothing new exists.

**Rules for what is listed:**

- A therapy is listed as an option only when an FDA label covers the patient's situation, or a CIViC evidence item at level A or B does.
- Combination therapy for co-occurring alterations is an option only when an FDA label or CIViC co-occurring-variant evidence at level A or B supports it, and is then ranked with the other options (§5). Lower-level co-occurrence evidence can be mentioned, labeled with its level, in an option's considerations or under Not recommended (when it points to resistance), but not as a basis for treatment.
- New evidence not yet in a label or CIViC at level A or B (a recent trial result, an FDA announcement ahead of the label) goes in Emerging evidence, not in the treatment options, however strong it is.
- Evidence for a variant in a different disease is noted as such (e.g. "Evidence only in neuroblastoma"), not used for this patient.
- Only recruiting trials are offered as options. A trial the clinical record shows the patient is on is listed with its status on ClinicalTrials.gov, whatever it is.

## 4. Steps

1. **Gather the case.** Read the patient's bundle: any referral or visit reason, demographics, diagnosis and stage, biomarkers (including TMB, MSI, PD-L1 and MMR IHC), treatment history and responses, progression, imaging and pathology reports, current status (ECOG, labs, comorbidities, allergies), and family history. Use the reports' text; the synthesis doesn't interpret the images themselves.
2. **Gather the genomic findings.** Take the reported variants and implications from the genetic reports. Check the patient's tests with `$find-study-metadata`, passing the ranges being searched. Search the genomics server for the minimum genes in §2.1, including the always-search list, and record each search in the search log (§2.2).
3. **Reconcile them.** Check that the two agree, and note where they don't: a reported variant not found in the genomic data, a finding in the genomic data not on the report, or a report implication the knowledge bases don't share. Keep germline and somatic findings apart, and note when origin isn't reported. If the patient has no germline testing (e.g. a tumor/normal test that reports only somatic findings), germline status goes under Information gaps.
4. **Find cancer drivers.** Search the cancer genes (§2.5), apply the driver rule, and group the drivers by pathway. Drivers also go into the trial search (step 7).
5. **Look up evidence.** For each finding, record its CIViC evidence (level, disease, therapy) and ClinVar significance. Check the co-occurrence knowledge base for combinations of the patient's variants. Search for recent evidence over the search window (§3, Recent evidence).
6. **Look up treatment options.** For the patient's disease and treatment setting, check FDA labels for standard options, options matched to the genomic findings, and therapies that might seem to apply but don't (see §5, "Not indicated"). Read each label's entire indications section: a drug can have several indications (e.g. first-line and after prior therapy), and stopping at the first one misses the others.
7. **Search for trials.** Search ClinicalTrials.gov for recruiting trials matching the genomic findings first, then the disease setting. Check the main eligibility criteria against the record, **arm by arm**: a trial's parts, arms and cohorts often have different requirements (cancer type, nodal status, prior therapy, required finding), so one that excludes the patient doesn't rule out the others, and one that fits doesn't mean they all do. If a trial's criteria name a genomic finding that hasn't been searched, search it now (§2.2). If the trial is open to any tumor type, also add it to the tumor-agnostic trial survey (§2.3), and to the always-search list only if its gene meets that list's rule.
8. **Repeat steps 3–7** for any new finding, until the evidence raises no new genomic question (§2.2).
9. **Write** the synthesis using the template in §5 and the writing rules in §6.
10. **Check** it against §7 before saving.

## 5. Output template

Each synthesis has the same sections, in this order.

```markdown
# AI Case Synthesis: <Patient name> (MRN <MRN>)

> **Demo: synthesis pre-generated for this case** (<YYYY-MM-DD>). Research demonstration, synthetic patient, not for clinical use.

**Contents:** [Reason for visit](#reason-for-visit) · [Case summary](#case-summary) · [Genomic findings](#genomic-findings) · [Cancer drivers](#cancer-drivers) · [Information gaps](#information-gaps) · [Treatment options](#treatment-options) · [Emerging evidence](#emerging-evidence) · [References](#references)

## Reason for visit
## Case summary
## Genomic findings
## Cancer drivers
## Information gaps
## Treatment options
## Emerging evidence

---

## References
```

- **Contents:** one line of links to the sections, as above, under the banner. The AI Synthesis tab gives each section heading an id made from its text (lowercase, words joined by hyphens), so a renamed heading needs its link updated.
- **Reason for visit:** why the patient is being presented now, and the question or questions the tumor board is asked to address. One or two sentences on the trigger (e.g. a progression, a new biopsy or genetic report, a treatment decision point), then the questions as bullets. Keep it short: it points to the Case summary rather than repeating it. Infer the reason from the record as well as possible: the most recent events and the decision they lead to. If the record has a referral (e.g. a ServiceRequest for the tumor board, or an Encounter's reason), use its question.

  For example (L2345):

  > ## Reason for visit
  >
  > Progression on osimertinib (2026-09-28) after about 2.5 years of disease control; liver biopsy (2026-10-06) shows no transformation. New BRAF V600E, KRAS G12C and MET copy gain alongside persistent EGFR L858R/T790M.
  >
  > - What next-line therapy is supported?
  > - Should osimertinib be continued?
  > - Does the MET copy gain meet a trial's definition of amplification?
- **Case summary:** bullets, with bold lead-ins (Patient, Diagnosis, Treatment, Progression, Current status). Dates and values as recorded. Sub-bullets for lists of findings.
- **Genomic findings:** a table with columns Gene | Finding | Evidence, one row per finding. Bold the findings that carry evidence. A sentence after the table for anything the table can't say: how the findings fit together, how they changed over time, or that none has therapeutic evidence. When germline and tumor testing are both present, say which is which.
- **Cancer drivers:** a short section a clinician can take in at a glance, in this order:
  1. **Bottom line:** one bolded sentence on what drives the tumor and what that means for treatment.
  2. **Driver table:** Pathway | Gene | Role | Change | Treatment status. *Pathway* is named and linked to Reactome as §2.5 says. *Role* is "brake" (tumor suppressor, lost) or "accelerator" (oncogene, switched on). *Treatment status* is one of: targetable now (pointing to Treatment options), trial only, or watch (no drug yet; recheck as evidence grows). Major drivers first; minor ones (little known significance, no treatment link) last or left to the search log.
  3. **One paragraph of plain-language prose:** what's broken and what that does, how the drivers fit together and with the tumor type, and anything worth confirming (e.g. whether both copies of a gene are lost). Then say what can't be known (e.g. clonality).

  Writing for this section: use the brake and accelerator language consistently; in the table, name pathways only as §2.5 says; in the prose, name a pathway once, in plain words (e.g. "the PI3K growth pathway"); leave exon numbers, sizes and hotspot counts to Genomic findings and the search log; drivers already in Genomic findings are named, not described again. Mention the app's Pathways view for readers who want the pathway diagrams. If no drivers are found, say so in one sentence, with the genes searched.
- **Information gaps:** bullets for missing information that would change the options or the reading of the findings, saying why each matters.
- **Treatment options:** the options for the decision in Reason for visit, **ranked**, most preferred first. Each gives its rank, the label or evidence that supports it, then *Considerations* specific to this patient, and a short reason for its place in the ranking. Options for a later decision (e.g. after first-line treatment) follow under their own heading, ranked the same way, since they're a sequence and not alternatives to the current choice. The ranking weighs, in roughly this order:
  1. **Strength of evidence:** an FDA label for this disease and setting ahead of CIViC level A, ahead of level B; phase 3 evidence with a survival benefit ahead of single-arm or response-rate evidence. (Treatment guidelines will be added as a ranking source later.)
  2. **Fit to the patient's setting:** line of therapy, prior treatment (e.g. a drug already received or progressed on), and the label's or trial's eligibility.
  3. **Patient factors:** performance status, organ function, comorbidities, allergies and expected toxicity.

  Where options are too close to call, say so and rank them together rather than forcing an order. Clinical trials can be ranked among the options when one is a better fit than the standard choices; otherwise they're listed after the ranked options.

  **Combinations for co-occurring alterations are ranked with everything else**, not listed separately: one that addresses two of the patient's drivers can well rank first. Label such an option with the alterations it addresses (e.g. *"For co-occurring EGFR L858R + MET amplification"*) and cite the co-occurrence evidence. The same criteria apply, so strong co-occurrence evidence for a drug the patient has already progressed on ranks low or not at all. If the co-occurring-variant evidence was checked and none applies, say so in one line under Treatment options.

  Then, as they apply:
  - **Not indicated by the patient's findings:** therapies a reader might expect, and why the label or evidence doesn't cover this patient.
  - **Potential clinical trials:** a table (Trial | Design | Locations), headed with the search date and "eligibility must be confirmed with each site." If none matched, say what was searched.
- **Emerging evidence:** new evidence relevant to the patient's findings or disease setting that isn't yet in a label or CIViC at level A or B (§3, Recent evidence). Each item says what was found, its source and date, the kind of evidence (e.g. phase 3 trial, single-arm study, accelerated approval announcement), and how it bears on this patient, for the tumor board to weigh. It is not a recommendation. If nothing was found, say so and give the search window (e.g. "No new evidence found in searches covering 2026-06-01 to 2026-11-06").
- **References:** grouped by source (FDA labels, CIViC, co-occurrence, ClinVar, guidelines, literature, ClinicalTrials.gov), with the dates from §3. Also a **Genes searched** line, in plain words, summarizing what was searched and when (e.g. "small variants and copy-number changes in lung cancer genes and in 852 of 858 known cancer genes"), and anything that couldn't be searched. The details belong in the search log, which the synthesis doesn't name.

## 6. Writing rules

- Plain language for clinicians who aren't genomics specialists. Explain genomic terms they may not know (e.g. "acquired (somatic)").
- **Write only for the clinician.** The synthesis never mentions this README, the search log, file names, internal list names (e.g. "always-search list", "Actionable Gene List"), rule names ("driver rule") or section numbers. Describe what was done in clinical terms instead (e.g. "trials open to any solid tumor were matched against his alterations").
- Say when there is no evidence, explicitly, not by leaving a finding out.
- Keep germline and somatic findings apart. A somatic finding doesn't contradict a negative germline test, and the synthesis should say so where a reader might think it does.
- Tie every option to the patient: why they meet the label, or what would need to be confirmed (e.g. "a current AFP is needed").
- Recommending for or against an option is fine (e.g. "**Not recommended:** continuing osimertinib alone"), when the recommendation states the evidence behind it. Don't overstate the evidence: use "labeled for", "consistent with" and "would need" where they're accurate.
- Use the record's own values and dates. Don't fill in what the record doesn't say. Put it under Information gaps.

## 7. Checks before saving

- [ ] The genomic findings agree with the genetic reports and with what the Genomics Explorer shows for this patient, or the difference is explained.
- [ ] The minimum genes (§2.1), including the always-search list, were searched.
- [ ] The search log `<MRN>.searches.md` is saved, records every query with its reason, and the Genes searched line summarizes it.
- [ ] Every negative finding stated as absent was checked against the studied and uncallable regions and the variant types tested (§2.2). Anything not tested is under Information gaps.
- [ ] Every question in Reason for visit is answered in Treatment options or Emerging evidence, or left open under Information gaps.
- [ ] Every fact in the case summary is in the bundle.
- [ ] Every driver named in Cancer drivers meets the driver rule (§2.5), with its classification looked up; the section has a bottom line, a driver table and one paragraph of prose.
- [ ] Every Pathway cell in the driver table follows §2.5: the TCGA name, a Reactome pathway or "Other", linked to Reactome except for MYC and "Other", with Reactome in References.
- [ ] Treatment options are ranked, each with a reason for its place.
- [ ] The co-occurring-variant evidence was checked for the patient's alterations, and Treatment options reflects it: qualifying combinations ranked and labeled, weaker evidence in considerations or Not recommended, or a line saying none applies.
- [ ] Every option, "not indicated" item and trial has a reference, and every reference is used.
- [ ] Every fact was looked up while writing this synthesis and is in the search log; none is stated from memory (§3).
- [ ] The recent-evidence search covered the search window (§3), and Emerging evidence states the window.
- [ ] Label, knowledge-base and trial dates are given, and trials were recruiting on the date searched.
- [ ] The banner line is present, with the date the synthesis was written.
- [ ] The file is named `<MRN>.md`, matching the MRN in the app's MRN box.

## 8. When to revise a synthesis

- The patient's bundle changes: new clinical data, a new genetic report, or new reported variants or implications.
- The genomic data or knowledge bases the app uses change in a way that affects the patient's findings.
- A drug label or a listed trial changes (e.g. a trial stops recruiting).
- This README's process changes.

When revising, update the banner date and the retrieval dates of anything looked up again.

## 9. Writing a batch

When many syntheses are written together (e.g. all patients of a newly added study):

1. **Refresh the tumor-agnostic list (§2.3) once**, before the first patient.
2. **Write each patient from scratch.** An AI writes each patient in its own session, starting from this README and that patient's data, so nothing from one patient's case carries into another's.
3. **Look up shared evidence once.** Many patients share findings (e.g. KRAS G12C or EGFR exon 19 deletions in lung cancer). A lookup of evidence that doesn't depend on the patient (a label, a CIViC variant's evidence items, a recent-evidence search for a variant in a tumor type) may be reused across the batch's patients with the same tumor type. Each patient's search log records the lookup with its original date. Patient-specific checks are never reused: the genome searches, eligibility of each trial against the record, and how evidence applies to this patient. Trial recruitment status is rechecked if the batch takes more than a few days.
4. **Run the §7 checks on every synthesis**, not a sample.
5. **Share the genomics server.** At most three patients are worked on at once, each still sending one request at a time (§2.4). If the server starts returning errors, drop to one patient at a time.

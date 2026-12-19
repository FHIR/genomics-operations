# Molecular Tumor Board (MTB) — Variant & Implication Explorer

Live demo: [https://mtb-app-elimu1.vercel.app/](https://mtb-app-elimu1.vercel.app/)

A web application that helps clinicians and researchers prepare a patient for a Molecular Tumor Board (MTB): the clinical record, the lab's reported genomic findings, the patient's full genomic data with **therapeutic (Tx)**, **diagnostic (Dx)** and **molecular consequence** annotations, and an AI case synthesis. It's a proof of concept showing how MTB features derive from FHIR: clinical data from a FHIR server (mCODE), genomic data from the [Genomics Operations](https://github.com/FHIR/genomics-operations) reference implementation.

---

## Table of Contents

* [Overview](#overview)
* [Core Features](#core-features)
* [Data Sources](#data-sources)
* [Tech Stack](#tech-stack)
* [Project Structure](#project-structure)
* [Usage](#usage)
* [Development](#development)
* [License](#license)

---

## Overview

The app is built around a typical MTB workflow: a patient's case, including tumor genomic profiling, is presented, and the board reviews the findings, their therapeutic and diagnostic implications, and the treatment options.

* **Patient banner:** choose a patient by MRN. The banner shows name, age, sex, latest stage, ECOG, disease status and any study enrollment, and the Dx (set from the patient's recorded primary cancer, which can be overridden with a generic tumor type).
* **Five tabs:**
  * **Case Summary:** the clinical record from the FHIR server, including the **Reported variants** card: the variants and therapeutic implications from the lab's genetic reports.
  * **Genomics Explorer:** read-only search of the patient's complete genomic data set by gene symbol or genomic range, with presets, actionability filters, co-occurring variants, pathway diagrams and oncogenicity prediction. Reported variants are layered into the results.
  * **Imaging:** the patient's radiology and pathology slide studies, viewed in the NCI Imaging Data Commons viewer embedded in the tab.
  * **AI Synthesis:** a case synthesis for the tumor board (pre-generated for the demo patients).
  * **Games:** three short games with a cancer genetics theme. They don't need a patient.
* **Links:** the URL names the patient and tab, e.g. [`?mrn=TCGA-DD-A1EH&tab=synthesis`](https://mtb-app-elimu1.vercel.app/?mrn=TCGA-DD-A1EH&tab=synthesis), so a view can be shared or bookmarked.

The Case Summary shows what the lab chose to report, as of the report date; the Genomics Explorer shows the complete data set with current annotations. A variant in the Explorer that isn't on the report is expected, not an error.

---

## Core Features

* **Patient Banner and Dx**: MRN selection (patients with clinical data listed first), key clinical status, and a Dx that drives the gene-list presets, the "Actionable, this tumor type" filter and the oncogenicity predictor's tumor type. Recorded diagnoses map to tumor types by SNOMED CT code (`public/data/MTB_TumorTypeCrosswalk.csv`)
* **Case Summary**: diagnosis and staging, treatment timeline, labs and pathology, reports and other clinical sections, with a jump bar
* **Imaging**: a newest-first list of the patient's ImagingStudy resources (CT, PET/CT, MR, NM, slides) that folds to one line when a study is open, above the embedded IDC viewer (OHIF for radiology, SLIM for slides). Reports with linked images (`DiagnosticReport.imagingStudy`) get an image chip in the Case Summary that opens the tab at those images. Slide studies open on their FFPE diagnostic slide. For synthetic patients, an amber note gives the record's shifted date and the image's real date (read from the ImagingStudy note)
* **Reported Variants**: the lab's reported variants grouped by report, with origin, therapeutic implications and evidence levels, and a link to the full data in the Genomics Explorer
* **Reported Variant Layering**: reported variants in the searched genes or ranges join the Explorer's results (a variant in both appears once), marked with a Reported chip; report implications carry a Report tag and count toward the actionability filters. A Reported genes preset and a Reported variants actionability option
* **Intelligent Search**: Search by gene symbols (e.g., `BRAF`, `EGFR`) or genomic ranges (e.g., `NC_000007.14:55019016-55211628`)
* **Guided Search Presets**: Cancer-type-specific Actionable Gene List and Extended Gene List buttons populate the search box with predefined terms
* **Advanced Filtering**: Sidebar actionability, evidence levels, medications, implications, and molecular consequences
* **Real-time Results**: Incremental loading with search status indicators and cancellation support
* **Comprehensive Data Display**: Therapeutic implications with evidence levels and medications, diagnostic implications with clinical significance, molecular consequences and variant impact, per-variant oncogenicity prediction for simple and structural variants, and ClinVar integration with star ratings
* **Stored Oncogenicity Results**: for a patient with clinical data, a computed oncogenicity prediction is saved in their clinical record and reused the next time, so the predictor is called only when nothing is stored or a newer predictor version has been released since the stored prediction was made. Stored predictions don't appear in the Case Summary. For a patient with genomic data only, predictions are computed each time
* **Concise Tx Implications**: each therapeutic implication is listed once at its highest evidence level, report implications are always kept, and the list is ordered report, then the patient's tumor type, then other cancer types
* **Co-occurring Variants**: Flags CIViC molecular profiles (AND combinations of variants) when the patient has every component variant, shown as a collapsible box at the top of the Tx Implications cell
* **Pathway Diagrams**: Select variants and view them on the 10 TCGA oncogenic signaling pathways (Sanchez-Vega et al., *Cell* 2018), with oncogenes in pink, tumor suppressor genes in blue, the patient's variants outlined, and co-occurring variants connected. Each diagram and gene links out to its detailed counterpart in Reactome
* **AI Synthesis**: a tumor-board brief per patient (reason for visit, case summary, genomic findings, cancer drivers, information gaps, ranked treatment options with trials, emerging evidence, references), with a linked table of contents. Pre-generated for the demo; see `public/data/synthesis/README.md` for how they're written
* **Games**: Mutation Hunter (compare a coding sequence with the reference and name the variant type), Target Match (a memory game pairing genomic alterations with approved targeted therapies) Clone Control (dose weekly treatment to keep a simulated tumor in check while resistant clones emerge) and Tumor Board Challenge (five years of the selected patient's cancer, played a week at a time: a whole-body view with a magnified lens on each mass, weekly ctDNA, scans every eight weeks, and a treatment list drawn from the lab report's level A/B options, standard of care and the patient's prior lines). Best scores are kept in the browser's local storage. For fun and learning, not clinical guidance. The first three games ignore the selected patient; Tumor Board Challenge takes the cancer, the metastatic sites and the prior treatments from the record and simulates everything else, so it is never a prediction for that patient. A record with no metastasis plays from the primary alone (or a local recurrence where the primary was resected) and may spread during play. Between scans the body view reports the last scan's measurements, not the simulation's current state, so the eight-week cadence means something
* **Shareable Links**: the URL carries the patient and tab (`?mrn=<MRN>&tab=summary|genomic|imaging|synthesis|games`) and is kept current as you navigate, so the address bar can be copied to share a view; Back and Forward move between views. On the AI Synthesis tab a `#section` (e.g. `#treatment-options`) opens the synthesis at that section. Genomics Explorer searches, filters and selections aren't in the link
* **User Experience**: Responsive design optimized for clinical workflows, tooltips and help text for complex terminology, and an in-app How to Use guide

---

## Data Sources

* **Clinical data:** a FHIR R4 server (currently `https://hapi.fhir.org/baseR4`). Patients are found by MRN (`Patient.identifier` with system `http://elimu.io/fhir/mrn`) and loaded with `Patient/$everything`. The app also **writes** to this server: it stores oncogenicity predictions as Observations in the patient's record (code `https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes#oncogenicity-prediction`, ids `mtb-<mrn>-onco-<hash>`), structural variant ones (one per gene shown) with code `#sv-oncogenicity-prediction`, all filtered out when the record is loaded. The demo patients' mCODE transaction bundles, and the guide to creating new cases, are in `clinical-data/` (see `clinical-data/README.md`).
* **Genomic data:** the Genomics Operations reference server (`https://fhir-gen-ops.herokuapp.com`): subject operations for variants, structural variants, molecular consequences and Tx/Dx implications, with the patient's MRN as subject. A gene search covers the gene plus 5 kb on each side (so promoter variants such as TERT C228T/C250T are found), and every call for that search uses the padded range. A structural variant's molecular consequences come from one range call for the search, matched to the row through `derivedFrom`; a gene search keeps only that gene's transcripts, since the padded range also reaches neighbouring genes (ERBB2's returns MIEN1 and PGAP3). The Molecular Consequence cell names the annotation tool the server recorded (`Observation.method`: snpEff for simple variants from VCFs, VEP for structural variants and synthetic patients), linked to its home page. For layering reported variants, the app also calls the server's `utilities` for the few reported variants that need it: `normalize-variant` (a reported variant's SPDI in each genome build) and `get-feature-coordinates` (a gene's or transcript's range), cached for the session.
* **Images:** the [NCI Imaging Data Commons](https://portal.imaging.datacommons.cancer.gov/) (IDC). The clinical record's ImagingStudy resources carry the DICOM study and series UIDs and an Endpoint pointing at IDC's DICOMweb service; the app builds the IDC viewer URL from those UIDs and embeds the viewer. For a slide study it asks that DICOMweb service for the slide names (one lookup per study, cached for the session) to open the FFPE diagnostic slide. IDC's TCGA images are CC BY 3.0. IDC also publishes AI-derived overlays (CC BY 4.0) for many studies, which its viewers offer.
* **Knowledge files** in `public/data/`: preset gene lists, the Dx crosswalk, the cancer-type codes for each tumor type, the CIViC co-occurrence knowledge base, the pathway diagrams, the OncoKB cancer gene list, and the pre-generated syntheses. The OncoKB list is the same file the oncogenicity predictor uses for gene roles, with its manifest (source, version, download date, checksum). When the predictor's monthly data refresh changes it, copy the predictor's `data/OncoKB_CancerGeneList.tsv` and `.manifest.json` here unchanged, so the two stay in step.

---

## Tech Stack

* **Framework**: Next.js 15 with React 19
* **Language**: TypeScript
* **Styling**: Tailwind CSS
* **UI Components**: Radix UI (tooltips), Lucide React (icons)
* **Data Processing**: PapaParse for CSV handling, Lodash utilities
* **Architecture**: Component-based with service layer abstraction

---

## Project Structure

```
src/
├── app/                    # Next.js app router
│   ├── globals.css         # Global styles
│   ├── howToUseContent.ts  # In-app How to Use guide
│   ├── layout.tsx          # Root layout
│   └── page.tsx            # Main page: banner, tabs, Genomics Explorer, URL (patient and tab)
├── components/             # Reusable UI components
│   ├── PatientBanner.tsx   # MRN, clinical status, Dx
│   ├── caseSummary/        # Case Summary sections, incl. ReportedVariantsSection.tsx
│   ├── imaging/            # Imaging tab: image list and embedded IDC viewer
│   ├── SynthesisView.tsx   # AI Synthesis tab (Markdown rendering, table of contents)
│   ├── games/              # Games tab: Mutation Hunter, Target Match, Clone Control, Tumor Board Challenge
│   ├── sidebar/            # Filter sidebar components
│   ├── ResultsTable.tsx    # Main results display
│   ├── resultsTableColumns.ts  # Table column information
│   ├── SearchForm.tsx      # Search input and controls
│   ├── SearchStatus.tsx    # Search progress and per-term status
│   ├── FeedbackForm.tsx    # User feedback collection
│   ├── EmailSubscription.tsx # Email signup
│   ├── pathways/           # Pathways view and SVG pathway diagram
│   ├── CooccurrenceBox.tsx # Co-occurring variants box in the Tx cell
│   ├── SelectionTray.tsx   # Selected-variants bar
│   ├── SvOncogenicityDetails.tsx # Structural variant oncogenicity details modal
│   └── *Cell.tsx           # Table cell components (TxImplicationCell: collapsed, ordered Tx implications)
├── services/               # Data layer services
│   ├── clinicalService.ts       # Clinical FHIR server (patients by MRN, $everything)
│   ├── cachedVariantService.ts  # Cached variant lookups
│   ├── variantService.ts        # Core variant API
│   ├── txService.ts             # Therapeutic implications
│   ├── dxService.ts             # Diagnostic implications
│   ├── mcService.ts             # Molecular consequences
│   ├── reportedVariantLookupService.ts  # normalize-variant / get-feature-coordinates lookups for reported variants
│   ├── cooccurrenceService.ts   # CIViC co-occurrence knowledge base and matching
│   ├── pathwayService.ts        # Pathway diagram loading
│   ├── idcService.ts            # Finds a slide study's FFPE diagnostic slide in the Imaging Data Commons
│   ├── oncogenicityStore.ts     # Stores and looks up oncogenicity predictions in the clinical record
│   └── synthesisService.ts      # Loads a patient's synthesis
├── lib/                    # Shared logic: case summary, reported variants and layering, treatment timeline, image catalog, display labels, structural variant VCF rows and predictions
├── types/                  # TypeScript type definitions
├── cancerFilter/           # Cancer type filtering logic
└── utils/                  # Utility functions

public/data/
├── MTB_KB_GeneLists.csv        # Cancer types and preset gene lists
├── MTB_TumorTypeCrosswalk.csv  # Recorded diagnosis (SNOMED CT) to tumor type (built by terminology/build_crosswalk.py)
├── MTB_TumorTypeImplicationCodes.csv  # Cancer-type codes (Disease Ontology, NCIt) that count as each tumor type
├── CIViC_Cooccurrence_KB.csv   # Co-occurrence profiles (built by scripts/build_civic_cooccurrence_kb.py)
├── OncoKB_CancerGeneList.tsv   # OncoKB cancer gene list (used when writing syntheses); same file as the oncogenicity predictor's
├── OncoKB_CancerGeneList.tsv.manifest.json  # Its source, version, download date and checksum
├── pathways/                   # 10 TCGA pathway diagrams (JSON), with Reactome links (built by scripts/build_reactome_links.py)
└── synthesis/                  # Pre-generated syntheses <MRN>.md, search logs, and the README on how they're written

clinical-data/                  # Demo patients' mCODE bundles and build scripts; README on creating new cases

scripts/
├── build_civic_cooccurrence_kb.py  # Rebuilds CIViC_Cooccurrence_KB.csv from the CIViC API
├── build_reactome_links.py     # Adds Reactome links to the pathway diagrams, from Reactome's ContentService
└── clear_oncogenicity_predictions.py  # Deletes stored oncogenicity predictions from the clinical server
```

---

## Usage

### Basic Search Workflow

1. **Choose a patient**: pick an MRN in the banner. The Dx is set from the patient's recorded primary cancer; override it with a generic tumor type if needed.
2. **Optionally Load a Preset Search List**: use the buttons under the search box to populate it:

   * `Actionable Gene List` and `Extended Gene List` for the Dx's tumor type
   * `Reported genes`: the genes of the patient's reported variants
3. **Enter Search Terms**:

   * Gene symbols: `BRAF, EGFR, TP53`
   * Genomic ranges: `NC_000007.14:55019016-55211628`
   * Mixed queries: `BRAF, NC_000007.14:55174721-55174820`
4. **Apply Filters**: Use `Filters` to open the sidebar and refine results with actionability (including `Reported variants`), molecular consequence, therapeutic implication, and diagnostic filters
5. **Review Results**: reported variants carry a Reported chip; their implications a Report tag

### AI Synthesis

Open the AI Synthesis tab and click `Generate synthesis`. For the demo, syntheses are pre-generated Markdown files (`public/data/synthesis/<MRN>.md`) written by the process in `public/data/synthesis/README.md`; `synthesisService.ts` could be replaced by a live AI call without changing the tab. Section headings get ids from their text, so the synthesis's table of contents links scroll within the tab. The title and table of contents stay pinned below the patient banner while the synthesis scrolls. A link with `tab=synthesis` (e.g. `?mrn=TCGA-DD-A1EH&tab=synthesis#cancer-drivers`) shows the synthesis without the Generate step, at the `#section` if given; clicking a table-of-contents link puts its section in the address bar.

### Tx Implications list

The Tx Implications cell (`components/TxImplicationCell.tsx`, logic in `lib/txImplicationDisplay.ts`) changes only what is displayed; the filters, co-occurrence matching and table search still use every implication the server returns.

* **One entry per statement.** Implications with the same subject (variant or Cat-VRS expression name), effect, drug and cancer type, compared as text ignoring case, are one statement, shown at its highest evidence level (A–E). A clinical trial is one statement per trial ID. Different wordings, and a cancer type and its subtype (e.g. Lung Non-small Cell Carcinoma and Lung Adenocarcinoma), stay separate.
* **Report implications are never hidden.** When CIViC has the same statement at a higher level than the report, both are shown; at the same level or lower, CIViC's copies are hidden and the report entry carries CIViC's link.
* **Order.** Report implications first; then those whose cancer-type code counts for the Dx tumor type (`public/data/MTB_TumorTypeImplicationCodes.csv`, pan-cancer included); then, under an *Other cancer types* divider, the rest. Each group is sorted by evidence level, then drug. With no tumor type, there is no divider.
* **Views.** The first two entries, and `View all implications (N)`, where N counts the entries shown after the collapse.

### Co-occurring Variants

The Tx Implications cell starts with a **Potentially relevant co-occurring variants** box when the patient has every variant in a CIViC molecular profile that combines variants with AND (for example, `EGFR L858R AND EGFR T790M`). A component counts as present when the patient's therapeutic implications include either its CIViC variant ID or its single-variant CIViC molecular profile ID (Cat-VRS results are identified by molecular profile, e.g., `MET Amplification` = MP 266), so profiles involving copy number or other categorical variants are found only when Cat-VRS queries are enabled. Evidence is worded like other therapeutic implications; drugs are joined by CIViC's interaction type: combination `A + B`, substitutes `A or B`, sequential `A, then B`.

The profiles come from `public/data/CIViC_Cooccurrence_KB.csv`, built from the CIViC GraphQL API by `scripts/build_civic_cooccurrence_kb.py` (Python standard library only). Rerun it by hand to refresh the data, then commit the CSV:

```
python scripts/build_civic_cooccurrence_kb.py
```

It keeps AND-only profiles with predictive evidence (accepted or submitted) and skips profiles with OR, NOT/wildtype parts, or fusions.

### Pathways

1. Select variants with the checkboxes in the first column of the results table, or use `Select all shown`.
2. Click `View on pathways` in the bar at the bottom, or the `Pathways` tab.
3. Pathways are ranked by how many selected genes each diagram contains; the view opens on the top-ranked one.
4. Click a gene to see the patient's variants in it and jump back to the row with `Show in results table`.
5. For more detail, `See detailed pathway in Reactome` in the diagram header opens the diagram's Reactome counterpart in a new tab, and a clicked gene links to the Reactome pathway where it acts, with the gene highlighted. Reactome highlights one gene at a time, so the header link highlights a gene only when the diagram has exactly one of the selected genes.

The 10 pathway diagrams are stored as JSON in `public/data/pathways/` (see the README there), redrawn from Figure 2 of Sanchez-Vega et al., *Cell* 2018, with gene membership and oncogene / tumor suppressor roles from Table S3. Their Reactome links are written by `scripts/build_reactome_links.py`. Selections are kept only in the current page view.

### Oncogenicity Prediction Column

The `Oncogenicity Prediction` column covers simple and structural variants.

**Simple variants (SNVs, MNVs, InDels):**

1. Click `Compute prediction` on the row.
2. If the patient's clinical record already holds a prediction for this variant and tumor type, it's shown, unless a newer predictor version has been released since it was made (see Stored predictions). Otherwise the app sends the variant (SPDI) and the Dx's tumor type to the oncogenicity predictor.
3. The table cell updates to a color-coded gauge based on the returned numeric score.
4. Click the gauge to open a detailed modal showing the predictor version that made the prediction, the overall score, overall interpretation, submitted variant, the tumor type (when one was sent), evidence-line scoring, and caveats.
5. Use `View extended evidence details` in the modal to fetch the detailed evidence payload on demand.

The predictor's `GET /predictOncogenicity` returns a FHIR Bundle holding the Observation (since 2.1.0); `lib/oncogenicity.ts` takes the Observation from it.

**Structural variants** (deletions, duplications, insertions, inversions, copy number changes):

1. Click `Compute prediction` on the row. The app sends the variant's VCF row, its build and the Dx's tumor type to the predictor's `/predictSVOncogenicity`, through the app's `/api/oncogenicity/predict-sv` route.
2. The cell shows a two-color gauge (yellow left half, orange right half; `public/gauge_sv_vus.png`, `public/gauge_sv_possibly_oncogenic.png`): the needle points to orange for `Possibly oncogenic`, to yellow for `VUS`, for the searched gene. For a range search, it points to orange when any gene qualifies, with those genes named under it. Click it for a modal laid out like the simple-variant one: the gene and the overall prediction, the submitted VCF row, its genome build (GRCh37 or GRCh38) and the tumor type, then each rule tested as an evidence line (loss of function in a tumor suppressor; amplification of an oncogene: met, not met or not enough information, with the predictor's explanation; both rules are listed for every gene, and a rule that doesn't apply, such as amplification for an inversion, is not met with the reason); after a range search, one card per gene with its prediction and reason. There's no score, extended evidence or ClinVar submission for structural variants.
3. `Not assessable` (with the reason) means the variant can't be sent (e.g. a copy number change without a recorded copy number) or the predictor didn't assess the searched gene. HTTP 400 (row refused) shows as `Prediction failed` and isn't retried; 502 (the genomics server was unavailable, e.g. waking from sleep) is retried, then shows as `Prediction failed` and isn't stored, so the prediction is made again next time.

The genomics server returns structural variants as FHIR components, not VCF rows, so `lib/svVcfRow.ts` rebuilds the row: CHROM and build from the RefSeq accession; POS = the 0-based start + 1, except for insertions, which the VCF import stores at the VCF POS itself; ID, QUAL and FILTER `.` (not returned, and unused by the predictor); ALT the inserted bases of an insertion when recorded, else `.`; INFO with SVTYPE, END, CN when recorded. The server gives an imprecise variant's outer and inner ranges rather than its POS and CIPOS, so the row sent has POS at the outer start with `CIPOS=0,<inner start - outer start>` and END at the inner end with `CIEND=0,<outer end - inner end>`: the same breakpoint windows, which is what the predictor tests. The modal shows the row as submitted.

Structural variant predictions are stored like simple-variant ones (see Stored predictions).

**Stored predictions.** For a patient with clinical data, a newly computed prediction is saved in their clinical record in the background (`services/oncogenicityStore.ts`), keyed by patient, variant and tumor type, and is reused from then on. When it looks up a stored prediction, the app also gets the predictor's released version (through `/api/oncogenicity/version`): the tag of the predictor's latest GitHub release, read from GitHub rather than from the predictor server, so there's no wait on the server's cold start; the app's server keeps it for 10 minutes. Render deploys the predictor from `main` with every push, but work in progress doesn't count until it is released, so pushes between releases don't make the app recompute. A stored prediction whose major.minor version (from `Observation.method.coding[0].version`; predictions without one are v1) is older than the released version is computed again like a new one, and the new prediction replaces it. Major releases can change scores, and so can minor ones, which include the predictor's curated-data refreshes; patch releases don't. If the version can't be found out, the stored prediction is shown. A prediction with evidence that couldn't be retrieved (an evidence line with data-absent reason `error`, e.g. when VEP fails) is retried once automatically (as is a failed request; the predictor already retries VEP and the genomics server itself); if it's still incomplete, it's shown marked Incomplete and isn't stored. **Structural variant predictions** are stored too, but only what the clinician is shown: after a gene search, the searched gene's Observation; after a range search, every gene's Observation (the details list them all), saved in one FHIR transaction so the set is stored whole or not at all. Ids are fixed, from the patient, VCF row, build, tumor type, gene and kind of search. A gene search looks its gene's Observation up by id (a range search's Observation for the gene counts too). A range search can't know the genes in advance, so it searches the patient's structural variant predictions (`Observation?subject=…&code=…|sv-oncogenicity-prediction`) and keeps those with its row and tumor type whose id is the range-search id for their gene, which leaves out Observations a gene search stored. The predictor's predictions for genes not shown aren't stored. A prediction made while VEP was unavailable (the predictor then makes only coordinate checks, and says so) is retried, then shown marked Incomplete, and isn't stored. Stored predictions are kept out of the Case Summary and every other view of the clinical record. Patients with genomic data only have no clinical record, so their predictions are computed each time.

**Clearing stored predictions.** A predictor release needs no clearing: out-of-date predictions are computed again the next time someone computes them. Within one version, results can still change with the live sources the predictor queries (VEP, ClinVar and others), which the app can't detect. To have predictions recomputed against current knowledge, or to tidy up predictions from older versions, delete them with `scripts/clear_oncogenicity_predictions.py` (Python standard library only; it covers simple and structural variant predictions); each is recomputed the next time it's viewed:

```
python scripts/clear_oncogenicity_predictions.py --dry-run      # list what would be deleted
python scripts/clear_oncogenicity_predictions.py --mrn L2345    # one patient
python scripts/clear_oncogenicity_predictions.py --older-than 2.0   # predictions from before version 2.0
python scripts/clear_oncogenicity_predictions.py                # every patient
```

It asks for confirmation before deleting. It deletes only Observations with the prediction code and an id of the app's form.

### Search Examples

| Query Type     | Example                            | Description                 |
| -------------- | ---------------------------------- | --------------------------- |
| Gene Symbol    | `BRAF`                             | Find all BRAF variants      |
| Multiple Genes | `BRAF, EGFR, KRAS`                 | Search multiple genes       |
| Genomic Range  | `NC_000007.14:55019016-55211628`   | Search specific coordinates |
| Mixed Query    | `BRAF, NC_000017.11:7687550` | Combine different formats   |

### Filter System

**Preset Search Lists:**

* Populate the search box with cancer-type-specific predefined terms
* Terms may be gene symbols, genomic ranges, or a mix of both

**Sidebar Filters:**

* Actionability options: `Actionable, this tumor type`, `Actionable, any tumor type`, `Possibly actionable`, `Reported variants`, or `None`
* Evidence levels, medications, implications
* Molecular consequences and impact levels
* Diagnostic significance and ClinVar ratings
* Actionable, this tumor type matches the implication's cancer-type code against the tumor type's codes

---

## Development

### Key Components

* **PatientBanner**: MRN selection, clinical status and Dx
* **CaseSummary / ReportedVariantsSection**: The clinical record and the lab's reported variants
* **SynthesisView**: Renders a patient's synthesis
* **GamesView**: The Games tab's game picker; each game is its own component in `components/games/`. It takes the selected patient's record so Tumor Board Challenge can build its board from it, and passes nothing to the other three. Like the Imaging and Synthesis tabs it is kept mounted while hidden, so a game in progress survives a look at another tab, and is keyed on the patient so nothing carries across patients; it is told when the tab is hidden so Tumor Board Challenge can stop its clock
* **Tumor Board Challenge**: `tumorBoardData.ts` holds the published figures (doubling times, kill rates by drug class, response rate by line, ctDNA floor, persister behaviour, RECIST thresholds), `tumorBoardEngine.ts` is the pure week-by-week simulation, `tumorBoardScenario.ts` turns a `CaseSummaryData` into a starting board (the cancer type comes from the primary cancer's codes through the tumor type crosswalk, as the Dx dropdown's does, with a text match only for codes the crosswalk lacks), and `tumorBoardView.ts` holds the drawing maths for the body lenses, the ctDNA chart, the per-mass size chart and the Muller plot
* **SearchForm**: Handles user input, preset search-term loading, and search execution
* **ResultsTable**: Displays variants with expandable details
* **FilterSidebar**: Advanced filtering interface, including actionability controls
* **CooccurrenceBox**: Collapsible co-occurring variants box at the top of the Tx Implications cell
* **SelectionTray**: Bar showing the selected variants, with `View on pathways`
* **PathwaysView / PathwayDiagram**: Ranked pathway list, selected variants, SVG diagram, and gene details

### Services Architecture

The application uses a service layer pattern:

* **clinicalService**: Clinical FHIR server access
* **variantService**: Core API communication
* **reportedVariantLookupService**: Genomics server utility lookups for reported variants
* **synthesisService**: Loads pre-generated syntheses
* **oncogenicityStore**: Looks up and saves a patient's oncogenicity predictions in their clinical record
* **cachedVariantService**: Caching layer for performance
* **txService/dxService/mcService**: Specialized implication handlers
* **cacheService**: Generic caching utilities
* **cooccurrenceService**: Loads the CIViC co-occurrence knowledge base and matches it against the patient's results
* **pathwayService**: Loads the stored pathway diagrams

---

## License

This project is licensed under the Apache License 2.0. See [LICENSE.md](../../LICENSE.md) for details.

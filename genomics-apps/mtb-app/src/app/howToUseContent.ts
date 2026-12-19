export interface HowToUseLinkItem {
    textBefore?: string;
    linkLabel: string;
    linkUrl: string;
    textAfter?: string;
}

export interface HowToUseSection {
    title: string;
    items: Array<string | HowToUseLinkItem>;
}

// Top-level groups match the tabs below the banner; a group without a title holds what applies to all of them
export interface HowToUseGroup {
    title?: string;
    sections: HowToUseSection[];
}

export const HOW_TO_USE_TITLE = 'How to use the Molecular Tumor Board app';

export const HOW_TO_USE_GROUPS: HowToUseGroup[] = [
    {
        sections: [
            {
                title: 'Introduction',
                items: [
                    'This is a proof-of-concept app, designed to illustrate how MTB features and functions derive from and are enabled by FHIR.',
                    'The primary objective of this open-source app is enable rapid prototyping and experimentation with advanced FHIR capabilities needed to support MTB functionality.',
                    {
                        textBefore: 'Source code for the app is: ',
                        linkLabel: 'here',
                        linkUrl: 'https://github.com/FHIR/genomics-operations/tree/main/genomics-apps/mtb-app',
                        textAfter: '.'
                    },
                ],
            },
            {
                title: 'Patient Banner',
                items: [
                    'The banner at the top of the page stays in view as you scroll. Choose a patient from its MRN dropdown, or pick Enter custom MRN at the bottom of the list.',
                    'Below the banner, the Case Summary, Genomics Explorer, Imaging and AI Synthesis tabs switch views. The app starts with no patient selected, unless its link names one (see Sharing a Link): choose one from the MRN box in the banner. The first patient you choose opens on Case Summary if they have clinical data, otherwise on Genomics Explorer; after that your tab stays as you switch patients. Searches and results are kept while you look at the other tabs.',
                    'Patients are grouped into With clinical data (patients the app found on the clinical FHIR server) and Genomic data only. Switching patients clears the previous patient\'s genomic results; the search terms stay so you can rerun them.',
                    'For a patient with clinical data, the banner shows name, age, sex and date of birth, plus the latest stage (with the year it was assigned), ECOG performance status and cancer disease status from the patient\'s record. Hover over an item for its date and details.',
                    'When the patient is enrolled in a research study, an outlined On study chip with a flask icon follows the disease status, showing the study\'s ClinicalTrials.gov number (NCT…). Hover over it for the study title and enrollment date; click it to open the study on ClinicalTrials.gov. A patient in more than one study shows On 2 studies, with each study listed on hover. Screening and past enrollments aren\'t shown.',
                    'Stage is shown as recorded and is never recalculated. When metastases were recorded after a staging, the Case Summary notes it on that stage, so an early stage isn\'t mistaken for the current extent of disease.',
                    'The Dx dropdown starts with the patient\'s own primary cancer, as recorded. You can override it with a generic tumor type (Breast Cancer, Colorectal Cancer, Hepatocellular Carcinoma, Non-Small Cell Lung Cancer). A patient without clinical data starts with no Dx.',
                    'The Dx sets the cancer-specific gene-list presets, the Actionable, this tumor type filter, and the tumor type sent to the oncogenicity predictor. The predictor gets no tumor type when there is no Dx.',
                    'Actionable, this tumor type keeps A-level evidence whose cancer type, coded by CIViC in the Disease Ontology, is one listed for the Dx\'s tumor type, or is for all cancers or all solid tumors. With no tumor type the option isn\'t available, and Actionable, any tumor type applies instead.',
                    {
                        textBefore: 'A recorded diagnosis maps to a tumor type when its SNOMED CT code is in that tumor type\'s ',
                        linkLabel: 'VSAC',
                        linkUrl: 'https://vsac.nlm.nih.gov/',
                        textAfter: ' value set (exact code match), or is one of a few codes the app adds where the value set lacks them (the colorectal adenocarcinoma codes). Other diagnoses still appear in the Dx dropdown but set no presets or predictor tumor type.',
                    },
                ],
            },
            {
                title: 'Sharing a Link',
                items: [
                    'The address bar always names the current patient and tab, so you can copy it to share or bookmark what you are looking at. Opening the link goes straight to that patient and tab.',
                    'The link has two parts: mrn (the patient) and tab (summary, genomic, imaging or synthesis). On the AI Synthesis tab it can also end with a section, e.g. #cancer-drivers, which opens the synthesis at that section.',
                    {
                        textBefore: 'For example, ',
                        linkLabel: '?mrn=TCGA-DD-A1EH&tab=synthesis#treatment-options',
                        linkUrl: 'https://mtb-app-elimu1.vercel.app/?mrn=TCGA-DD-A1EH&tab=synthesis#treatment-options',
                        textAfter: ' opens TCGA-DD-A1EH\'s synthesis at its treatment options.',
                    },
                    'The browser\'s Back and Forward buttons move between the patients and tabs you have viewed.',
                    'A link restores the patient and tab only. Genomics Explorer searches, filters, selections and oncogenicity results aren\'t part of the link.',
                ],
            },
        ],
    },
    {
        title: 'Case Summary',
        sections: [
            {
                title: 'Overview',
                items: [
                    'The Case Summary shows the patient\'s clinical record from the FHIR server: cancer diagnosis and staging, a treatment timeline, lab and pathology results, imaging observations, assessments, vitals and social history, other conditions, allergies, family history and reports. Administrative records (practitioners, encounters, specimens and the like) aren\'t shown.',
                    'The bar of section links at the top of the Case Summary stays in view as you scroll; click one to jump to that section. The section you are viewing is highlighted.',
                    'Labels use the text the record\'s author wrote, else the code\'s display name, else the code itself.',
                    'Longer lists in the smaller cards scroll within their card, so the page layout stays the same however much data a patient has.',
                ],
            },
            {
                title: 'Cancer Diagnosis & Staging',
                items: [
                    'Shows the primary cancer as recorded, with its newest stage, histology, body site, onset and status, then each stage group with its T, N and M categories, then any metastases.',
                    'Stage is shown as recorded and is never recalculated. When metastases were recorded after a staging, that stage carries a note listing them.',
                ],
            },
            {
                title: 'Reported Variants',
                items: [
                    'Beside the diagnosis, Reported variants lists the genomic variants recorded from the lab\'s genetic reports, grouped by report (newest first) under the report\'s name and date. Hover over a report header for its specimen and performer.',
                    'Each variant shows its gene and change, its origin (germline or somatic) and the therapeutic implications reported for it: the drug, the predicted effect, and an Evidence pill with the level (A highest to E). Hover over a variant for its full HGVS and genomic location, and over an Evidence pill for the full level and the cancer type it applies to.',
                    'A structural variant shows its change type and the copy number when reported, for example ROS1 Copy number variation (1 copy); hover for its genomic location. A gene fusion shows both partners, for example CD74::ROS1 Gene fusion; hover for the report\'s note on it.',
                    'Variants are listed with the strongest evidence first; variants without an implication come last. A report without structured variants shows its conclusion instead.',
                    'These are the variants the lab chose to report, interpreted as of the report date. The Genomics Explorer holds the patient\'s complete genomic data with current annotations, so it can show variants the report left out (for example, below the lab\'s reporting thresholds or of uncertain significance) and newer evidence. That difference is expected, not an error. The card\'s "See full genomic data in Genomics Explorer" link opens the Explorer.',
                ],
            },
            {
                title: 'Treatment Timeline',
                items: [
                    'Shows every medication (active first, then inactive, each alphabetical), radiotherapy courses, procedures, cancer disease status and the dates of diagnosis and metastases, from the earliest event to today. Hover over a bar or marker for its dates and details.',
                    'Medication bars span the recorded dosing period; active ones run to the dashed Today line. When an order has no dosing period, its bar starts at the order date and its label says so. Disease status uses the record\'s own terms (Improved, Stable, Worsened), not RECIST response categories.',
                ],
            },
            {
                title: 'Lab & Pathology Results',
                items: [
                    'Everything recorded as a laboratory result, including tumor markers and pathology findings, one row per test with the latest value, reference range and flag. Sort by test name or date, and click a row for its full history; tests with 3 or more numeric values get a trend line.',
                ],
            },
            {
                title: 'Reports',
                items: [
                    'Reports are grouped by category, newest first; click a report\'s text to read all of it.',
                    'A report with images has an amber chip after its date, for example 4 image studies or 3 slides. Click it to open the Imaging tab with that report\'s images highlighted and the newest one in the viewer.',
                ],
            },
        ],
    },
    {
        title: 'Genomics Explorer',
        sections: [
            {
                title: 'Search Basics',
                items: [
                    'The Genomics Explorer searches the patient\'s complete genomic data set, with annotations that are current today. The Case Summary\'s Reported variants card shows only what the lab chose to report, as of the report date. So the Explorer can show variants that aren\'t on the report, and evidence that has changed since; that is expected, not an error.',
                    'Choose a patient in the banner before searching.',
                    'Enter one or more gene symbols separated by commas, for example: BRAF, EGFR, ALK.',
                    'You can also search by genomic range using zero-based RefSeq:start-end format, for example: NC_000007.14:55019016-55211628.',
                    'When the Dx has gene lists, use the Actionable Gene List or Extended Gene List preset buttons under the search box to load them. Hepatocellular Carcinoma has only an Extended Gene List.',
                ],
            },
            {
                title: 'Search Modes',
                items: [
                    'The app retrieves both simple variants and structural variants for the selected patient and searched region, along with select annotations, including therapeutic options.',
                    {
                        textBefore: 'When ',
                        linkLabel: 'Cat-VRS',
                        linkUrl: 'https://cat-vrs.ga4gh.org/en/stable/',
                        textAfter: ' queries is checked, therapeutic implication queries include constraint checking against Cat-VRS encoded knowledge.',
                    },
                ],
            },
            {
                title: 'Understanding the Results Table',
                items: [
                    'Results are grouped by the searched range or gene, each group under a band naming it and its variant count, and are sorted by Range by default. Click the arrow beside a column name to sort by that column (up for A-Z, down for Z-A).',
                    'Simple variants are labeled as SNV, MNV, or InDel.',
                    'Structural variants display the DNA change type first, followed by the genomic location in parentheses, and the copy number when available, for example Copy number variation (NC_000006.11:117609462-117747018) (1 copy). Hover over an insertion for its inserted sequence, when recorded.',
                    'A gene fusion displays its partner genes, for example CD74::ROS1 gene fusion.',
                    'A gene search includes 5 kb on each side of the gene, so promoter variants are found. The Molecular Consequence column names the annotation tool, snpEff or VEP. A structural variant\'s consequences are shown for the searched gene\'s transcripts only.',
                    'The Variant column may also show the first protein change below the main variant label when a molecular consequence is available.',
                ],
            },
            {
                title: 'Filtering and Table Controls',
                items: [
                    'Use Filters to open the sidebar filters for actionability, molecular consequences, therapeutic implications, and diagnostic implications.',
                    'Use Customize table to show or hide columns, change their order, resize them, and apply per-column filtering and sorting.',
                ],
            },
            {
                title: 'Reported Variants',
                items: [
                    'The results include the variants from the patient\'s genetic reports (the ones on the Case Summary\'s Reported variants card) that fall in the searched genes or ranges, alongside the genomic server\'s variants. A variant in both appears once.',
                    'A reported structural variant is the same as a server one when the change type, genomic location and copy number all agree. A reported gene fusion appears under each searched gene or range that holds one of its partners, so searching both partners shows it twice.',
                    'A Reported chip under the variant marks it; hover over it for the report or reports it came from. A variant the genomic server doesn\'t have has the same chip, and no molecular consequence, Dx implications or oncogenicity prediction, since those come from the server.',
                    'Therapeutic implications from a report carry a Report tag (hover for the report). When the genomic server has the same implication, it also keeps its CIViC entry link. Report implications count toward the actionability filters like any other.',
                    'The Reported genes preset fills the search box with the genes of the patient\'s reported variants. The Reported variants actionability option shows only reported variants, with all their implications.',
                ],
            },
            {
                title: 'Co-occurring Variants',
                items: [
                    'When the patient has every variant named in a CIViC molecular profile that combines variants (for example, EGFR L858R AND EGFR T790M), the Tx Implications cell starts with a Potentially relevant co-occurring variants box. Click it to open or close it.',
                    'Each profile name links to CIViC, followed by its evidence in the same format as other therapeutic implications. Drugs given together are joined with +, interchangeable drugs with or, and drugs given in sequence with then.',
                    'Matching uses the CIViC variant and molecular profile identifiers returned with each variant\'s therapeutic implications. Profiles involving copy number changes or other categorical variants are only found when Cat-VRS queries is checked. Profiles that use OR, NOT or wildtype, and fusion profiles, are not checked yet.',
                    'The box is not affected by the Filters options.',
                ],
            },
            {
                title: 'Selecting Variants and Pathways',
                items: [
                    'Use the checkboxes in the first column of the results table, or Select all shown, to select variants. Selected variants stay selected when you change filters; the bar at the bottom shows how many are hidden by current filters.',
                    'Click View on pathways (or the Pathways tab) to see the selected variants on the 10 TCGA oncogenic signaling pathways, ranked by how many of your selected genes each diagram contains.',
                    'In the diagrams, pink boxes are oncogenes and blue boxes are tumor suppressor genes. Boxes with a thick dark outline contain your selected variants. A dashed purple arc connects genes in a matching co-occurrence profile.',
                    'Click a gene to see the patient\'s variants in it, their therapeutic implications, and a link back to the row in the results table.',
                    'For more detail, See detailed pathway in Reactome (in the diagram header) opens the pathway in Reactome, a free, expert-curated pathway database, in a new tab. A clicked gene also links to the Reactome pathway where it acts, with the gene highlighted.',
                    {
                        textBefore: 'The diagrams are redrawn from Figure 2 of ',
                        linkLabel: 'Sanchez-Vega et al., Cell 2018',
                        linkUrl: 'https://doi.org/10.1016/j.cell.2018.03.035',
                        textAfter: ', with gene roles from the paper\'s Table S3. Selections are kept only in the current page view.',
                    },
                ],
            },
            {
                title: 'Oncogenicity Prediction Column',
                items: [
                    'The Oncogenicity Prediction column covers simple variants (SNVs, MNVs, and InDels) and structural variants (deletions, duplications, insertions, inversions, and copy number changes).',
                    'For a simple variant, click Compute prediction to run the oncogenicity predictor. The cell then shows a color-coded gauge, and selecting the gauge opens a detailed modal.',
                    'For a structural variant, Compute prediction shows a two-color gauge, yellow on the left and orange on the right: the needle points to orange for Possibly oncogenic, to yellow for VUS (a variant of uncertain significance), for the searched gene; after a range search, it names the genes that are possibly oncogenic under the gauge. Click the gauge for the reason, the submitted variant with its genome build (GRCh37 or GRCh38), and the rules tested: loss of function in a tumor suppressor, and amplification of an oncogene (at least 5 copies, in a tumor type where that amplification is a known driver). These rules are not a published standard and are not validated. Not assessable means the variant could not be sent (for example, no recorded copy number) or the predictor did not assess the searched gene.',
                    'A prediction can take up to a minute: the first annotation of a variant is slow, and so is the first prediction after a period of inactivity, while the prediction server starts. If a prediction fails, it is retried once automatically; if it still fails, the cell shows Prediction failed (hover for the reason) with a Retry button. If some of the evidence couldn\'t be retrieved, the gauge is marked Incomplete, with a Retry button, since the score may be too low.',
                    'The detailed modal shows the predictor version that made the prediction, the overall score, overall prediction, submitted variant, the tumor type sent to the predictor (when there was one), evidence-line scores, and caveats. You can also request extended evidence details from the same modal.',
                    'For a patient with clinical data, a prediction (simple or structural variant) is saved in their record and shown straight away the next time. If a newer version of the predictor has been released since it was made, it is computed again instead.',
                    'The prediction depends on the tumor type, so changing the Dx clears the predictions shown.',
                ],
            },
            {
                title: 'Links and Evidence',
                items: [
                    'Therapeutic implications can include external links such as CIViC entries and, for clinical trial matches, a Clinical Trial link.',
                    'Diagnostic and therapeutic evidence levels are shown in brackets within the table so you can compare the strength of support quickly.',
                    'Each therapeutic implication is listed once, at its highest evidence level: when CIViC gives the same drug, effect and cancer type more than once, only the strongest entry is shown. Implications from the patient\'s genetic reports are always shown, and when CIViC rates one higher than the report, both appear.',
                    'Therapeutic implications are ordered: the report\'s first, then those for the patient\'s tumor type (including pan-cancer evidence), then, under Other cancer types, the rest. Each group runs from the highest evidence level to the lowest, then by drug. Without a Dx tumor type, everything after the report\'s implications is one group.',
                    'The cell shows the first two implications; View all implications (with the number listed) shows the rest. The filters still look at every CIViC entry, so filtering on a lower evidence level finds a variant even when that entry is not listed.',
                    'If no implication or consequence is available for a variant, the table shows <none found>.',
                ],
            },
            {
                title: 'Practical Notes',
                items: [
                    'Large multi-gene searches are processed one search term at a time. The Status row under the search box shows a summary, a progress bar and a chip for each term; for long searches the chips stop after about two rows, and Show all lists every term in a scrolling box.',
                    'You can cancel an in-progress search with Cancel search in the Status row. Hide collapses the search box to one line showing the search terms and a status summary.',
                ],
            },
            {
                title: 'Example',
                items: [
                    'Patient Larry Lung (MRN L2345) is a 66 yo male, never-smoker, who presented May 10, 2023 with persistent intermittent dry cough, found to have a RLL lung mass on CXR. Chest CT and PET showed the RLL lung mass with right hilar adenopathy and additional pulmonary and bony metastases. Brain MRI with no evidence of intracranial metastases. Fine needle aspiration of the RLL lung mass showed adenocarcinoma, as did the left iliac biopsy specimen. Tumor genomic profiling has been performed and the clinical team now wants to see if the patient has any actionable variants.',
                    'Select MRN "L2345" in the banner and open the Genomics Explorer tab. The banner shows his stage, ECOG and latest disease status, and the Dx is set from his record to Adenocarcinoma of right lower lobe of lung, which maps to Non-Small Cell Lung Cancer.',
                    'Click Actionable Gene List to populate the search box with the predefined NSCLC actionable gene list, then run the search.',
                    'Use the Filters button to confirm that Actionable, this tumor type is selected by default, or switch actionability to Actionable, any tumor type, Possibly actionable, Reported variants, or None.',
                    'Use the same sidebar to apply additional filters for molecular consequences, therapeutic implications, and diagnostic implications.',
                    'With Cat-VRS queries checked, the Tx Implications for EGFR L858R start with Potentially relevant co-occurring variants, including EGFR L858R AND MET Amplification.',
                    'Tick the EGFR and MET variants and click View on pathways to see them on the RTK/RAS pathway, joined by a co-occurring variants arc.',
                ],
            },
        ],
    },
    {
        title: 'Imaging',
        sections: [
            {
                title: 'Image List',
                items: [
                    'The Imaging tab lists every imaging study in the patient\'s record (CT, PET/CT, MR, nuclear medicine and pathology slides), newest first, with its date, type, description and the report that discusses it.',
                    'Click a row to open that study in the viewer below; the open study\'s row is highlighted. The list then folds to one line showing what is open; click that line, or its arrow, to unfold it and pick another study.',
                    'Arriving from a report\'s image chip in the Case Summary, that report\'s studies are highlighted and its newest one is already open.',
                    'Patients with no images, including those with no clinical data, show a message instead.',
                ],
            },
            {
                title: 'Viewer',
                items: [
                    'Studies open in the NCI Imaging Data Commons viewer, inside the tab: scroll through CT and MR series, adjust the window, and pan and zoom slides. Use Full screen for more room. The tab widens with your browser window.',
                    'For slides, the viewer opens on the FFPE diagnostic slide when the study has one; the frozen-section slides are in the viewer\'s Slides list on the left.',
                    'Some studies carry AI-generated overlays from the Imaging Data Commons: tumor-infiltrating lymphocyte maps and nuclear outlines on slides, and lung, nodule, tumor or liver outlines on CT and PET/CT. They start switched off. On a slide, open Annotation Groups or Segmentations at the bottom of the viewer\'s right-hand panel and switch one on; on CT and PET/CT, double-click the SEG series in the viewer\'s series list.',
                    'For the synthetic demo patients, report dates are shifted to the present while the images keep their real dates, so the viewer shows a different date. An amber note above the viewer gives both. The report texts are also synthetic, so an image may not show what its report says.',
                ],
            },
        ],
    },
    {
        title: 'AI Synthesis',
        sections: [
            {
                title: 'Generating a Synthesis',
                items: [
                    'Open the AI Synthesis tab and click Generate synthesis. After a short progress display, the synthesis appears: the reason for the visit and the questions for the tumor board, a case summary, genomic findings, the cancer drivers (a bottom line, a table of drivers and a short explanation), information gaps, ranked treatment options with recruiting clinical trials, emerging evidence, and references.',
                    'The synthesis title and the Contents line stay in view as you scroll. Click a Contents link to scroll to that section; the address bar then links to it (see Sharing a Link).',
                    'In this demo the syntheses are pre-generated for some patients (the four original example patients and some of the generated TCGA patients) and labeled as such; other patients show that no synthesis is available. A future version could generate them live with an AI model.',
                    'A link that opens the AI Synthesis tab shows the synthesis straight away, without the Generate synthesis step.',
                    'A generated synthesis stays on the tab while you look at other tabs, and is cleared when you choose a different patient.',
                    'The synthesis is a research demonstration based on synthetic patients and is not for clinical use.',
                ],
            },
        ],
    },
    {
        title: 'Games',
        sections: [
            {
                title: 'Playing',
                items: [
                    'The Games tab has four games with a cancer genetics theme. The first three are short and don\'t need a patient to be selected; Tumor Board Challenge is built from the patient you have selected.',
                    'Mutation Hunter: compare a patient\'s coding sequence with the reference and name the kind of variant (silent, missense, nonsense, frameshift or in-frame deletion). The answer shows the protein change.',
                    'Target Match: a memory game pairing genomic alterations with targeted therapies approved for them.',
                    'Clone Control: choose each week\'s treatment to keep a simulated tumor in check for two years, balancing tumor burden, toxicity and the emergence of resistant clones.',
                    'Tumor Board Challenge: five years of the selected patient\'s cancer, a week at a time. The body view puts a magnified lens on each mass so you can see its subclones; ctDNA is reported weekly, scans every eight weeks. Choose from the lab report\'s level A and B options, standard of care for the cancer type, and the patient\'s own prior lines. Radiotherapy is offered while the disease is limited: at most three courses, never twice to the same mass, and it shrinks a mass rather than curing it. A treatment holiday is not just toxicity relief: off drug the sensitive bulk outgrows the resistant clones, so their share of the tumor falls with about a four-month half-life, which is the basis of re-challenge \u2014 but the tumor as a whole grows the whole time. Progression pauses the game and asks for the next line rather than ending it, but the patient can die: toxicity reaching 100%, about a kilogram of tumor, or a brain metastasis at 5 cm all end the run, each after a warning. The score is weeks of disease control. A chart of each mass\'s size at every scan shows which one is growing against the trend. The week slider rewinds the whole board — charts, body view and readouts — to that week, which is the way to ask why a past decision looked right at the time; with ground truth on, dragging it plays the subclone takeover back week by week. The clone history, which is the true subclone makeup rather than what a test would show, is part of the ground-truth view: revealing it marks the game assisted, after which it stays available whether the switch is on or off. It also appears once the five years are up. Only the cancer, its metastatic sites and the prior treatments come from the record. A record with no metastasis still plays: it starts from the primary alone, or from a local recurrence where the primary was resected, and about one patient in five spreads over the five years. Lesion sizes, subclones and everything that happens next are simulated, so it is a teaching simulation and never a prediction for that patient.',
                    'Best scores are kept in your browser. The games are for fun and learning and are not clinical guidance.',
                ],
            },
        ],
    },
];

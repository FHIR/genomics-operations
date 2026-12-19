// Tumor Board Challenge: the published figures the simulation is built on, and the drug tables.
//
// Every number here is either taken from a published series (the source is named beside it) or is an
// explicit estimate, marked ESTIMATE. The game shows these in its "About the model" panel, so a player
// can see what is calibrated and what is a guess. Nothing here is advice for a real patient.
//
// SOURCES. The published series behind the parameter table, kept here rather than in a design note so
// they stay with the numbers they justify.
//   Colorectal liver metastasis doubling time
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC6433312  (BJS Open 2019, Cucchetti et al.)
//     https://gut.bmj.com/content/64/Suppl_1/A454.1
//   Colorectal metastatic site frequencies
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC4945942
//     https://link.springer.com/article/10.1245/s10434-019-08100-5  (Ann Surg Oncol 2019)
//   Lung adenocarcinoma metastatic sites
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC10008679  (SEER)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC7606019
//   Breast metastatic sites
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC5432264  (SEER)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC6225920  (site patterns by subtype)
//   Hepatocellular extrahepatic sites
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC4065897
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC10000514  (SEER)
//   ctDNA lead time over imaging
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC10035379  (NSCLC, real world)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC9307306   (mixed solid tumors)
//   Response rate by line of therapy, colorectal
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC5759820   (real-world MSS cohort)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC10485289/table/AT1  (RECOURSE / TAS-102 context)
//   Metastatic seeding, monoclonal vs polyclonal
//     https://www.biorxiv.org/content/10.1101/825240v2.full  (pan-cancer paired primary/metastasis)
//     https://dx.doi.org/10.1158/2159-8290.CD-15-0120        (pancreatic polyclonality, Cancer Discov)
//     https://www.science.org/doi/10.1126/sciadv.aay9691     (colorectal clonal evolution, Sci Adv)
//   Lethal tumor burden, ~1e12 cells / 1 kg (a modelling convention, not a measured cutoff)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC3335074/figure/pone-0035689-g006
//     https://www.doccheck.com/en/detail/photos/7758-fractional-cell-kill-during-chemotherapy-idealized-progression
//   Drug-tolerant persisters
//     https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12391116/  (review)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC9279152        (colorectal persister lineages)
//     https://www.nature.com/articles/ncomms10690             (EGFR-lung drug-tolerant state)
//   Resistant-clone decay off treatment (the fitness cost)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC6657008  (Parseghian 2019, Ann Oncol; 4.4-month half-life)
//   Larotrectinib PFS and TRK resistance
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC8457788  (pooled analysis)
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC6859818  (resistance mechanisms)
//   RECIST 1.1
//     https://pmc.ncbi.nlm.nih.gov/articles/PMC2653917  (Eisenhauer et al., Eur J Cancer 2009)

export type CancerType = 'colorectal' | 'lung' | 'breast' | 'hcc';

export const CANCER_TYPE_LABEL: Record<CancerType, string> = {
  colorectal: 'colorectal',
  lung: 'lung adenocarcinoma',
  breast: 'triple-negative breast',
  hcc: 'hepatocellular',
};

/**
 * Where a new metastasis appears, as weights per cancer type. Published site frequencies overlap
 * (a patient can have several sites), so these are relative weights rather than probabilities.
 *
 * colorectal: liver 70%, lung 24%, distant nodes 16%, peritoneum 15% (German first-presentation cohort;
 *   Netherlands Cancer Registry for the peritoneal excess in right-sided disease)
 * lung: bone 41-44%, brain 26-29%, lung 18-32%, liver 11-20%, adrenal ~17% (SEER analyses)
 * breast: bone 54-66%, lung 14-30%, liver 10-26%, brain 1.6-7.3%; triple-negative shifts away from
 *   bone and toward brain, liver and lung, which is the weighting used here
 * hcc: lung 47-54%, lymph nodes 22-55%, bone 25-39%, adrenal 10-12%, brain ~1%
 */
export const METASTASIS_SITES: Record<CancerType, { site: string; label: string; weight: number }[]> = {
  colorectal: [
    { site: 'liver', label: 'Liver', weight: 70 },
    { site: 'lung', label: 'Lung', weight: 24 },
    { site: 'node', label: 'Distant lymph node', weight: 16 },
    { site: 'peritoneum', label: 'Peritoneum', weight: 15 },
    { site: 'bone', label: 'Bone', weight: 3 },
    { site: 'brain', label: 'Brain', weight: 1 },
  ],
  lung: [
    { site: 'bone', label: 'Bone', weight: 42 },
    { site: 'brain', label: 'Brain', weight: 28 },
    { site: 'lung', label: 'Lung', weight: 25 },
    { site: 'liver', label: 'Liver', weight: 16 },
    { site: 'adrenal', label: 'Adrenal gland', weight: 17 },
  ],
  breast: [
    { site: 'bone', label: 'Bone', weight: 50 },
    { site: 'lung', label: 'Lung', weight: 22 },
    { site: 'liver', label: 'Liver', weight: 20 },
    { site: 'brain', label: 'Brain', weight: 8 },
    { site: 'node', label: 'Distant lymph node', weight: 14 },
  ],
  hcc: [
    { site: 'lung', label: 'Lung', weight: 45 },
    { site: 'node', label: 'Lymph node', weight: 28 },
    { site: 'bone', label: 'Bone', weight: 27 },
    { site: 'adrenal', label: 'Adrenal gland', weight: 11 },
    { site: 'liver', label: 'Liver', weight: 30 },
  ],
};

/**
 * Volume doubling time in days, untreated, by site.
 *
 * Colorectal: liver recurrence median 32 days, lung 66, peritoneum 87 (In Vivo series of 1,941 patients);
 * untreated colorectal liver metastases mean 71-78 days (BJS Open 2019). 50 days is taken as the working
 * value for liver, between the recurrence median and the untreated mean.
 * Lung adenocarcinoma grows more slowly than colorectal; 150 days is the working value. ESTIMATE, as the
 * published spread for lung adenocarcinoma is wide.
 */
export const DOUBLING_DAYS: Record<CancerType, Record<string, number>> = {
  colorectal: { liver: 50, lung: 66, peritoneum: 87, node: 70, bone: 90, brain: 60, primary: 70 },
  lung: { lung: 150, bone: 160, brain: 110, liver: 120, adrenal: 150, node: 150, primary: 150 },
  breast: { bone: 170, lung: 140, liver: 110, brain: 100, node: 150, primary: 150 },
  hcc: { liver: 85, lung: 95, node: 110, bone: 130, adrenal: 120, primary: 85 },
};

// Response rate falls steeply with each line: real-world metastatic colorectal gives 63% (1L), 22% (2L),
// 11% (3L+). Applied as a multiplier on kill rate. A targeted drug matched to a present alteration is
// exempt, because its target does not care which line it is given in.
export const LINE_MULTIPLIER = [1, 1, 0.55, 0.3];

export function lineMultiplier(line: number) {
  return LINE_MULTIPLIER[Math.min(line, LINE_MULTIPLIER.length - 1)];
}

// ctDNA. Variant fraction below this is reported as undetectable. Molecular progression is called after
// this many consecutive weekly rises, which in play lands 3-6 weeks before the scan, matching published
// lead times (median 23 days in mixed solid tumors, ~1.5 months in NSCLC, up to 3.4 months on osimertinib).
export const CTDNA_FLOOR = 0.1;
export const CTDNA_RISES_FOR_MOLECULAR_PD = 3;
// Brain lesions shed little DNA into plasma, so a CNS-only progression can run quiet
export const CNS_SHEDDING = 0.1;

// Drug-tolerant persisters: a reversible, slow-cycling cell state, not a lineage (Sharma 2010; Russo 2019).
// ~0.3% of cells in the original PC9 work, ~8% of colorectal lineages at day 14 but <0.5% forming colonies.
// How much of a mass can be converting INTO the drug-tolerant state, not the share they end up at:
// once the cells around them are killed, persisters can be a third of what is left.
export const PERSISTER_CEILING = 0.05;
// Persisters do not divide while a drug is on: they are a slowly decaying residual, not a growing clone.
// Letting them grow made a deeper response produce earlier progression, which is backwards.
export const PERSISTER_GROWTH_FACTOR = 0;
// Weeks off treatment for persisters to revert to ordinary drug-sensitive cells. ESTIMATE: published
// drug holidays are measured in cell-culture passages, which do not convert to weeks in a patient.
export const PERSISTER_REVERSION_WEEKS = 10;
// Persisters switch off mismatch repair and switch on error-prone polymerases under targeted therapy,
// so resistance mutations arise from them far faster than from the bulk tumor (Russo 2019, Science).
export const PERSISTER_MUTABILITY = 25;

// RECIST 1.1
export const RECIST = {
  maxTargetLesions: 5,
  maxTargetPerOrgan: 2,
  // Progression: 20% above the nadir AND at least 5 mm absolute, or any new lesion
  progressionFraction: 0.2,
  progressionAbsoluteCm: 0.5,
  // Partial response: 30% below baseline
  responseFraction: 0.3,
  // A lesion is only reported once it is at least this big
  detectableCm: 0.5,
};

/**
 * The largest a mass at each site plausibly gets. Growth tails off as it approaches this (Gompertzian),
 * rather than doubling forever: a mass outgrows its blood supply and plateaus. The brain and lung
 * ceilings are low because of where they sit, not because the cells stop dividing sooner. ESTIMATES,
 * chosen from the upper end of what gets reported rather than from one series.
 */
export const MAX_DIAMETER_CM: Record<string, number> = {
  liver: 16, lung: 9, brain: 6, bone: 10, node: 8, peritoneum: 11, adrenal: 9, primary: 12,
};

/**
 * How often a metastasis is founded by more than one clone.
 *
 * Most are not: a pan-cancer analysis of paired primaries and metastases put monoclonal seeding at
 * about 76% and polyclonal at 24%. It varies by site. Peritoneal and diaphragmatic deposits stay
 * polyclonal while lung and liver lesions drift toward monoclonality, and brain metastases show
 * little or no polyclonal seeding, which has been attributed to the blood-brain barrier admitting
 * single cells rather than clusters. The primary is not seeded at all, so it keeps the full diversity.
 *
 * The consequence for the game is the point of modelling it: a mass founded by one clone is near-clonal
 * to begin with, so one metastasis can be almost entirely resistant while its neighbour is barely
 * touched. That is why a single mass grows while the rest shrink.
 */
export const POLYCLONAL_SEEDING: Record<string, number> = {
  brain: 0, peritoneum: 0.45, node: 0.3, bone: 0.25, adrenal: 0.25, liver: 0.18, lung: 0.18, primary: 1,
};

/**
 * After a monoclonal bottleneck the mass is near-clonal. The clones it did not descend from are present
 * only as what has arisen locally since, which is why metastases carry less heterogeneity than the
 * primary they came from.
 */
export const FOUNDING_CLONE_SHARE: [number, number] = [0.9, 0.99];
// A resistant clone is a minority of the cells on the move, so it founds a metastasis less often than
// the dominant clone does. Relative weights, not probabilities.
export const FOUNDING_WEIGHT = { founder: 2, resistant: 1 };

// Toxicity runs 0-100. At 100 the patient dies of treatment, so the game warns and stops the clock
// here first, giving the player a chance to call a holiday.
export const TOXICITY_WARNING = 85;

/**
 * Death from the cancer itself.
 *
 * 10^12 cells, about 1 kg, is the round-number lethal tumor burden used in log-cell-kill teaching
 * material and in metastasis modelling papers; roughly ten doublings above the 10^9 cells (1 g) at
 * which a mass becomes detectable. It is a modelling convention rather than a measured clinical
 * cutoff, and is marked as such in the game. Without it a player could progress through every line
 * for five years and reach 2.4 kg of tumor with the patient apparently well.
 */
export const LETHAL_BURDEN_CELLS = 1e12;
export const BURDEN_WARNING_CELLS = 6e11;

/**
 * The whole-body rule never catches a brain metastasis, which kills by mass effect at a size that is
 * trivial against a kilogram. Treated separately.
 */
export const CNS_LETHAL_DIAMETER_CM = 5;

export const SCAN_INTERVAL_WEEKS = 8;
export const TOTAL_WEEKS = 260;

// 1 cm^3 of tumor is taken as 1e9 cells, the usual working figure
export const CELLS_PER_CM3 = 1e9;

export type DrugClass = 'targeted' | 'chemo' | 'io' | 'antiangiogenic' | 'local' | 'holiday';
export type DrugSource = 'report' | 'soc' | 'prior' | 'unlocked' | 'local' | 'none';

export interface Drug {
  id: string;
  name: string;
  drugClass: DrugClass;
  source: DrugSource;
  // Evidence level as the lab report states it, e.g. "A" or "B"
  evidence?: string;
  // The report calls this drug ineffective because of a variant the tumor carries
  resistanceOnReport?: boolean;
  /**
   * Resistance keys this drug is defeated by. A clone carrying any of these survives it untouched.
   * Keys are mechanism families: NTRK, EGFR, ALK, KRAS, ANTI_EGFR, CHEMO, IO.
   */
  defeatedBy: string[];
  // The alteration that must be present for a targeted drug to do anything at all
  requiresTarget?: string;
  // Toxicity added per week on treatment
  toxPerWeek: number;
  // Part of the toxicity that does not reverse (oxaliplatin neuropathy is the usual example)
  cumulativeToxPerWeek?: number;
  // Whether the drug reaches the central nervous system at useful concentrations
  cnsPenetrant: boolean;
  note?: string;
}

// Base weekly kill fraction by class, before the line multiplier. Tuned so that continuous treatment
// against a matched tumor reaches progression at about the published PFS for that class; see
// calibrate() in tumorBoardEngine.ts.
// Toxicity is a weekly budget out of 100. The values on each drug below are set so that continuous
// single-agent chemotherapy reaches the ceiling at about a year, a doublet sooner, and a targeted drug
// can run for several years, which is roughly how long each is tolerated in practice.
export const BASE_KILL: Record<DrugClass, number> = {
  targeted: 0.22,
  chemo: 0.12,
  io: 0.1,
  antiangiogenic: 0.05,
  local: 0,
  holiday: 0,
};

// Persisters are what a deep response leaves behind, so a drug barely touches them. This is why the
// tumor stops shrinking at a residual rather than disappearing, and why responses are partial.
export const PERSISTER_KILL_FRACTION = 0.04;

export const HOLIDAY: Drug = {
  id: 'holiday',
  name: 'Treatment holiday',
  drugClass: 'holiday',
  source: 'none',
  defeatedBy: [],
  toxPerWeek: -3,
  cnsPenetrant: true,
  note: 'Toxicity recovers, persisters revert, and resistant clones lose ground to the sensitive bulk \u2014 but every clone grows',
};

/**
 * Stereotactic radiotherapy to a single mass, as given for oligometastatic disease.
 *
 * It is a course, not a drip: delivered once to one mass, then done. It does not cure. Reported local
 * control at 2 years is roughly 80-90%, so a course is modelled as killing most but not all of the
 * mass, and what survives regrows - which is what local recurrence is. It kills resistant and sensitive
 * cells alike, because ionising radiation does not care which drug a cell resists; that is the point
 * worth teaching. It treats only the mass it is aimed at and does nothing about the rest of the disease.
 */
export const RADIATION_KILL = 0.97;
// A course costs its toxicity once, not weekly, and part of it (fibrosis in the field) never reverses
export const RADIATION_TOXICITY = 12;
export const RADIATION_PERMANENT_TOXICITY = 4;
// Local therapy is offered for limited disease, and the same mass is not irradiated twice
export const MAX_RADIATION_COURSES = 3;
/**
 * Disease that has never spread seeds far less readily than disease that already has: it is localized
 * because the tumor has not shown metastatic competence, not merely because it is small. Stage II-III
 * colorectal cancer recurs distantly in roughly a quarter of patients over five years, so a game that
 * starts from the primary alone runs at this fraction of the metastatic seeding rate until the first
 * metastasis appears; after that the disease behaves like any other metastatic disease.
 * https://pmc.ncbi.nlm.nih.gov/articles/PMC5565227  (recurrence patterns after curative resection)
 */
/**
 * What a resistant clone gives up in growth rate to carry its resistance, as a fraction. This is the
 * parameter that makes a treatment holiday mean something: off drug, the sensitive bulk outgrows the
 * resistant clones and their share of the tumor falls, which is why anti-EGFR re-challenge works.
 *
 * Set from the one place this has been measured in patients. Parseghian 2019 tracked RAS and EGFR
 * mutant allele fraction in ctDNA after anti-EGFR withdrawal in colorectal cancer and found
 * exponential decay with a cumulative half-life of 4.4 months (~19 weeks), validated at 4.3 months in
 * a separate 73-patient cohort. The value is tuned so the simulation reproduces that 19 weeks, the
 * same way BASE_KILL is tuned to reproduce published PFS. Analytically a cost of 0.37 would give 19
 * weeks for a colorectal liver metastasis, from half-life = ln2 / (weekly growth rate x cost), but a
 * tumor regrowing off treatment is crowded, which slows the growth difference the decay depends on;
 * measured in a played-out game, 0.5 lands on 19 weeks and 0.37 on 25.
 * The same cost gives a slower decay in a slow-growing tumor, which is a consequence of the mechanism
 * rather than a separate assumption: the clone is outgrown, not killed.
 *
 * Applied only off treatment. Charging it under drug as well pushed first-line FOLFIRI past five years
 * without progression, because it is the resistant clone's growth that drives the tumor back over its
 * nadir. It is also double counting: under drug the clone's advantage is already that it survives the
 * kill, and the published cost is a disadvantage measured in the absence of therapy.
 * https://pmc.ncbi.nlm.nih.gov/articles/PMC6657008
 */
export const RESISTANCE_FITNESS_COST = 0.5;

export const LOCALIZED_SEED_MULTIPLIER = 0.06;

export const OLIGOMETASTATIC_LIMIT = 5;

export const RADIATION: Drug = {
  id: 'radiation',
  name: 'Radiation to one mass',
  drugClass: 'local',
  source: 'local',
  defeatedBy: [],
  // Charged once when the course is delivered, not per week; see RADIATION_TOXICITY
  toxPerWeek: 0,
  cnsPenetrant: true,
  note: 'One course to one mass. Kills most of it \u2014 resistant clones and drug-tolerant persisters alike \u2014 but does not cure it, and does nothing about the rest',
};

/**
 * Standard-of-care options per cancer type. Short lists of regimens that are actually given, so a player
 * cannot invent a combination no one would prescribe.
 */
export const STANDARD_OF_CARE: Record<CancerType, Drug[]> = {
  colorectal: [
    { id: 'folfox', name: 'FOLFOX', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 1.2, cumulativeToxPerWeek: 0.35, cnsPenetrant: false, note: 'Oxaliplatin neuropathy builds up and does not fully reverse' },
    { id: 'folfiri', name: 'FOLFIRI', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 1.3, cnsPenetrant: false },
    { id: 'bevacizumab', name: 'Bevacizumab', drugClass: 'antiangiogenic', source: 'soc', defeatedBy: [], toxPerWeek: 0.4, cnsPenetrant: false, note: 'Slows every mass a little; given with chemotherapy' },
    { id: 'tas102', name: 'Trifluridine/tipiracil', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 1.1, cnsPenetrant: false, note: 'Later-line chemotherapy' },
  ],
  lung: [
    { id: 'carbo-pem', name: 'Carboplatin + pemetrexed', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 1.3, cnsPenetrant: false },
    { id: 'docetaxel', name: 'Docetaxel', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 1.5, cnsPenetrant: false },
    { id: 'pembrolizumab', name: 'Pembrolizumab', drugClass: 'io', source: 'soc', defeatedBy: ['IO'], toxPerWeek: 0.35, cnsPenetrant: true, note: 'Works best with high PD-L1 or high tumor mutational burden' },
  ],
  breast: [
    { id: 'pembro-chemo', name: 'Pembrolizumab + chemotherapy', drugClass: 'io', source: 'soc', defeatedBy: ['IO'], toxPerWeek: 1.3, cnsPenetrant: true, note: 'For PD-L1 CPS 10 or above' },
    { id: 'sacituzumab', name: 'Sacituzumab govitecan', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 1.5, cnsPenetrant: false },
    { id: 'capecitabine', name: 'Capecitabine', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 0.8, cnsPenetrant: false },
    { id: 'carboplatin', name: 'Carboplatin', drugClass: 'chemo', source: 'soc', defeatedBy: ['CHEMO'], toxPerWeek: 1.2, cnsPenetrant: false },
  ],
  hcc: [
    { id: 'atezo-bev', name: 'Atezolizumab + bevacizumab', drugClass: 'io', source: 'soc', defeatedBy: ['IO'], toxPerWeek: 0.7, cnsPenetrant: true },
    { id: 'lenvatinib', name: 'Lenvatinib', drugClass: 'targeted', source: 'soc', defeatedBy: [], toxPerWeek: 0.9, cnsPenetrant: false, note: 'Multi-kinase inhibitor, not matched to one alteration' },
    { id: 'regorafenib', name: 'Regorafenib', drugClass: 'targeted', source: 'soc', defeatedBy: [], toxPerWeek: 1.1, cnsPenetrant: false, note: 'Multi-kinase inhibitor, later line' },
  ],
};

// Combinations a player may build, beyond the regimens already listed as single entries above. Each pair
// is one that is actually given. Toxicity adds; kill is sub-additive (see combinedKill in the engine).
export const ALLOWED_COMBINATIONS: Record<CancerType, [string, string][]> = {
  colorectal: [['folfox', 'bevacizumab'], ['folfiri', 'bevacizumab']],
  lung: [['carbo-pem', 'pembrolizumab']],
  breast: [['carboplatin', 'pembro-chemo']],
  hcc: [],
};

/**
 * Acquired resistance mechanisms, by the target family the drug hits. These are the real mechanisms for
 * each class, used so the game names something a clinician would recognise, but which clone appears in
 * which patient is simulated, not predicted. Each is labelled "illustrative mechanism" in the UI.
 */
/**
 * How much resistance is already present before the drug is ever given, as a log10 fraction of the mass.
 * A specific kinase-domain mutation is rare; resistance to chemotherapy or immunotherapy is reached by
 * many routes at once (efflux, a raised apoptotic threshold, antigen-presentation loss), so it starts
 * far more common. This is the main thing that decides how long each class of drug holds.
 */
export const PRE_EXISTING_RESISTANCE: Record<string, [number, number]> = {
  NTRK: [-5.5, -3.5], EGFR: [-5.5, -3.5], ALK: [-5.5, -3.5], KRAS: [-5.5, -3.5], ANTI_EGFR: [-4.5, -2.5],
  CHEMO: [-2.6, -1.3], IO: [-2.6, -1.3],
};
export const DEFAULT_PRE_EXISTING: [number, number] = [-5, -3];

/**
 * Each family lists several real mechanisms, not one, because resistance that arises twice arises
 * twice differently. Two masses that both become resistant to the same drug usually do it by
 * different mutations - convergent evolution - and under anti-EGFR therapy several distinct RAS
 * mutations are routinely seen in one patient's plasma at the same time. Every independent origin in
 * the game takes the next mechanism on its family's list, so it gets its own marker and its own colour.
 */
export const RESISTANCE_MECHANISMS: Record<string, { label: string; variants: string[] }> = {
  NTRK: { label: 'TRK-inhibitor resistance', variants: ['NTRK3 G623R', 'NTRK3 G595R', 'NTRK3 G667C', 'NTRK3 G623E', 'MET amplification', 'BRAF V600E bypass'] },
  EGFR: { label: 'EGFR-inhibitor resistance', variants: ['EGFR C797S', 'EGFR L718Q', 'EGFR G724S', 'MET amplification', 'HER2 amplification', 'small-cell transformation'] },
  ALK: { label: 'ALK-inhibitor resistance', variants: ['ALK G1202R', 'ALK I1171N', 'ALK L1196M', 'ALK G1269A', 'MET amplification', 'KIT amplification'] },
  KRAS: { label: 'KRAS G12C-inhibitor resistance', variants: ['KRAS Y96D', 'KRAS H95Q', 'KRAS R68S', 'KRAS G12D second allele', 'MET amplification', 'RTK rebound'] },
  ANTI_EGFR: { label: 'anti-EGFR resistance', variants: ['KRAS Q61H', 'KRAS G12V', 'NRAS Q61K', 'EGFR S492R', 'BRAF V600E', 'HER2 amplification'] },
  CHEMO: { label: 'chemotherapy resistance', variants: ['ABCB1 amplification', 'ABCC1 overexpression', 'TOP1 loss', 'TP53 biallelic loss', 'SLC31A1 loss', 'apoptotic threshold shift'] },
  IO: { label: 'immunotherapy resistance', variants: ['B2M loss', 'JAK1 loss of function', 'HLA class I loss', 'JAK2 loss of function', 'antigen-presentation silencing', 'IFN-gamma pathway loss'] },
};

/**
 * Pick a mechanism no other lineage is already using.
 *
 * Cycling the list with a modulo gave a second lineage the same name and the same plasma marker as an
 * earlier one, so two genuinely independent clones were indistinguishable in the key and in the ctDNA
 * chart - the very thing that naming each origin separately was meant to fix. Past the end of the list
 * the event is numbered instead, because a repeat of the same mechanism in a different mass is still a
 * separate event.
 */
export function nextVariant(family: string, taken: Iterable<string | undefined>) {
  const mechanism = RESISTANCE_MECHANISMS[family];
  if (!mechanism) return family;
  const used = new Set([...taken].filter(Boolean) as string[]);
  const free = mechanism.variants.find((variant) => !used.has(variant));
  if (free) return free;
  for (let n = 2; ; n += 1) {
    for (const variant of mechanism.variants) {
      const candidate = `${variant} (event ${n})`;
      if (!used.has(candidate)) return candidate;
    }
  }
}

// Which target family a drug name belongs to, so a sensitivity implication from the lab report can be
// matched to the resistance mechanism that defeats it
export const DRUG_TARGET_FAMILY: { pattern: RegExp; family: string; cns: boolean }[] = [
  { pattern: /larotrectinib|entrectinib|selitrectinib|repotrectinib/i, family: 'NTRK', cns: true },
  { pattern: /osimertinib/i, family: 'EGFR', cns: true },
  { pattern: /gefitinib|erlotinib|afatinib|dacomitinib/i, family: 'EGFR', cns: false },
  { pattern: /alectinib|lorlatinib|brigatinib/i, family: 'ALK', cns: true },
  { pattern: /crizotinib|ceritinib/i, family: 'ALK', cns: false },
  { pattern: /sotorasib|adagrasib/i, family: 'KRAS', cns: false },
  { pattern: /cetuximab|panitumumab/i, family: 'ANTI_EGFR', cns: false },
  { pattern: /trastuzumab|pertuzumab|lapatinib|tucatinib/i, family: 'HER2', cns: false },
  { pattern: /pembrolizumab|nivolumab|atezolizumab|durvalumab/i, family: 'IO', cns: true },
  { pattern: /olaparib|niraparib|talazoparib|rucaparib/i, family: 'PARP', cns: false },
];

// The later-line drug that covers a mechanism, offered once ctDNA shows that mechanism has emerged
export const UNLOCKED_BY_MECHANISM: Record<string, { name: string; cns: boolean; tox: number }> = {
  NTRK: { name: 'Selitrectinib', cns: true, tox: 0.45 },
  EGFR: { name: 'Fourth-generation EGFR inhibitor', cns: true, tox: 0.45 },
  ALK: { name: 'Lorlatinib', cns: true, tox: 0.5 },
};

export function targetFamily(drugName: string) {
  return DRUG_TARGET_FAMILY.find((entry) => entry.pattern.test(drugName));
}

/**
 * Toxicity in this game runs 0 to 100, and at 100 the patient is forced off treatment. A drug's
 * toxPerWeek is how many points it adds each week, which means nothing to a player on its own, so the
 * UI shows what it actually implies: how long the drug could be given without a break.
 */
export function weeksToForcedBreak(drug: Drug) {
  return drug.toxPerWeek > 0 ? Math.round(100 / drug.toxPerWeek) : Infinity;
}

export function formatWeeks(weeks: number) {
  if (!Number.isFinite(weeks)) return 'indefinitely';
  if (weeks >= 104) return `${Math.round(weeks / 52)} years`;
  if (weeks >= 52) return `${(weeks / 52).toFixed(1)} years`;
  if (weeks >= 8) return `${Math.round(weeks / 4.345)} months`;
  return `${weeks} weeks`;
}

export interface ToleranceNote { short: string; detail: string; tone: 'good' | 'ok' | 'bad' }

/**
 * What a drug costs the patient, named and in the same unit as the toxicity gauge the player is
 * already watching, which runs 0 to 100%. Two earlier attempts at this were both unclear: "tox
 * +0.45/wk" gave a number with no unit and no quantity named, and "4 years non-stop" named no
 * quantity at all and read like a duration of benefit. The hover adds what the rate implies.
 */
export function tolerance(drug: Drug): ToleranceNote | null {
  if (drug.toxPerWeek < 0) {
    return {
      short: `toxicity \u2212${Math.abs(drug.toxPerWeek)}%/wk`,
      detail: `Off treatment, toxicity falls by about ${Math.abs(drug.toxPerWeek)} percentage points a week and the patient recovers.`,
      tone: 'good',
    };
  }
  if (drug.toxPerWeek === 0) return { short: 'no weekly toxicity', detail: 'Adds no toxicity for each week it is given.', tone: 'good' };
  const weeks = weeksToForcedBreak(drug);
  const permanent = drug.cumulativeToxPerWeek
    ? ` About ${Math.round((drug.cumulativeToxPerWeek / drug.toxPerWeek) * 100)}% of that does not reverse.`
    : '';
  return {
    short: `toxicity +${drug.toxPerWeek}%/wk`,
    detail: `Adds ${drug.toxPerWeek} percentage points to the toxicity gauge each week it is given. At that rate the patient reaches 100% and is forced to take a break in about ${formatWeeks(weeks)} of continuous treatment.${permanent}`,
    // Green can be given for years, red under a year; the chemotherapy regimens sit within weeks of
    // each other in between, so no boundary runs through them
    tone: weeks >= 156 ? 'good' : weeks >= 52 ? 'ok' : 'bad',
  };
}

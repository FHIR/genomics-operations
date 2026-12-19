/**
 * Turns a patient's clinical record into a Tumor Board Challenge starting board.
 *
 * Only three things come from the record: which cancer it is, where the masses are, and which
 * treatments the patient has already had. Everything else - lesion sizes, subclone mix, what happens
 * next - is simulated, because the record does not hold it. Synthetic imaging reports name sites and
 * dates but never sizes, so inventing sizes contradicts nothing.
 *
 * Week 0 is today, so nothing the game simulates can land on the record's own timeline.
 */
import type { CaseSummaryData } from '@/lib/caseSummary';
import type { Condition, CodeableConcept, FhirResource } from '@/types/fhir';
import { conceptLabel } from '@/lib/clinicalSummary';
import { type CrosswalkRow, mapCodingsToTumorType } from '@/cancerFilter/tumorTypeCrosswalk';
import {
  type CancerType,
  type Drug,
  ALLOWED_COMBINATIONS,
  CANCER_TYPE_LABEL,
  DOUBLING_DAYS,
  HOLIDAY,
  RADIATION,
  STANDARD_OF_CARE,
  targetFamily,
} from './tumorBoardData';
import type { ScenarioInput } from './tumorBoardEngine';

export interface Scenario {
  cancerType: CancerType;
  cancerLabel: string;
  seed: number;
  input: ScenarioInput;
  // Every drug the player may choose at week 0, in the order they are offered
  catalog: Drug[];
  // Pairs of catalog ids that may be given together
  combinations: [string, string][];
  // Gene symbols the report names, so a targeted drug knows whether its target is there
  presentTargets: string[];
  // Shown under the board, so the player can see what was taken from the record
  provenance: string[];
}

export interface UnplayableScenario {
  playable: false;
  reason: string;
}

/** The crosswalk's gene-list categories, which are the same four cancers the game covers. */
const CATEGORY_TO_TYPE: Record<string, CancerType> = {
  'Colorectal Cancer': 'colorectal',
  'Hepatocellular Carcinoma': 'hcc',
  'Non-Small Cell Lung Cancer': 'lung',
  'Breast Cancer': 'breast',
};

/**
 * Fallback for a primary whose codes are not in the crosswalk: the words of its text, every coding
 * display and its body site.
 */
const CANCER_PATTERNS: { pattern: RegExp; type: CancerType }[] = [
  { pattern: /colorect|colon|rectal|rectum|caecum|cecum|sigmoid/i, type: 'colorectal' },
  { pattern: /hepatocellular|\bhcc\b|liver cell carcinoma/i, type: 'hcc' },
  { pattern: /lung|bronch|pulmonary (adeno|carcinoma)/i, type: 'lung' },
  { pattern: /breast|mammary/i, type: 'breast' },
];

/** Which anatomic site a metastasis Condition names, mapped onto the sites the game can draw. */
const SITE_PATTERNS: { pattern: RegExp; site: string; label: string }[] = [
  { pattern: /brain|cerebr|cerebell|intracranial|leptomening/i, site: 'brain', label: 'Brain' },
  { pattern: /liver|hepatic/i, site: 'liver', label: 'Liver' },
  { pattern: /lung|pulmonary|pleura|bronch/i, site: 'lung', label: 'Lung' },
  { pattern: /bone|osseous|vertebr|rib|ilium|iliac|femur|sacr|spine|skelet/i, site: 'bone', label: 'Bone' },
  { pattern: /adrenal/i, site: 'adrenal', label: 'Adrenal gland' },
  { pattern: /periton|omentum|mesenter/i, site: 'peritoneum', label: 'Peritoneum' },
  { pattern: /lymph|node|nodal/i, site: 'node', label: 'Lymph node' },
];

/** A procedure that took the primary out, so the game should not draw one. */
const RESECTION = /colectomy|hemicolectomy|proctectomy|resection|lobectomy|pneumonectomy|mastectomy|lumpectomy|hepatectomy|excision of/i;

const CHEMO_NAMES = /folfox|folfiri|folfirinox|capecitabine|fluorouracil|5-fu|oxaliplatin|irinotecan|carboplatin|cisplatin|pemetrexed|docetaxel|paclitaxel|gemcitabine|doxorubicin|cyclophosphamide|etoposide|trifluridine|sacituzumab|datopotamab|topotecan|vinorelbine/i;

function conditionText(condition: Condition) {
  const site = condition.bodySite?.map((entry) => conceptLabel(entry as CodeableConcept)).filter(Boolean).join(' ');
  return [conceptLabel(condition.code), site].filter(Boolean).join(' ');
}

function medicationText(resource: FhirResource, index: Map<string, FhirResource>) {
  const direct = resource.medicationCodeableConcept as CodeableConcept | undefined;
  if (direct) return conceptLabel(direct) ?? '';
  const reference = (resource.medicationReference as { reference?: string } | undefined)?.reference;
  const resolved = reference ? index.get(reference) : undefined;
  return conceptLabel(resolved?.code as CodeableConcept | undefined) ?? '';
}

/** A stable seed per patient, so the same MRN always gets the same board. */
export function seedFromMrn(mrn: string) {
  let hash = 2166136261;
  for (let i = 0; i < mrn.length; i += 1) {
    hash ^= mrn.charCodeAt(i);
    hash = Math.imul(hash, 16777619);
  }
  return (hash >>> 0) % 1000000 || 1;
}

function makeRandom(seed: number) {
  let state = seed % 2147483647;
  if (state <= 0) state += 2147483646;
  return () => {
    state = (state * 16807) % 2147483647;
    return (state - 1) / 2147483646;
  };
}

/**
 * A plausible size for a mass the record names but does not measure. Big enough to be a RECIST target
 * lesion, small enough to be one a tumor board would treat rather than one that has already won.
 */
function diameterFor(site: string, random: () => number) {
  const base: Record<string, [number, number]> = {
    liver: [2.4, 6.5],
    lung: [1.4, 3.6],
    bone: [1.6, 4.0],
    brain: [1.0, 2.6],
    node: [1.2, 2.8],
    adrenal: [1.6, 3.6],
    peritoneum: [1.2, 3.0],
    primary: [3.0, 7.0],
  };
  const [low, high] = base[site] ?? [1.5, 4.0];
  return Math.round((low + random() * (high - low)) * 10) / 10;
}

/**
 * Which cancer the record is about. By code first, through the same crosswalk the Dx dropdown uses:
 * code.text often carries the histology alone ("Mucinous (Colloid) Carcinoma"), which names no organ.
 */
function detectCancerType(data: CaseSummaryData, crosswalk: CrosswalkRow[]) {
  for (const { condition } of data.primaryCancers) {
    const category = mapCodingsToTumorType(condition.code?.coding, crosswalk).geneListCategory;
    if (category && CATEGORY_TO_TYPE[category]) return CATEGORY_TO_TYPE[category];
  }
  const words = data.primaryCancers.flatMap(({ condition }) => [
    condition.code?.text,
    ...(condition.code?.coding ?? []).map((coding) => coding.display),
    ...(condition.bodySite ?? []).flatMap((site) => [site.text, ...(site.coding ?? []).map((coding) => coding.display)]),
  ]).filter(Boolean).join(' | ');
  return CANCER_PATTERNS.find((entry) => entry.pattern.test(words))?.type;
}

/** Mechanism families the patient has already failed, so resistance to them starts established. */
function priorResistance(data: CaseSummaryData) {
  const families = new Set<string>();
  const names: string[] = [];
  for (const resource of data.medications) {
    const status = resource.status as string | undefined;
    // Only a line that has ended counts as one the patient progressed through
    if (status && !['completed', 'stopped', 'not-taken'].includes(status)) continue;
    const label = medicationText(resource, data.index);
    if (!label) continue;
    names.push(label);
    const family = targetFamily(label);
    if (family) families.add(family.family);
    else if (CHEMO_NAMES.test(label)) families.add('CHEMO');
  }
  return { families: [...families], names };
}

/** Gene symbols the lab report names, so a targeted drug can tell whether its target is present. */
function presentTargets(data: CaseSummaryData) {
  const genes = new Set<string>();
  for (const group of data.reportedVariants.groups) {
    for (const variant of group.variants) {
      if (variant.gene) for (const part of variant.gene.split(/::|\s*-\s*/)) genes.add(part.trim().toUpperCase());
    }
  }
  return [...genes].filter(Boolean);
}

/**
 * The drug list: level A/B implications from the lab report, then standard of care for the cancer type,
 * then the patient's own prior lines marked as such. Deliberately not the Genomics Explorer's
 * implications, which are far too many to put in front of a player.
 */
function buildCatalog(data: CaseSummaryData, cancerType: CancerType, prior: string[]) {
  const catalog: Drug[] = [];
  const seen = new Set<string>();
  const add = (drug: Drug) => {
    const key = drug.name.toLowerCase();
    if (seen.has(key)) return;
    seen.add(key);
    catalog.push(drug);
  };

  for (const group of data.reportedVariants.groups) {
    for (const variant of group.variants) {
      for (const implication of variant.implications) {
        if (!implication.drug) continue;
        if (implication.level !== 'A' && implication.level !== 'B') continue;
        const resistance = /resistan|lack of response|ineffective/i.test(implication.implication ?? '');
        const family = targetFamily(implication.drug);
        // Only a drug we recognise is treated as targeted. A report entry like "Platinum Doublet" is
        // chemotherapy: calling it targeted gave it the strongest kill in the game, exempted it from
        // the line multiplier and charged it a targeted drug's mild toxicity.
        const drugClass = family?.family === 'IO' ? 'io' as const : family ? 'targeted' as const : 'chemo' as const;
        add({
          id: `report-${implication.drug.toLowerCase().replace(/[^a-z0-9]+/g, '-')}`,
          name: implication.drug,
          drugClass,
          source: 'report',
          evidence: implication.level,
          resistanceOnReport: resistance,
          defeatedBy: family ? [family.family] : [],
          // The gene is what the drug needs only when the report predicts benefit. On a resistance
          // entry the gene is the reason it will not work, so requiring it would be backwards.
          requiresTarget: resistance ? undefined : variant.gene?.split(/::/)[0]?.toUpperCase(),
          // A matched targeted drug is better tolerated than chemotherapy and is given for years
          toxPerWeek: drugClass === 'io' ? 0.35 : drugClass === 'targeted' ? 0.45 : 1.1,
          cnsPenetrant: family?.cns ?? false,
          note: resistance
            ? 'The report calls this one ineffective for this tumor: it will not touch the disease, and it will still cost toxicity'
            : undefined,
        });
      }
    }
  }

  for (const drug of STANDARD_OF_CARE[cancerType]) {
    const isPrior = prior.some((name) => name.toLowerCase().includes(drug.name.toLowerCase().split(' ')[0]));
    add(isPrior
      ? { ...drug, source: 'prior', note: 'Already given; the patient progressed on it' }
      : drug);
  }

  add(RADIATION);
  add(HOLIDAY);
  return catalog;
}

export function buildScenario(data: CaseSummaryData, mrn: string, crosswalk: CrosswalkRow[]): Scenario | UnplayableScenario {
  const cancerType = detectCancerType(data, crosswalk);
  if (!cancerType) {
    return { playable: false, reason: 'The game covers colorectal, lung, breast and hepatocellular cancer. This record is not one of them.' };
  }

  const random = makeRandom(seedFromMrn(mrn));
  const provenance: string[] = [];
  const lesions: { site: string; label: string; diameterCm: number }[] = [];

  // Metastases first: each Condition the record names becomes one mass
  const used = new Map<string, number>();
  for (const condition of data.metastases) {
    const text = conditionText(condition);
    const match = SITE_PATTERNS.find((entry) => entry.pattern.test(text));
    if (!match) continue;
    const count = (used.get(match.site) ?? 0) + 1;
    used.set(match.site, count);
    lesions.push({
      site: match.site,
      label: count > 1 ? `${match.label} ${count}` : match.label,
      diameterCm: diameterFor(match.site, random),
    });
  }

  // The primary, unless a later procedure took it out
  const resected = data.procedures.some((procedure) => RESECTION.test(conceptLabel(procedure.code as CodeableConcept | undefined) ?? ''));
  const primaryLabel = conceptLabel(data.primaryCancers[0]?.condition.code) ?? 'Primary tumor';

  if (lesions.length) {
    provenance.push(`${lesions.length} metastatic ${lesions.length === 1 ? 'site' : 'sites'} from the record: ${lesions.map((entry) => entry.label).join(', ')}.`);
    if (resected) {
      provenance.push('The primary is not drawn: the record shows it was resected.');
    } else {
      lesions.unshift({ site: 'primary', label: primaryLabel, diameterCm: diameterFor('primary', random) });
    }
  } else if (!resected) {
    // Localized disease. The game starts from the primary alone, and metastases may seed during play,
    // which is the thing worth watching for in a patient like this.
    lesions.push({ site: 'primary', label: primaryLabel, diameterCm: diameterFor('primary', random) });
    provenance.push('The record shows no metastasis, so play starts from the primary alone. Whether it spreads over the five years is simulated, not taken from the record.');
  } else {
    // Resected and no metastasis recorded: nothing measurable, so the game models a recurrence at the
    // primary site. It is invented, and the note says so.
    lesions.push({ site: 'primary', label: `${primaryLabel} (recurrence)`, diameterCm: 1.2 + random() * 1.6 });
    provenance.push('The record shows a resected primary and no metastasis, so there is nothing measurable to start from. The game invents a local recurrence; it is not in the record.');
  }

  const prior = priorResistance(data);
  if (prior.families.length) {
    provenance.push(`Resistance starts established to: ${prior.families.join(', ')}, because the record shows prior treatment in ${prior.families.length === 1 ? 'that class' : 'those classes'}.`);
  }

  const targets = presentTargets(data);
  const catalog = buildCatalog(data, cancerType, prior.names);
  provenance.push('Lesion sizes and subclone mix are invented: the record does not measure them.');

  return {
    cancerType,
    cancerLabel: CANCER_TYPE_LABEL[cancerType],
    seed: seedFromMrn(mrn),
    input: {
      cancerType,
      seed: seedFromMrn(mrn),
      lesions,
      establishedResistance: prior.families,
      founderLabel: `${CANCER_TYPE_LABEL[cancerType]} founder clone`,
      founderMarker: targets[0],
    },
    catalog,
    combinations: ALLOWED_COMBINATIONS[cancerType],
    presentTargets: targets,
    provenance,
  };
}

/** Doubling time for a site, so the view can explain why one mass outgrows another. */
export function doublingDaysFor(cancerType: CancerType, site: string) {
  return DOUBLING_DAYS[cancerType][site] ?? DOUBLING_DAYS[cancerType].primary;
}

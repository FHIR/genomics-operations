// Tumor Board Challenge: the simulation.
//
// A tumor is a set of masses ("lesions"), each holding a count of cells per clone. One step is one week:
// drugs kill the cells they can reach, survivors grow, new resistant clones arise, metastases seed, and
// toxicity moves. Clone Control's ideas carry over (pre-existing resistance, a fitness cost, holidays) but
// this works on clone counts rather than a grid of cells, so it scales to a whole body over five years.
//
// Two different things resist treatment here, and they behave differently:
//   - a genetic subclone descends from one cell, so it expands as a patch, is inherited by any metastasis
//     it seeds, and carries a variant that shows in ctDNA;
//   - drug-tolerant persisters are a reversible cell state any cell can enter, so they are scattered
//     single cells, revert off treatment, carry no DNA marker, and are the reservoir that genetic
//     resistance emerges from.
//
// This is a teaching simulation, not a prediction for any patient.

import {
  BASE_KILL,
  CancerType,
  CELLS_PER_CM3,
  CNS_SHEDDING,
  CTDNA_FLOOR,
  CTDNA_RISES_FOR_MOLECULAR_PD,
  DEFAULT_PRE_EXISTING,
  DOUBLING_DAYS,
  Drug,
  FOUNDING_CLONE_SHARE,
  FOUNDING_WEIGHT,
  POLYCLONAL_SEEDING,
  MAX_DIAMETER_CM,
  MAX_RADIATION_COURSES,
  RADIATION_KILL,
  RADIATION_PERMANENT_TOXICITY,
  RADIATION_TOXICITY,
  lineMultiplier,
  METASTASIS_SITES,
  PERSISTER_CEILING,
  PERSISTER_GROWTH_FACTOR,
  PERSISTER_KILL_FRACTION,
  PERSISTER_MUTABILITY,
  PERSISTER_REVERSION_WEEKS,
  PRE_EXISTING_RESISTANCE,
  RECIST,
  nextVariant,
  RESISTANCE_MECHANISMS,
  SCAN_INTERVAL_WEEKS,
  TOTAL_WEEKS,
  TOXICITY_WARNING,
  LOCALIZED_SEED_MULTIPLIER,
  RESISTANCE_FITNESS_COST,
  LETHAL_BURDEN_CELLS,
  BURDEN_WARNING_CELLS,
  CNS_LETHAL_DIAMETER_CM,
} from './tumorBoardData';

// Mutation rate per cell division for one resistance mechanism. Within the usual 1e-7 to 1e-9 range;
// the value sets how often resistance appears before treatment starts rather than after.
const MUTATION_RATE = 2e-8;
// A resistant clone pays a small growth penalty, so sensitive cells regain ground off treatment
// Weekly chance of seeding a new metastasis, per unit of growing tumor
const SEED_RATE = 0.0016;
// How much resistance pre-dates treatment is set per mechanism in tumorBoardData, and drawn
// log-uniformly the first time the drug is used, which is what makes each game differ.

export type CloneKind = 'founder' | 'genetic' | 'persister';

export interface Clone {
  id: string;
  label: string;
  kind: CloneKind;
  // Mechanism families this clone defeats, e.g. ['NTRK']
  resists: string[];
  // The variant seen in plasma; persisters have none
  marker?: string;
  // Fraction of growth rate given up for resistance
  fitnessCost: number;
  parentId?: string;
  // Week it first appeared, for the history
  bornWeek: number;
  // The mass this lineage arose in; absent when it pre-dates the disease spreading
  originLesionId?: string;
}

export interface Lesion {
  id: string;
  site: string;
  label: string;
  // cells per clone id
  cells: Record<string, number>;
  doublingDays: number;
  // The size this mass started at: its published doubling time is the rate it has at that size,
  // and growth tails off only as it grows past it toward the site's ceiling
  refCells: number;
  // Brain lesions are only reached by CNS-penetrant drugs and shed little DNA
  cns: boolean;
  bornWeek: number;
  // Seen on a scan yet; a lesion below the detectable size has not been
  detected: boolean;
  // Cleared by local therapy: only ever true once a mass has shrunk below the detectable size
  ablated: boolean;
  // The week a course of radiotherapy was delivered here; a mass is not irradiated twice
  irradiatedWeek?: number;
}

export interface ScanRecord {
  week: number;
  sumDiameters: number;
  response: 'baseline' | 'partial response' | 'stable' | 'progression';
  newLesionIds: string[];
  perLesion: { id: string; label: string; diameter: number }[];
}

export interface WeekRecord {
  week: number;
  // Total cells per clone across the body
  cloneCells: Record<string, number>;
  // Plasma variant fraction per clone that has a marker
  ctdna: Record<string, number>;
  toxicity: number;
  treatment: string[];
  line: number;
  totalCells: number;
  // Every mass as it stood that week, so the ground-truth body view can be rewound. Whole-body clone
  // totals are not enough: the whole point of that view is which clone sits in which mass.
  lesions: LesionSnapshot[];
}

export interface LesionSnapshot {
  id: string;
  cells: Record<string, number>;
  detected: boolean;
  ablated: boolean;
}

function snapshotLesions(state: GameState): LesionSnapshot[] {
  return state.lesions
    .filter((lesion) => lesionCells(lesion) > 0)
    .map((lesion) => ({ id: lesion.id, cells: { ...lesion.cells }, detected: lesion.detected, ablated: lesion.ablated }));
}

export interface GameEvent {
  week: number;
  text: string;
  kind: 'info' | 'warning' | 'bad' | 'good';
}

export type Outcome = 'playing' | 'finished' | 'died';

export interface GameState {
  cancerType: CancerType;
  week: number;
  line: number;
  clones: Clone[];
  lesions: Lesion[];
  // Reversible toxicity and the part that does not recover
  toxicity: number;
  cumulativeToxicity: number;
  peakToxicity: number;
  // Set once toxicity passes the danger mark, to stop the clock and warn before the patient dies.
  // Cleared again when toxicity comes back down, so a second approach warns afresh.
  toxicityWarned: boolean;
  // Same idea for tumor burden: warn once, and again only after it has come back down
  burdenWarned: boolean;
  // Why the game ended, when it ended in death
  deathCause?: 'toxicity' | 'disease' | 'cns';
  treatment: string[];
  history: WeekRecord[];
  scans: ScanRecord[];
  events: GameEvent[];
  outcome: Outcome;
  // Sum of target-lesion diameters at week 0, and the lowest since
  baselineSum: number;
  nadirSum: number;
  // Total cells at week 0, the line the score is measured against
  baselineCells: number;
  // Weeks spent with less tumor than at week 0
  weeksOfControl: number;
  // Courses of radiotherapy delivered so far, capped at MAX_RADIATION_COURSES
  radiationCourses: number;
  // 1 for disease that was already metastatic; lower while it has never spread
  seedMultiplier: number;
  // Mechanisms whose marker has been seen in plasma, which unlocks the drug that covers them
  seenMechanisms: string[];
  // Mechanisms whose drug has been used at least once, so pre-existing resistance is already in place
  exposedMechanisms: string[];
  // Set when a scan calls progression and the player has not yet changed treatment
  awaitingDecision: boolean;
  seed: number;
}

// A seeded generator, so one patient plus one seed always gives the same game
function makeRandom(seed: number) {
  let value = seed % 2147483647;
  if (value <= 0) value += 2147483646;
  return () => {
    value = (value * 16807) % 2147483647;
    return (value - 1) / 2147483646;
  };
}

export function diameterCm(cells: number) {
  if (cells <= 0) return 0;
  const volume = cells / CELLS_PER_CM3;
  return 2 * Math.cbrt((3 * volume) / (4 * Math.PI));
}

export function cellsForDiameter(diameter: number) {
  const radius = diameter / 2;
  return ((4 / 3) * Math.PI * radius ** 3) * CELLS_PER_CM3;
}

export function lesionCells(lesion: Lesion) {
  return Object.values(lesion.cells).reduce((total, value) => total + value, 0);
}

export function lesionDiameter(lesion: Lesion) {
  return lesion.ablated ? 0 : diameterCm(lesionCells(lesion));
}

export function totalCells(state: GameState) {
  return state.lesions.reduce((total, lesion) => total + lesionCells(lesion), 0);
}

export function cloneTotals(state: GameState) {
  const totals: Record<string, number> = {};
  for (const lesion of state.lesions) {
    for (const [cloneId, cells] of Object.entries(lesion.cells)) {
      totals[cloneId] = (totals[cloneId] ?? 0) + cells;
    }
  }
  return totals;
}

/**
 * Target lesions under RECIST 1.1: the largest measurable lesions, at most two per organ and five in all.
 * Everything else is non-target, and only counts through the appearance of new lesions.
 */
export function targetLesions(lesions: Lesion[]) {
  const perOrgan: Record<string, number> = {};
  const chosen: Lesion[] = [];
  for (const lesion of [...lesions].sort((left, right) => lesionDiameter(right) - lesionDiameter(left))) {
    if (lesionDiameter(lesion) < RECIST.detectableCm) continue;
    if ((perOrgan[lesion.site] ?? 0) >= RECIST.maxTargetPerOrgan) continue;
    if (chosen.length >= RECIST.maxTargetLesions) break;
    perOrgan[lesion.site] = (perOrgan[lesion.site] ?? 0) + 1;
    chosen.push(lesion);
  }
  return chosen;
}

export function sumOfDiameters(lesions: Lesion[]) {
  return targetLesions(lesions).reduce((total, lesion) => total + lesionDiameter(lesion), 0);
}

/**
 * Plasma variant fraction per clone. Proportional to the clone's share of shedding cells, so it tracks
 * burden rather than being read off the truth: brain lesions shed little, and a clone with no marker
 * (the persisters) never appears.
 */
export function ctdnaLevels(state: GameState, random: () => number): Record<string, number> {
  const shedding: Record<string, number> = {};
  let sheddingTotal = 0;
  for (const lesion of state.lesions) {
    const weight = lesion.cns ? CNS_SHEDDING : 1;
    for (const [cloneId, cells] of Object.entries(lesion.cells)) {
      shedding[cloneId] = (shedding[cloneId] ?? 0) + cells * weight;
      sheddingTotal += cells * weight;
    }
  }
  const levels: Record<string, number> = {};
  if (sheddingTotal <= 0) return levels;
  // Total cell-free DNA scales with burden, so a shrinking tumor lowers every variant's fraction
  const burdenFactor = Math.min(1, sheddingTotal / 2e10);
  for (const clone of state.clones) {
    if (!clone.marker) continue;
    const share = (shedding[clone.id] ?? 0) / sheddingTotal;
    const noise = 0.85 + random() * 0.3;
    const value = share * burdenFactor * 12 * noise;
    levels[clone.id] = value < CTDNA_FLOOR ? 0 : Number(value.toFixed(3));
  }
  return levels;
}

function activeDrugs(state: GameState, catalog: Drug[]) {
  return state.treatment.map((id) => catalog.find((drug) => drug.id === id)).filter((drug): drug is Drug => Boolean(drug));
}

/**
 * Weekly kill fraction for one clone in one lesion.
 * A clone that defeats the drug is untouched; a targeted drug whose alteration the tumor does not carry
 * does nothing at all; a drug that cannot reach the CNS does nothing to a brain lesion; and persisters
 * survive everything partially rather than completely.
 */
function killFraction(drug: Drug, clone: Clone, lesion: Lesion, line: number, presentTargets: string[]) {
  if (drug.drugClass === 'holiday' || drug.drugClass === 'local') return 0;
  if (lesion.cns && !drug.cnsPenetrant) return 0;
  if (drug.requiresTarget && !presentTargets.includes(drug.requiresTarget)) return 0;
  if (drug.defeatedBy.some((family) => clone.resists.includes(family))) return 0;
  // The lab report predicts no benefit for this tumor, which is a statement about every cell in it, not
  // about one clone. Without this the badge on the tile was decorative and the drug worked anyway.
  if (drug.resistanceOnReport) return 0;

  const matchedTargeted = drug.drugClass === 'targeted' && Boolean(drug.requiresTarget);
  // A matched targeted drug works on its target whenever that target is there, whatever the line
  const multiplier = matchedTargeted ? 1 : lineMultiplier(line);
  let fraction = BASE_KILL[drug.drugClass] * multiplier;
  if (clone.kind === 'persister') fraction *= PERSISTER_KILL_FRACTION;
  return fraction;
}

// Two drugs together kill more than either alone, but less than the sum of both
function combinedKill(fractions: number[]) {
  const survival = fractions.reduce((product, fraction) => product * (1 - fraction), 1);
  const additive = 1 - survival;
  return fractions.length > 1 ? additive * 0.85 : additive;
}

/**
 * Growth slows as a mass gets large, which is what tumors actually do: outgrowing its blood supply,
 * a mass approaches a plateau rather than doubling forever. Gompertzian, scaled so that the published
 * doubling time is the one a 1 cm mass has, and the rate falls to zero at the site's ceiling.
 */
function crowding(lesion: Lesion) {
  const carrying = cellsForDiameter(MAX_DIAMETER_CM[lesion.site] ?? 12);
  const reference = Math.min(lesion.refCells, carrying * 0.5);
  const cells = Object.values(lesion.cells).reduce((total, value) => total + value, 0);
  if (cells <= 0 || cells <= reference) return 1;
  return Math.max(0, Math.log(carrying / cells) / Math.log(carrying / reference));
}

function weeklyGrowthFactor(doublingDays: number, fitnessCost: number, crowdingFactor = 1) {
  const rate = ((Math.LN2 * 7) / doublingDays) * crowdingFactor;
  return Math.exp(rate * (1 - fitnessCost));
}

function pickWeighted<T extends { weight: number }>(entries: T[], random: () => number) {
  const total = entries.reduce((sum, entry) => sum + entry.weight, 0);
  let roll = random() * total;
  for (const entry of entries) {
    roll -= entry.weight;
    if (roll <= 0) return entry;
  }
  return entries[entries.length - 1];
}

// Number of independent arrivals in one week, given an expected count
function poisson(expected: number, random: () => number) {
  if (expected <= 0) return 0;
  if (expected > 20) return Math.round(expected);
  const limit = Math.exp(-expected);
  let count = 0;
  let product = random();
  while (product > limit) {
    count += 1;
    product *= random();
  }
  return count;
}

/**
 * The resistant cells that were already there before the drug was given. Created the first time a drug
 * that this mechanism defeats is used, so the size of the head start is set once and then plays out.
 */
/**
 * Start a new resistant lineage in one mass.
 *
 * Resistance that arises twice arises twice differently: an independent origin is a different clone
 * with a different mutation, even when it defeats the same drug. Each gets the next mechanism on its
 * family's list, so plasma shows two distinct variants rather than one, and the body view draws them
 * as two colours. Only a lineage that pre-dates the disease spreading is shared between masses.
 */
function originateResistance(state: GameState, family: string, lesion: Lesion): Clone | null {
  if (!RESISTANCE_MECHANISMS[family]) return null;
  const variant = nextVariant(family, state.clones.filter((clone) => clone.resists.includes(family)).map((clone) => clone.marker));
  const clone: Clone = {
    id: `res-${family}-${lesion.id}-${state.week}`,
    label: `${variant}, arose in ${lesion.label}`,
    kind: 'genetic',
    resists: [family],
    marker: variant,
    fitnessCost: RESISTANCE_FITNESS_COST,
    bornWeek: state.week,
    originLesionId: lesion.id,
  };
  state.clones.push(clone);
  return clone;
}

function seedPreExistingResistance(state: GameState, family: string, random: () => number) {
  if (!RESISTANCE_MECHANISMS[family]) return;
  const [low, high] = PRE_EXISTING_RESISTANCE[family] ?? DEFAULT_PRE_EXISTING;
  for (const lesion of state.lesions) {
    if (lesion.ablated) continue;
    const total = lesionCells(lesion);
    if (total <= 0) continue;
    // Already carries a lineage that beats this drug, whether inherited from the seeding clone or
    // raised here; a mass that does not gets its own independent origin, with its own mutation
    if (state.clones.some((clone) => clone.resists.includes(family) && (lesion.cells[clone.id] ?? 0) > 0)) continue;
    const clone = originateResistance(state, family, lesion);
    if (!clone) continue;
    const fraction = 10 ** (low + random() * (high - low));
    const resistant = total * fraction;
    const founder = state.clones.find((entry) => entry.kind === 'founder');
    if (founder && (lesion.cells[founder.id] ?? 0) > resistant) {
      lesion.cells[founder.id] -= resistant;
    }
    lesion.cells[clone.id] = resistant;
  }
}

export interface StepOptions {
  catalog: Drug[];
  // The alterations the tumor carries, so a targeted drug only works where its target is present
  presentTargets: string[];
  // Lesion a local therapy is aimed at this week
  radiationTargetId?: string;
}

/**
 * Advance one week. Returns a new state; the one passed in is not changed.
 */
export function stepWeek(state: GameState, options: StepOptions): GameState {
  if (state.outcome !== 'playing') return state;

  const random = makeRandom(state.seed + state.week * 7919);
  const next: GameState = {
    ...state,
    week: state.week + 1,
    clones: [...state.clones],
    lesions: state.lesions.map((lesion) => ({ ...lesion, cells: { ...lesion.cells } })),
    history: [...state.history],
    scans: [...state.scans],
    events: [...state.events],
    seenMechanisms: [...state.seenMechanisms],
    exposedMechanisms: [...state.exposedMechanisms],
  };

  const drugs = activeDrugs(state, options.catalog);
  const onTreatment = drugs.some((drug) => drug.drugClass !== 'holiday');
  // The first week a mechanism's drug is used, put in the resistant cells that pre-date treatment
  for (const drug of drugs) {
    for (const family of drug.defeatedBy) {
      if (!next.exposedMechanisms.includes(family)) {
        next.exposedMechanisms.push(family);
        seedPreExistingResistance(next, family, random);
      }
    }
  }
  const cloneById = new Map(next.clones.map((clone) => [clone.id, clone]));

  // A course of radiotherapy: delivered once to one mass, then spent. Most of the mass dies, resistant
  // cells along with the rest, but not all of it, and the rest of the disease is untouched.
  if (options.radiationTargetId) {
    const target = next.lesions.find((lesion) => lesion.id === options.radiationTargetId);
    const live = target ? lesionCells(target) : 0;
    if (!target || live <= 0) {
      // nothing to aim at
    } else if (target.irradiatedWeek !== undefined) {
      next.events.push({ week: next.week, text: `${target.label} has already had radiotherapy; the same field is not treated twice`, kind: 'warning' });
    } else if (next.radiationCourses >= MAX_RADIATION_COURSES) {
      next.events.push({ week: next.week, text: `No further radiotherapy: ${MAX_RADIATION_COURSES} courses is the limit`, kind: 'warning' });
    } else {
      for (const cloneId of Object.keys(target.cells)) target.cells[cloneId] *= 1 - RADIATION_KILL;
      target.irradiatedWeek = next.week;
      next.radiationCourses += 1;
      next.toxicity = Math.min(100, next.toxicity + RADIATION_TOXICITY);
      next.cumulativeToxicity = Math.min(100, next.cumulativeToxicity + RADIATION_PERMANENT_TOXICITY);
      next.events.push({
        week: next.week,
        text: `Radiotherapy to ${target.label}: ${Math.round(RADIATION_KILL * 100)}% of it killed, resistant cells included. What survives will regrow.`,
        kind: 'good',
      });
    }
  }

  for (const lesion of next.lesions) {
    const crowdingFactor = crowding(lesion);
    if (lesion.ablated) continue;
    for (const [cloneId, cells] of Object.entries(lesion.cells)) {
      if (cells <= 0) continue;
      const clone = cloneById.get(cloneId);
      if (!clone) continue;

      // Kill, then grow what survives
      const fractions = drugs.map((drug) => killFraction(drug, clone, lesion, next.line, options.presentTargets));
      const killed = combinedKill(fractions.filter((value) => value > 0));
      let survivors = cells * (1 - killed);

      if (clone.kind === 'persister') {
        // Persisters are what a deep response leaves behind: they barely divide under treatment, and
        // drift back to ordinary drug-sensitive cells once it stops
        if (onTreatment) {
          survivors *= 1 + (weeklyGrowthFactor(lesion.doublingDays, clone.fitnessCost, crowdingFactor) - 1) * PERSISTER_GROWTH_FACTOR;
        } else {
          const reverting = survivors * (1 / PERSISTER_REVERSION_WEEKS);
          survivors -= reverting;
          const founder = next.clones.find((entry) => entry.kind === 'founder');
          if (founder) lesion.cells[founder.id] = (lesion.cells[founder.id] ?? 0) + reverting;
        }
      } else {
        // The cost of resistance is a competitive disadvantage in the ABSENCE of therapy: that is the
        // condition Parseghian measured it under, and how adaptive-therapy models define it. Under
        // drug the resistant clone's advantage is already modelled as surviving the kill, so charging
        // it growth on top would count the same thing twice and stall progression.
        survivors *= weeklyGrowthFactor(lesion.doublingDays, onTreatment ? 0 : clone.fitnessCost, crowdingFactor);
      }
      lesion.cells[cloneId] = survivors;
    }

    // Treatment pressure tops the persister pool back up, to its ceiling
    if (onTreatment) {
      const persister = next.clones.find((clone) => clone.kind === 'persister');
      const total = lesionCells(lesion);
      if (persister && total > 0) {
        const current = lesion.cells[persister.id] ?? 0;
        const ceiling = total * PERSISTER_CEILING;
        if (current < ceiling) {
          const entering = Math.min(ceiling - current, total * 0.01);
          const founder = next.clones.find((clone) => clone.kind === 'founder');
          if (founder && (lesion.cells[founder.id] ?? 0) > entering) {
            lesion.cells[founder.id] -= entering;
            lesion.cells[persister.id] = current + entering;
          }
        }
      }
    }

    // New genetic resistance. Mutation supply rises with cell number and division rate, and rises
    // sharply in persisters, which switch off mismatch repair under targeted therapy.
    for (const drug of drugs) {
      for (const family of drug.defeatedBy) {
        if (!RESISTANCE_MECHANISMS[family]) continue;
        // One resistant lineage per mass per family. Checking current cells alone is not enough: a
        // lineage beaten back to nothing would be re-founded every week, which produced 156 spurious
        // clones in a single five-year run. A second MASS still gets its own independent origin.
        const already = next.clones.some((clone) => clone.resists.includes(family)
          && (clone.originLesionId === lesion.id || (lesion.cells[clone.id] ?? 0) > 0));
        if (already) continue;

        const divisionsPerWeek = (Math.LN2 * 7) / lesion.doublingDays;
        let supply = 0;
        for (const [cloneId, cells] of Object.entries(lesion.cells)) {
          const clone = cloneById.get(cloneId);
          if (!clone || clone.resists.includes(family)) continue;
          const rate = MUTATION_RATE * (clone.kind === 'persister' ? PERSISTER_MUTABILITY : 1);
          supply += cells * divisionsPerWeek * rate;
        }
        if (supply <= 0) continue;
        // Poisson-ish: a small expected number of new resistant cells, taken as a chance of one arising
        const expected = supply;
        const arrivals = poisson(expected, random);
        if (arrivals > 0) {
          // An independent origin in this mass: its own lineage, its own mutation, its own colour
          const clone = originateResistance(next, family, lesion);
          if (clone) {
            cloneById.set(clone.id, clone);
            lesion.cells[clone.id] = arrivals;
          }
        }
      }
    }
  }

  // Seeding a new metastasis: more likely the larger and the faster-growing the disease
  const total = totalCells(next);
  const previousTotal = state.history.length ? state.history[state.history.length - 1].totalCells : total;
  const growing = total > previousTotal;
  const seedChance = SEED_RATE * next.seedMultiplier * Math.cbrt(total / 1e9) * (growing ? 1 : 0.25);
  if (total > 0 && random() < seedChance) {
    const source = next.lesions.filter((lesion) => !lesion.ablated && lesionCells(lesion) > 0);
    if (source.length) {
      const from = source[Math.floor(random() * source.length)];
      // The new lesion is founded by one clone from the seeding mass, so resistance travels with it
      const entries = Object.entries(from.cells).filter(([, cells]) => cells > 0);
      const fromTotal = entries.reduce((sum, [, cells]) => sum + cells, 0);
      let roll = random() * fromTotal;
      let founderClone = entries[0][0];
      for (const [cloneId, cells] of entries) {
        roll -= cells;
        if (roll <= 0) { founderClone = cloneId; break; }
      }
      const siteEntry = pickWeighted(METASTASIS_SITES[next.cancerType], random);
      const count = next.lesions.filter((lesion) => lesion.site === siteEntry.site).length + 1;
      next.lesions.push({
        id: `${siteEntry.site}-${next.week}`,
        site: siteEntry.site,
        label: `${siteEntry.label}${count > 1 ? ` lesion ${count}` : ''}`,
        cells: { [founderClone]: cellsForDiameter(0.2) },
        doublingDays: DOUBLING_DAYS[next.cancerType][siteEntry.site] ?? 90,
        refCells: cellsForDiameter(RECIST.detectableCm),
        cns: siteEntry.site === 'brain',
        bornWeek: next.week,
        detected: false,
        ablated: false,
      });
      // Once it has spread once, it is metastatic disease and seeds at the metastatic rate
      next.seedMultiplier = 1;
    }
  }

  // Toxicity: the reversible part moves with treatment, the cumulative part only ever rises.
  // Built on next, not state: a course of radiotherapy has already charged its own toxicity above,
  // and reading from state here would silently throw that away.
  const weeklyTox = drugs.reduce((sum, drug) => sum + drug.toxPerWeek, 0);
  const weeklyCumulative = drugs.reduce((sum, drug) => sum + (drug.cumulativeToxPerWeek ?? 0), 0);
  next.cumulativeToxicity = Math.min(60, next.cumulativeToxicity + weeklyCumulative);
  next.toxicity = Math.max(next.cumulativeToxicity, Math.min(100, next.toxicity + weeklyTox));
  next.peakToxicity = Math.max(state.peakToxicity, next.toxicity);
  // Toxicity kills. Treatment-related death ends the game where progression does not: progression is a
  // decision an MTB gets to make, and this is the one it does not.
  if (next.toxicity >= 100) {
    next.outcome = 'died';
    next.deathCause = 'toxicity';
    next.treatment = [];
    next.events.push({
      week: next.week,
      text: 'The patient died of treatment toxicity. Holidays let toxicity fall; continuous treatment does not.',
      kind: 'bad',
    });
  } else if (next.toxicity >= TOXICITY_WARNING && !next.toxicityWarned) {
    next.toxicityWarned = true;
    next.events.push({
      week: next.week,
      text: `Toxicity has reached ${Math.round(next.toxicity)}%. At 100% the patient dies: take a treatment holiday.`,
      kind: 'warning',
    });
  } else if (next.toxicity < TOXICITY_WARNING - 15) {
    next.toxicityWarned = false;
  }

  // ctDNA, and the molecular progression call that comes before the scan
  const ctdna = ctdnaLevels(next, random);
  for (const clone of next.clones) {
    if (!clone.marker || !ctdna[clone.id]) continue;
    const family = clone.resists[0];
    if (family && !next.seenMechanisms.includes(family) && clone.kind === 'genetic') {
      next.seenMechanisms.push(family);
      next.events.push({ week: next.week, text: `${clone.marker} first detected in ctDNA at ${ctdna[clone.id].toFixed(2)}%`, kind: 'warning' });
    }
  }
  const rising = (cloneId: string) => {
    const recent = [...next.history.slice(-CTDNA_RISES_FOR_MOLECULAR_PD), { ctdna } as WeekRecord];
    if (recent.length <= CTDNA_RISES_FOR_MOLECULAR_PD) return false;
    return recent.every((record, index) => index === 0 || (record.ctdna[cloneId] ?? 0) > (recent[index - 1].ctdna[cloneId] ?? 0));
  };
  for (const clone of next.clones) {
    if (clone.kind !== 'genetic' || !ctdna[clone.id]) continue;
    if (rising(clone.id) && !next.events.some((event) => event.text.startsWith(`Molecular progression (${clone.marker}`))) {
      next.events.push({ week: next.week, text: `Molecular progression (${clone.marker} rising ${CTDNA_RISES_FOR_MOLECULAR_PD} weeks running)`, kind: 'bad' });
    }
  }

  next.history.push({
    week: next.week,
    cloneCells: cloneTotals(next),
    ctdna,
    toxicity: next.toxicity,
    treatment: [...next.treatment],
    line: next.line,
    totalCells: totalCells(next),
    lesions: snapshotLesions(next),
  });

  // Weeks of control: the score. Any week with less tumor than there was at week 0 counts.
  if (totalCells(next) < state.baselineCells) next.weeksOfControl = state.weeksOfControl + 1;

  // A scan every 8 weeks
  if (next.week % SCAN_INTERVAL_WEEKS === 0) {
    applyScan(next);
  }

  // Death from the cancer. Checked after the week's growth and only while the patient is still alive,
  // so a run cannot be recorded as two deaths at once.
  if (next.outcome === 'playing') {
    const burden = totalCells(next);
    const worstCns = Math.max(0, ...next.lesions.filter((lesion) => lesion.cns).map((lesion) => diameterCm(lesionCells(lesion))));
    if (worstCns >= CNS_LETHAL_DIAMETER_CM) {
      next.outcome = 'died';
      next.deathCause = 'cns';
      next.treatment = [];
      next.events.push({ week: next.week, text: `The patient died of progressive brain metastasis (${worstCns.toFixed(1)} cm).`, kind: 'bad' });
    } else if (burden >= LETHAL_BURDEN_CELLS) {
      next.outcome = 'died';
      next.deathCause = 'disease';
      next.treatment = [];
      next.events.push({
        week: next.week,
        text: `The patient died of progressive disease: about ${(burden / 1e12).toFixed(1)} kg of tumor.`,
        kind: 'bad',
      });
    } else if (burden >= BURDEN_WARNING_CELLS && !next.burdenWarned) {
      next.burdenWarned = true;
      next.events.push({
        week: next.week,
        text: `Tumor burden is about ${Math.round(burden / 1e9)} cm³. Past roughly 1 kg the disease itself is fatal.`,
        kind: 'warning',
      });
    } else if (burden < BURDEN_WARNING_CELLS * 0.7) {
      next.burdenWarned = false;
    }
  }

  if (next.week >= TOTAL_WEEKS && next.outcome === 'playing') {
    next.outcome = 'finished';
    next.events.push({ week: next.week, text: 'Five years reached', kind: 'good' });
  }
  return next;
}

/**
 * A scan: lesions above the detectable size become visible, the sum of target diameters is measured, and
 * RECIST is applied. Progression pauses the game for a decision; it is not a loss.
 */
function applyScan(state: GameState) {
  const newlySeen: string[] = [];
  for (const lesion of state.lesions) {
    if (lesion.detected && !lesion.ablated && lesionCells(lesion) > 0 && diameterCm(lesionCells(lesion)) < RECIST.detectableCm) {
      // Below the size a scan resolves: reported as cleared, though cells remain and can regrow
      lesion.ablated = true;
      state.events.push({ week: state.week, text: `${lesion.label} is no longer measurable`, kind: 'good' });
    }
    if (lesion.ablated && lesionCells(lesion) > 0 && diameterCm(lesionCells(lesion)) >= RECIST.detectableCm) {
      lesion.ablated = false;
      state.events.push({ week: state.week, text: `${lesion.label} is measurable again`, kind: 'bad' });
    }
    if (!lesion.detected && !lesion.ablated && lesionDiameter(lesion) >= RECIST.detectableCm) {
      lesion.detected = true;
      newlySeen.push(lesion.id);
    }
  }
  const sum = sumOfDiameters(state.lesions.filter((lesion) => lesion.detected));
  const grewFromNadir = sum >= state.nadirSum * (1 + RECIST.progressionFraction) && sum - state.nadirSum >= RECIST.progressionAbsoluteCm;
  const isProgression = (grewFromNadir || newlySeen.length > 0) && state.week > 0;
  const isResponse = sum <= state.baselineSum * (1 - RECIST.responseFraction);

  const response: ScanRecord['response'] = state.week === 0 ? 'baseline' : isProgression ? 'progression' : isResponse ? 'partial response' : 'stable';
  state.scans.push({
    week: state.week,
    sumDiameters: Number(sum.toFixed(2)),
    response,
    newLesionIds: newlySeen,
    perLesion: state.lesions
      .filter((lesion) => lesion.detected && !lesion.ablated)
      .map((lesion) => ({ id: lesion.id, label: lesion.label, diameter: Number(lesionDiameter(lesion).toFixed(2)) })),
  });
  if (sum > 0 && sum < state.nadirSum) state.nadirSum = sum;

  if (response === 'progression') {
    state.awaitingDecision = true;
    const reason = newlySeen.length ? `new lesion (${newlySeen.length})` : `+${Math.round(((sum - state.nadirSum) / state.nadirSum) * 100)}% over the nadir`;
    state.events.push({ week: state.week, text: `Scan: progressive disease — ${reason}. Choose the next line.`, kind: 'bad' });
  } else if (response === 'partial response') {
    state.events.push({ week: state.week, text: `Scan: partial response, ${Math.round(((state.baselineSum - sum) / state.baselineSum) * 100)}% below baseline`, kind: 'good' });
  } else if (response === 'stable') {
    state.events.push({ week: state.week, text: 'Scan: stable disease', kind: 'info' });
  }
}

/** Start a new line of treatment. Progression is a decision point, so this clears the pause. */
export function setTreatment(state: GameState, treatment: string[], newLine: boolean): GameState {
  const line = newLine ? state.line + 1 : state.line;
  // Each line is judged against the disease as it stands when that line starts, which is what an
  // oncologist does. Without this, one progression makes every later scan re-declare the same one.
  const sum = sumOfDiameters(state.lesions.filter((lesion) => lesion.detected));
  return {
    ...state,
    treatment,
    line,
    nadirSum: newLine && sum > 0 ? sum : state.nadirSum,
    baselineSum: newLine && sum > 0 ? sum : state.baselineSum,
    awaitingDecision: false,
    events: newLine ? [...state.events, { week: state.week, text: `Line ${line} started`, kind: 'info' as const }] : state.events,
  };
}

export interface ScenarioInput {
  cancerType: CancerType;
  seed: number;
  // One entry per mass the record names
  lesions: { site: string; label: string; diameterCm: number }[];
  // Mechanism families already established, because the record shows the patient progressed on them
  establishedResistance: string[];
  // Mechanisms the tumor could acquire, given the drugs available
  founderLabel: string;
  founderMarker?: string;
}

/** Build the week 0 state from what the record says, plus generated sizes and clone mix. */
export function createGame(input: ScenarioInput): GameState {
  const random = makeRandom(input.seed);
  const clones: Clone[] = [
    { id: 'founder', label: input.founderLabel, kind: 'founder', resists: [], marker: input.founderMarker, fitnessCost: 0, bornWeek: 0 },
    { id: 'persister', label: 'Drug-tolerant persisters', kind: 'persister', resists: [], fitnessCost: 0, bornWeek: 0 },
  ];
  // The patient progressed on these before the disease was sampled, so this lineage pre-dates the
  // spread and is genuinely the same clone wherever it travelled. Resistance that arises later does
  // not work like this: see originateResistance.
  for (const family of input.establishedResistance) {
    const mechanism = RESISTANCE_MECHANISMS[family];
    if (!mechanism) continue;
    clones.push({
      id: `res-${family}`,
      label: `${mechanism.variants[0]}, present before the disease spread`,
      kind: 'genetic',
      resists: [family],
      marker: mechanism.variants[0],
      fitnessCost: RESISTANCE_FITNESS_COST,
      bornWeek: 0,
    });
  }

  const lesions: Lesion[] = input.lesions.map((entry, index) => {
    const cells = cellsForDiameter(entry.diameterCm);
    const persisterShare = 0.02 + random() * 0.02;
    const tumorShare = 1 - persisterShare;
    const mix: Record<string, number> = { persister: cells * persisterShare };
    const families = input.establishedResistance.filter((family) => RESISTANCE_MECHANISMS[family]);

    if (!families.length) {
      mix.founder = cells * tumorShare;
    } else if (random() < (POLYCLONAL_SEEDING[entry.site] ?? 0.24)) {
      // Several clones travelled together, so this mass looks much like the disease it came from
      const established = 0.25 + random() * 0.2;
      mix.founder = cells * tumorShare * (1 - established);
      for (const family of families) mix[`res-${family}`] = (cells * tumorShare * established) / families.length;
    } else {
      // One clone founded this mass. Whatever it was is nearly all of it, and the rest is only what has
      // arisen here since, so one metastasis can be resistant while its neighbour is not.
      const candidates = [
        { id: 'founder', weight: FOUNDING_WEIGHT.founder },
        ...families.map((family) => ({ id: `res-${family}`, weight: FOUNDING_WEIGHT.resistant })),
      ];
      const founding = pickWeighted(candidates, random) ?? candidates[0];
      const share = FOUNDING_CLONE_SHARE[0] + random() * (FOUNDING_CLONE_SHARE[1] - FOUNDING_CLONE_SHARE[0]);
      const minority = (1 - share) / (candidates.length - 1);
      mix[founding.id] = cells * tumorShare * share;
      for (const family of families) {
        if (founding.id === `res-${family}`) continue;
        // The resistant cells here did not travel with the founder: they arose in this mass, so they
        // are a different lineage carrying a different mutation from the one in the next mass along
        const variant = nextVariant(family, clones.filter((clone) => clone.resists.includes(family)).map((clone) => clone.marker));
        const localId = `res-${family}-${entry.site}-${index}`;
        clones.push({
          id: localId,
          label: `${variant}, arose in ${entry.label}`,
          kind: 'genetic',
          resists: [family],
          marker: variant,
          fitnessCost: RESISTANCE_FITNESS_COST,
          bornWeek: 0,
          originLesionId: `${entry.site}-${index}`,
        });
        mix[localId] = cells * tumorShare * minority;
      }
      if (founding.id !== 'founder') mix.founder = cells * tumorShare * minority;
    }
    return {
      id: `${entry.site}-${index}`,
      site: entry.site,
      label: entry.label,
      cells: mix,
      doublingDays: DOUBLING_DAYS[input.cancerType][entry.site] ?? 90,
      refCells: cells,
      cns: entry.site === 'brain',
      bornWeek: 0,
      detected: entry.diameterCm >= RECIST.detectableCm,
      ablated: false,
    };
  });

  const baselineSum = sumOfDiameters(lesions);
  const state: GameState = {
    cancerType: input.cancerType,
    week: 0,
    line: 1,
    clones,
    lesions,
    toxicity: 0,
    cumulativeToxicity: 0,
    peakToxicity: 0,
    toxicityWarned: false,
    burdenWarned: false,
    treatment: ['holiday'],
    history: [],
    scans: [],
    events: [],
    outcome: 'playing',
    baselineSum,
    nadirSum: baselineSum,
    baselineCells: lesions.reduce((total, lesion) => total + lesionCells(lesion), 0),
    weeksOfControl: 0,
    radiationCourses: 0,
    seedMultiplier: input.lesions.every((entry) => entry.site === 'primary') ? LOCALIZED_SEED_MULTIPLIER : 1,
    seenMechanisms: [],
    exposedMechanisms: [...input.establishedResistance],
    awaitingDecision: false,
    seed: input.seed,
  };
  state.history.push({
    week: 0,
    cloneCells: cloneTotals(state),
    ctdna: ctdnaLevels(state, random),
    toxicity: 0,
    treatment: ['holiday'],
    line: 1,
    totalCells: totalCells(state),
    lesions: snapshotLesions(state),
  });
  applyScan(state);
  return state;
}

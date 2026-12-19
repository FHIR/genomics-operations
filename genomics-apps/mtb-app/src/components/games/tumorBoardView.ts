/**
 * Drawing helpers for Tumor Board Challenge: where each mass sits on the body, how a lens full of
 * cells is coloured, and the shapes behind the ctDNA chart and the Muller plot.
 *
 * The cell pictures are schematic, not histology. One rule matters and is enforced here: a genetic
 * subclone descends from a single cell, so it is drawn as an angular sector - a patch. Drug-tolerant
 * persisters are a reversible state any cell can enter, so they are scattered single cells.
 */
import type { Clone, GameState, Lesion, ScanRecord, WeekRecord } from './tumorBoardEngine';
import type { CancerType } from './tumorBoardData';
import { diameterCm } from './tumorBoardEngine';
import { SCAN_INTERVAL_WEEKS } from './tumorBoardData';

export const FOUNDER_COLOR = '#38bdf8';
export const PERSISTER_COLOR = '#a855f7';
/**
 * Resistant lineages. Blue is the founder's and purple is the persisters', so neither appears here:
 * the first palette had a violet next to the persister purple and a sky next to the founder blue,
 * which made two clones in one mass impossible to tell apart. These six are also kept apart from each
 * other in lightness as well as hue, so they still separate in greyscale or with colour blindness.
 */
const RESISTANT_COLORS = ['#f59e0b', '#dc2626', '#15803d', '#0d9488', '#a16207', '#ec4899'];

/** A stable colour per clone, so a clone keeps its colour as the game runs. */
export function cloneColors(clones: Clone[]): Record<string, string> {
  const colors: Record<string, string> = {};
  let next = 0;
  for (const clone of clones) {
    if (clone.kind === 'founder') colors[clone.id] = FOUNDER_COLOR;
    else if (clone.kind === 'persister') colors[clone.id] = PERSISTER_COLOR;
    else {
      colors[clone.id] = RESISTANT_COLORS[next % RESISTANT_COLORS.length];
      next += 1;
    }
  }
  return colors;
}

/**
 * One name per clone, used by every key on the page.
 *
 * The body view used the clone's label and the ctDNA chart used its plasma marker, so the founder read
 * as "lung adenocarcinoma founder clone" in one and "BRAF" in the other: the same blue in both, named
 * two different ways. A resistant lineage's label already opens with its marker, so it is left alone.
 */
export function cloneDisplayName(clone: Clone) {
  if (!clone.marker) return clone.label;
  return clone.label.includes(clone.marker) ? clone.label : `${clone.label} · ${clone.marker}`;
}

/** Where each anatomic site sits on the 400 x 330 body drawing. */
const SITE_ANCHOR: Record<string, { x: number; y: number }> = {
  brain: { x: 200, y: 32 },
  lung: { x: 180, y: 128 },
  node: { x: 216, y: 168 },
  liver: { x: 176, y: 196 },
  adrenal: { x: 222, y: 186 },
  peritoneum: { x: 206, y: 248 },
  bone: { x: 200, y: 232 },
  primary: { x: 196, y: 262 },
};

/**
 * The primary sits where that cancer starts, which is not one place. A single 'primary' anchor put a
 * lung adenocarcinoma in the pelvis.
 */
const PRIMARY_ANCHOR: Record<CancerType, { x: number; y: number }> = {
  lung: { x: 177, y: 150 },
  breast: { x: 168, y: 124 },
  colorectal: { x: 196, y: 262 },
  hcc: { x: 176, y: 196 },
};

/** Two masses in the same organ must not sit on the same dot, so each extra one steps around it. */
const SITE_OFFSETS = [
  { x: 0, y: 0 }, { x: 11, y: 9 }, { x: -10, y: 10 }, { x: 9, y: -10 }, { x: -11, y: -8 },
];

/** Lens slots down the left and right margins, filled outside-in as masses appear. */
const LENS_SLOTS = [
  { x: 54, y: 72 }, { x: 346, y: 72 },
  { x: 54, y: 156 }, { x: 346, y: 156 },
  { x: 54, y: 240 }, { x: 346, y: 240 },
  { x: 130, y: 306 }, { x: 270, y: 306 },
];

export interface LensDot { x: number; y: number; fill: string; square: boolean }

export interface LensView {
  id: string;
  label: string;
  subtitle: string;
  // Where the mass sits in the body
  x: number;
  y: number;
  r: number;
  // Where its magnified lens sits
  cx: number;
  cy: number;
  lensR: number;
  labelY: number;
  subtitleY: number;
  dots: LensDot[];
  mix: { id: string; label: string; fraction: number; color: string }[];
}

function hashSeed(text: string) {
  let hash = 97;
  for (let i = 0; i < text.length; i += 1) hash = (hash * 31 + text.charCodeAt(i)) % 2147483647;
  return hash || 7;
}

/**
 * Fill a lens with cells. Genetic clones take angular sectors, because a clone is one cell's progeny;
 * persisters are scattered singles at their fraction, because they are a state rather than a lineage.
 */
export function lensDots(
  cx: number,
  cy: number,
  radius: number,
  spacing: number,
  mix: { id: string; fraction: number; color: string; persister: boolean }[],
  seedText: string,
  hidden: string | null,
): LensDot[] {
  let seed = hashSeed(seedText);
  const random = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647; };
  const persisterFraction = mix.filter((entry) => entry.persister).reduce((total, entry) => total + entry.fraction, 0);
  const persisterColor = mix.find((entry) => entry.persister)?.color ?? PERSISTER_COLOR;
  const genetic = mix.filter((entry) => !entry.persister && entry.fraction > 0);
  const geneticTotal = genetic.reduce((total, entry) => total + entry.fraction, 0) || 1;
  const dots: LensDot[] = [];
  for (let y = cy - radius; y <= cy + radius; y += spacing) {
    for (let x = cx - radius; x <= cx + radius; x += spacing) {
      if (Math.hypot(x - cx, y - cy) > radius - spacing * 0.6) continue;
      let angle = (Math.atan2(x - cx, cy - y) / (2 * Math.PI) + 1) % 1;
      // A little noise so the sector edges are ragged rather than drawn with a ruler
      angle = Math.min(0.999, Math.max(0, angle + (random() - 0.5) * 0.05));
      let accumulated = 0;
      let color = genetic[0]?.color ?? FOUNDER_COLOR;
      for (const entry of genetic) {
        accumulated += entry.fraction / geneticTotal;
        if (angle < accumulated) { color = entry.color; break; }
      }
      // Persisters are drawn as squares as well as in their own colour, so they are still obvious
      // when hue is hard to judge
      let square = false;
      if (random() < persisterFraction) { color = persisterColor; square = true; }
      dots.push({ x: Math.round(x * 10) / 10, y: Math.round(y * 10) / 10, fill: hidden ?? color, square });
    }
  }
  return dots;
}

/**
 * What the last scan measured: mass id to diameter in cm. This is what the clinician actually knows
 * between scans, so the body view reports it rather than the simulation's current truth. Null before
 * the baseline scan has been read.
 */
export function lastScanSizes(state: GameState): Map<string, number> | null {
  const scan = state.scans[state.scans.length - 1];
  if (!scan) return null;
  return new Map(scan.perLesion.map((entry) => [entry.id, entry.diameter]));
}

/** Size to report for one mass: the live truth with ground truth on, the last scan otherwise. */
export function reportedDiameter(lesion: Lesion, scanSizes: Map<string, number> | null, groundTruth: boolean) {
  if (groundTruth || !scanSizes) return diameterCm(totalCells(lesion));
  return scanSizes.get(lesion.id) ?? diameterCm(totalCells(lesion));
}

/**
 * One lens per mass the clinician can see. With showClones off this is the last scan's picture: a mass
 * that has appeared or regrown since then is not drawn, and sizes are the measured ones, so the player
 * cannot monitor between scans by watching the body.
 */
export function lensViews(state: GameState, colors: Record<string, string>, showClones: boolean): LensView[] {
  const scanSizes = showClones ? null : lastScanSizes(state);
  const visible = state.lesions.filter((lesion) => {
    if (scanSizes) return scanSizes.has(lesion.id);
    return lesion.detected && !lesion.ablated && totalCells(lesion) > 0;
  });
  const sizeOf = (lesion: Lesion) => (scanSizes ? scanSizes.get(lesion.id) ?? 0 : diameterCm(totalCells(lesion)));
  const largest = Math.max(...visible.map(sizeOf), 1);

  // Where each mass sits, with masses in the same organ stepped apart so they are not one dot
  const seenAtSite: Record<string, number> = {};
  const placed = visible.slice(0, LENS_SLOTS.length).map((lesion) => {
    const base = lesion.site === 'primary'
      ? PRIMARY_ANCHOR[state.cancerType]
      : SITE_ANCHOR[lesion.site] ?? PRIMARY_ANCHOR[state.cancerType];
    const nth = seenAtSite[lesion.site] ?? 0;
    seenAtSite[lesion.site] = nth + 1;
    const offset = SITE_OFFSETS[nth % SITE_OFFSETS.length];
    return { lesion, x: base.x + offset.x, y: base.y + offset.y };
  });

  // Hand out lens slots top to bottom in the same order the masses run down the body, so the leader
  // lines stay roughly parallel instead of crossing the whole figure
  const byHeight = [...placed].sort((left, right) => left.y - right.y);
  const slotFor = new Map(byHeight.map((entry, index) => [entry.lesion.id, LENS_SLOTS[index]]));

  return placed.map((entry) => {
    const { lesion } = entry;
    const slot = slotFor.get(lesion.id) ?? LENS_SLOTS[0];
    const diameter = sizeOf(lesion);
    const lensR = 20 + 10 * Math.min(1, diameter / largest);
    const mix = lesionMix(lesion, state.clones, colors);
    return {
      id: lesion.id,
      label: lesion.label,
      subtitle: `${diameter.toFixed(1)} cm`,
      x: entry.x,
      y: entry.y,
      r: Math.max(3, Math.min(9, 2 + diameter)),
      cx: slot.x,
      cy: slot.y,
      lensR,
      labelY: slot.y + lensR + 13,
      subtitleY: slot.y + lensR + 24,
      dots: lensDots(slot.x, slot.y, lensR, 5, mix.map((item) => ({ ...item, persister: item.id === 'persister' })), lesion.id, showClones ? null : '#64748b'),
      mix,
    };
  });
}

export function totalCells(lesion: Lesion) {
  return Object.values(lesion.cells).reduce((total, value) => total + value, 0);
}

/** Each clone's share of one mass, largest first, with the clones that are gone left out. */
export function lesionMix(lesion: Lesion, clones: Clone[], colors: Record<string, string>) {
  const total = totalCells(lesion) || 1;
  return clones
    .map((clone) => ({ id: clone.id, label: cloneDisplayName(clone), fraction: (lesion.cells[clone.id] ?? 0) / total, color: colors[clone.id] }))
    .filter((entry) => entry.fraction > 0.0005)
    .sort((left, right) => right.fraction - left.fraction);
}

/** A share that rounds to zero is still a colour on the picture, so it must not read as absent. */
export function formatShare(fraction: number) {
  if (fraction <= 0) return '0%';
  if (fraction < 0.005) return '<1%';
  return `${Math.round(fraction * 100)}%`;
}

/** Each clone's share of all the tumor there is, for the bar across the top of the body panel. */
export function wholeBodyMix(state: GameState, colors: Record<string, string>, minFraction = 0.0005) {
  const totals: Record<string, number> = {};
  let all = 0;
  for (const lesion of state.lesions) {
    for (const [cloneId, cells] of Object.entries(lesion.cells)) {
      totals[cloneId] = (totals[cloneId] ?? 0) + cells;
      all += cells;
    }
  }
  if (!all) return [];
  return state.clones
    .map((clone) => ({ id: clone.id, label: cloneDisplayName(clone), fraction: (totals[clone.id] ?? 0) / all, color: colors[clone.id] }))
    .filter((entry) => entry.fraction > minFraction)
    .sort((left, right) => right.fraction - left.fraction);
}

export interface ChartBox { width: number; height: number; left: number; right: number; top: number; bottom: number }

export const CTDNA_BOX: ChartBox = { width: 440, height: 180, left: 40, right: 420, top: 24, bottom: 150 };

/** One polyline per clone that has ever been seen in plasma, on a log-friendly linear axis. */
export function ctdnaSeries(history: WeekRecord[], clones: Clone[], colors: Record<string, string>) {
  if (!history.length) return { lines: [], max: 1, ticks: [] as { y: number; label: string }[] };
  const ids = clones.filter((clone) => clone.kind !== 'persister').map((clone) => clone.id);
  let max = 0;
  for (const record of history) for (const id of ids) max = Math.max(max, record.ctdna[id] ?? 0);
  // Round the axis up to something readable, never below the 0.1% detection floor
  const axis = Math.max(0.5, Math.ceil(max * 1.2 * 2) / 2);
  const span = Math.max(1, history.length - 1);
  const xFor = (index: number) => CTDNA_BOX.left + (index / span) * (CTDNA_BOX.right - CTDNA_BOX.left);
  const yFor = (value: number) => CTDNA_BOX.bottom - (Math.min(value, axis) / axis) * (CTDNA_BOX.bottom - CTDNA_BOX.top);
  const lines = ids
    .map((id) => {
      const clone = clones.find((entry) => entry.id === id);
      const points = history
        .map((record, index) => ({ index, value: record.ctdna[id] ?? 0 }))
        .filter((point) => point.value > 0);
      if (!points.length) return null;
      const placed = points.map((point) => ({ x: xFor(point.index), y: yFor(point.value) }));
      // Markers as well as a line, so the week 0 reading is visible before there is any line to draw.
      // Past a year of weekly points they would be a smear, so only the ends are kept.
      const dots = placed.length <= 52 ? placed : [placed[0], placed[placed.length - 1]];
      return {
        id,
        label: clone ? cloneDisplayName(clone) : id,
        color: colors[id],
        latest: points[points.length - 1].value,
        points: placed.map((point) => `${point.x.toFixed(1)},${point.y.toFixed(1)}`).join(' '),
        dots,
      };
    })
    .filter((line): line is NonNullable<typeof line> => line !== null);
  const ticks = [0, 0.5, 1].map((fraction) => ({
    y: CTDNA_BOX.bottom - fraction * (CTDNA_BOX.bottom - CTDNA_BOX.top),
    label: fraction === 0 ? '0' : `${(axis * fraction).toFixed(1)}%`,
  }));
  return { lines, max: axis, ticks, floorY: yFor(0.1) };
}

export const MULLER_BOX: ChartBox = { width: 640, height: 250, left: 58, right: 628, top: 16, bottom: 206 };

export type MullerMode = 'burden' | 'share';

/** Volumes run from a fraction of a cm³ to hundreds, so the number of decimals has to follow. */
export function formatVolume(value: number) {
  if (value >= 100) return String(Math.round(value));
  if (value >= 10) return value.toFixed(0);
  if (value >= 1) return value.toFixed(1);
  return value.toPrecision(2);
}

function niceStep(span: number) {
  const raw = span / 3;
  const magnitude = 10 ** Math.floor(Math.log10(raw || 1));
  const candidates = [1, 2, 2.5, 5, 10].map((step) => step * magnitude);
  return candidates.find((step) => step >= raw) ?? magnitude * 10;
}

/**
 * A Muller plot of every clone over the weeks played.
 *
 * In 'burden' mode the shape's height is how much tumor there is and each band's thickness is that
 * clone's share of it, so "smaller but worse" reads as a narrowing shape one band takes over. Burden
 * hides a slow sweep while the tumor is small, so 'share' mode stacks the same bands to a full 100%
 * and shows only the composition.
 */
export function mullerPlot(
  history: WeekRecord[],
  clones: Clone[],
  colors: Record<string, string>,
  mode: MullerMode,
) {
  const empty = { bands: [] as { id: string; label: string; color: string; share: number; path: string; dots: { x: number; y: number }[] }[], yTicks: [] as { y: number; mirrorY?: number; label: string }[], xTicks: [] as { x: number; label: string }[], markers: [] as { x: number; label: string }[], peakVolume: 0 };
  if (history.length < 2) return empty;

  const peakCells = Math.max(...history.map((record) => record.totalCells), 1);
  const peakVolume = peakCells / 1e9;
  const span = Math.max(1, history.length - 1);
  const xFor = (index: number) => MULLER_BOX.left + (index / span) * (MULLER_BOX.right - MULLER_BOX.left);
  const height = MULLER_BOX.bottom - MULLER_BOX.top;
  const order = clones.map((clone) => clone.id);

  // Burden is drawn symmetrically about the mid-line, the shape a Muller plot is known by; share fills
  // the frame from the bottom, which is what makes an axis in per cent readable.
  const edges: number[][] = history.map((record) => {
    const total = record.totalCells || 1;
    const scale = mode === 'share' ? height : (record.totalCells / peakCells) * height;
    let offset = mode === 'share' ? MULLER_BOX.top : MULLER_BOX.top + (height - scale) / 2;
    const stops = [offset];
    for (const id of order) {
      offset += ((record.cloneCells[id] ?? 0) / total) * scale;
      stops.push(offset);
    }
    return stops;
  });

  const bands = order
    .map((id, bandIndex) => {
      if (!history.some((record) => (record.cloneCells[id] ?? 0) > 0)) return null;
      const clone = clones.find((entry) => entry.id === id);
      const upper = history.map((_, index) => `${xFor(index).toFixed(1)},${edges[index][bandIndex].toFixed(1)}`);
      const lower = history.map((_, index) => `${xFor(index).toFixed(1)},${edges[index][bandIndex + 1].toFixed(1)}`).reverse();
      const last = history[history.length - 1];
      // The sampled weeks themselves, on this band's upper edge. Weekly data over five years is far too
      // dense to dot every point, so they are thinned to about two dozen, the last week always included.
      const stride = Math.max(1, Math.ceil(history.length / 24));
      const dots: { x: number; y: number }[] = [];
      for (let index = 0; index < history.length; index += stride) {
        if ((history[index].cloneCells[id] ?? 0) > 0) dots.push({ x: xFor(index), y: edges[index][bandIndex] });
      }
      const lastIndex = history.length - 1;
      if ((last.cloneCells[id] ?? 0) > 0 && (lastIndex % stride !== 0)) {
        dots.push({ x: xFor(lastIndex), y: edges[lastIndex][bandIndex] });
      }
      return {
        id,
        label: clone ? cloneDisplayName(clone) : id,
        color: colors[id],
        share: (last.cloneCells[id] ?? 0) / (last.totalCells || 1),
        path: `M${upper.join(' L')} L${lower.join(' L')} Z`,
        dots,
      };
    })
    .filter((band): band is NonNullable<typeof band> => band !== null);

  const yTicks: { y: number; mirrorY?: number; label: string }[] = mode === 'share'
    ? [0, 0.25, 0.5, 0.75, 1].map((fraction) => ({ y: MULLER_BOX.bottom - fraction * height, label: `${Math.round(fraction * 100)}%` }))
    : (() => {
      // The shape is centred on the mid-line, so a burden reads as the gap between a PAIR of rules
      // equally above and below it. One rule above the centre would mean nothing on its own.
      const centre = MULLER_BOX.top + height / 2;
      const step = niceStep(peakVolume);
      const ticks: { y: number; mirrorY?: number; label: string }[] = [];
      for (let value = step; value <= peakVolume * 1.001; value += step) {
        const halfSpan = (value / peakVolume) * (height / 2);
        ticks.push({ y: centre - halfSpan, mirrorY: centre + halfSpan, label: `${formatVolume(value)} cm³` });
      }
      return ticks;
    })();

  const weekStep = niceStep(span) || 1;
  const xTicks: { x: number; label: string }[] = [];
  for (let week = 0; week <= span; week += Math.max(1, Math.round(weekStep))) {
    xTicks.push({ x: xFor(week), label: `wk ${week}` });
  }
  if (xTicks[xTicks.length - 1].label !== `wk ${span}`) xTicks.push({ x: xFor(span), label: `wk ${span}` });

  // Where the player changed line, which is the thing a reader most wants to line the shape up against
  const markers: { x: number; label: string }[] = [];
  history.forEach((record, index) => {
    if (index > 0 && record.line !== history[index - 1].line) markers.push({ x: xFor(index), label: `L${record.line}` });
  });

  return { bands, yTicks, xTicks, markers, peakVolume };
}

export const TRACK_BOX: ChartBox = { width: 640, height: 210, left: 46, right: 628, top: 14, bottom: 168 };

// One colour per mass, kept away from the clone colours so the two charts are not confused
const LESION_COLORS = ['#0f766e', '#b45309', '#1d4ed8', '#9d174d', '#4d7c0f', '#6d28d9', '#be123c', '#0e7490'];

/**
 * Each mass's diameter at every scan: the honest view, because a scan every eight weeks is what the
 * patient actually has. It is the chart that shows one mass growing while the others shrink, which is
 * the moment local therapy or a change of line is worth considering.
 */
export function lesionTracks(scans: ScanRecord[]) {
  if (scans.length < 2) return { tracks: [], yTicks: [] as { y: number; label: string }[], xTicks: [] as { x: number; label: string }[], progressions: [] as { x: number }[] };
  const lastWeek = scans[scans.length - 1].week || 1;
  const peak = Math.max(...scans.flatMap((scan) => scan.perLesion.map((entry) => entry.diameter)), 1);
  const axis = Math.max(1, Math.ceil(peak * 1.15));
  const xFor = (week: number) => TRACK_BOX.left + (week / lastWeek) * (TRACK_BOX.right - TRACK_BOX.left);
  const yFor = (cm: number) => TRACK_BOX.bottom - (Math.min(cm, axis) / axis) * (TRACK_BOX.bottom - TRACK_BOX.top);

  const ids: string[] = [];
  for (const scan of scans) for (const entry of scan.perLesion) if (!ids.includes(entry.id)) ids.push(entry.id);

  const tracks = ids.map((id, index) => {
    const points = scans
      .map((scan) => ({ week: scan.week, entry: scan.perLesion.find((item) => item.id === id) }))
      .filter((point) => point.entry !== undefined);
    const label = points[0]?.entry?.label ?? id;
    const latest = points[points.length - 1]?.entry?.diameter ?? 0;
    const first = points[0]?.entry?.diameter ?? 0;
    return {
      id,
      label,
      color: LESION_COLORS[index % LESION_COLORS.length],
      latest,
      // A mass that appeared after week 0 is a new lesion, which is progression on its own
      appearedWeek: points[0]?.week ?? 0,
      change: first > 0 ? (latest - first) / first : 0,
      points: points.map((point) => `${xFor(point.week).toFixed(1)},${yFor(point.entry!.diameter).toFixed(1)}`).join(' '),
      dots: points.map((point) => ({ x: xFor(point.week), y: yFor(point.entry!.diameter) })),
    };
  });

  const step = niceStep(axis);
  const yTicks: { y: number; label: string }[] = [];
  for (let value = 0; value <= axis * 1.001; value += step) yTicks.push({ y: yFor(value), label: `${value >= 10 ? value.toFixed(0) : value.toFixed(1)} cm` });

  const weekStep = Math.max(SCAN_INTERVAL_WEEKS, Math.round(niceStep(lastWeek)));
  const xTicks: { x: number; label: string }[] = [];
  for (let week = 0; week <= lastWeek; week += weekStep) xTicks.push({ x: xFor(week), label: `wk ${week}` });

  const progressions = scans.filter((scan) => scan.response === 'progression').map((scan) => ({ x: xFor(scan.week) }));
  return { tracks, yTicks, xTicks, progressions };
}

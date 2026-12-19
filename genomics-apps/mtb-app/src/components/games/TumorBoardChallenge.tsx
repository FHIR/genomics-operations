'use client';

/**
 * Tumor Board Challenge: a five-year simulation of one patient's metastatic disease, played a week at
 * a time. Sites and prior treatment come from the record; sizes, subclones and everything that happens
 * next are simulated. It is a game, not a prediction, and says so on every screen.
 */
import { type ReactNode, useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { AlertTriangle, Maximize2, Minimize2, Pause, Play, RotateCcw } from 'lucide-react';
import {
  type Drug,
  ALLOWED_COMBINATIONS,
  HOLIDAY,
  MAX_RADIATION_COURSES,
  OLIGOMETASTATIC_LIMIT,
  RADIATION,
  RADIATION_TOXICITY,
  RESISTANCE_MECHANISMS,
  tolerance,
  SCAN_INTERVAL_WEEKS,
  TOTAL_WEEKS,
  UNLOCKED_BY_MECHANISM,
} from './tumorBoardData';
import {
  type GameState,
  createGame,
  setTreatment,
  stepWeek,
  sumOfDiameters,
  targetLesions,
} from './tumorBoardEngine';
import type { Scenario } from './tumorBoardScenario';
import {
  CTDNA_BOX,
  MULLER_BOX,
  TRACK_BOX,
  cloneColors,
  cloneDisplayName,
  formatShare,
  ctdnaSeries,
  lensDots,
  lensViews,
  lastScanSizes,
  reportedDiameter,
  lesionMix,
  type MullerMode,
  formatVolume,
  mullerPlot,
  lesionTracks,
  totalCells,
  wholeBodyMix,
} from './tumorBoardView';
import { readBest, saveBest } from './bestScore';
import { useBannerHeight } from '@/lib/useBannerHeight';

type Speed = 'weekly' | 'monthly' | 'event';
const SPEEDS: { id: Speed; label: string; weeks: number }[] = [
  { id: 'weekly', label: 'Weekly', weeks: 1 },
  { id: 'monthly', label: 'Monthly', weeks: 4 },
  { id: 'event', label: 'To next event', weeks: 26 },
];

const SOURCE_TAG: Record<string, { label: string; className: string }> = {
  report: { label: 'Lab report', className: 'bg-sky-100 text-sky-800' },
  soc: { label: 'Standard of care', className: 'bg-slate-100 text-slate-700' },
  prior: { label: 'Prior line', className: 'bg-rose-100 text-rose-800' },
  unlocked: { label: 'Unlocked by ctDNA', className: 'bg-violet-100 text-violet-800' },
  local: { label: 'Local therapy', className: 'bg-amber-100 text-amber-800' },
  none: { label: 'No drug', className: 'bg-emerald-100 text-emerald-800' },
};

function Meter({ label, value, caption, danger }: { label: string; value: number; caption?: string; danger?: boolean }) {
  const fraction = Math.max(0, Math.min(1, value));
  return (
    <div className="w-44">
      <div className="mb-1 flex justify-between text-xs font-semibold text-slate-600">
        <span>{label}</span><span>{Math.round(fraction * 100)}%</span>
      </div>
      <div className="h-2.5 overflow-hidden rounded-full bg-slate-200">
        <div className={`h-full transition-all ${danger && fraction > 0.7 ? 'bg-rose-500' : fraction > 0.4 ? 'bg-amber-500' : 'bg-emerald-500'}`} style={{ width: `${fraction * 100}%` }} />
      </div>
      {caption ? <div className="mt-1 text-[11px] text-slate-500">{caption}</div> : null}
    </div>
  );
}

export default function TumorBoardChallenge({ scenario, active }: { scenario: Scenario; active: boolean }) {
  const [state, setState] = useState<GameState>(() => createGame(scenario.input));
  const [picked, setPicked] = useState<string[]>([]);
  const [speed, setSpeed] = useState<Speed>('weekly');
  const [running, setRunning] = useState(false);
  // True subclone makeup, which no scan or blood test could show: using it marks the game assisted
  const [groundTruth, setGroundTruth] = useState(false);
  const [usedGroundTruth, setUsedGroundTruth] = useState(false);
  const [zoom, setZoom] = useState<string | null>(null);
  const [reviewWeek, setReviewWeek] = useState<number | null>(null);
  const [mullerMode, setMullerMode] = useState<MullerMode>('share');
  // Which chart, if any, is expanded to the full width of its row
  const [expanded, setExpanded] = useState<'ctdna' | 'clones' | 'masses' | null>(null);
  const [radiationTarget, setRadiationTarget] = useState<string | null>(null);
  const [best, setBest] = useState(0);
  const timer = useRef<ReturnType<typeof setTimeout> | null>(null);
  const bannerHeight = useBannerHeight();

  useEffect(() => { setBest(readBest('tumor-board')); }, []);
  // No reset effect here on purpose: GamesView is keyed on the patient, so a different patient remounts
  // this component with a fresh board. Resetting on the scenario object's identity instead would throw
  // a game away whenever the memo recomputed.

  // Escape closes the expanded chart, as a dialog should
  useEffect(() => {
    if (!expanded) return;
    const onKey = (event: KeyboardEvent) => { if (event.key === 'Escape') setExpanded(null); };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [expanded]);

  // The tab stays mounted while you look at another one, so a game in progress survives. Its clock must
  // not, or weeks would pass out of sight.
  useEffect(() => { if (!active) setRunning(false); }, [active]);

  // Drugs unlocked by a resistance mechanism the player has actually seen in plasma
  const catalog = useMemo(() => {
    const unlocked: Drug[] = state.seenMechanisms
      .map((family): Drug | null => {
        const entry = UNLOCKED_BY_MECHANISM[family];
        if (!entry) return null;
        return {
          id: `unlocked-${family}`,
          name: entry.name,
          drugClass: 'targeted' as const,
          source: 'unlocked' as const,
          defeatedBy: [],
          toxPerWeek: entry.tox,
          cnsPenetrant: entry.cns,
          note: `Covers ${RESISTANCE_MECHANISMS[family]?.label ?? family}`,
        };
      })
      .filter((drug): drug is Drug => drug !== null);
    return [...scenario.catalog.filter((drug) => drug.id !== 'holiday' && drug.id !== 'radiation'), ...unlocked, RADIATION, HOLIDAY];
  }, [scenario.catalog, state.seenMechanisms]);

  const colors = useMemo(() => cloneColors(state.clones), [state.clones]);

  // Reviewing an earlier week. The board is rewound to what was on the screen then: the charts stop at
  // that week, the readouts come from that week's history record, the body view falls back to the scan
  // current at the time, and ground truth replays each mass's real makeup from that week's snapshot, so
  // dragging the slider plays the evolution back.
  const reviewing = reviewWeek !== null && reviewWeek < state.week;
  const shown = useMemo<GameState>(() => {
    if (reviewWeek === null || reviewWeek >= state.week) return state;
    const record = state.history.find((entry) => entry.week === reviewWeek) ?? state.history[reviewWeek];
    return {
      ...state,
      week: reviewWeek,
      history: state.history.slice(0, reviewWeek + 1),
      scans: state.scans.filter((scan) => scan.week <= reviewWeek),
      events: state.events.filter((event) => event.week <= reviewWeek),
      toxicity: record?.toxicity ?? state.toxicity,
      line: record?.line ?? state.line,
      treatment: record?.treatment ?? state.treatment,
      // Each mass as it was that week. A mass with no snapshot had no cells yet, so it is not on the
      // board at all; one that is there carries the clone counts and the detected/ablated state it had.
      lesions: record
        ? state.lesions
          .map((lesion) => {
            const snapshot = record.lesions.find((entry) => entry.id === lesion.id);
            return snapshot ? { ...lesion, cells: snapshot.cells, detected: snapshot.detected, ablated: snapshot.ablated } : null;
          })
          .filter((lesion): lesion is typeof state.lesions[number] => lesion !== null)
        : state.lesions,
      outcome: 'playing',
      awaitingDecision: false,
    };
  }, [state, reviewWeek]);
  const showTruth = groundTruth;
  // Drawn on a dark field unless ground truth is on. Declared here because the chart definitions
  // below reference it; leaving it further down put it in the temporal dead zone and threw.
  const dark = !showTruth;

  const lenses = useMemo(() => lensViews(shown, colors, showTruth), [shown, colors, showTruth]);
  const scanSizes = useMemo(() => lastScanSizes(shown), [shown]);
  const bodyMix = useMemo(() => wholeBodyMix(shown, colors), [shown, colors]);
  const ctdna = useMemo(() => ctdnaSeries(shown.history, state.clones, colors), [shown.history, state.clones, colors]);
  const tracks = useMemo(() => lesionTracks(shown.scans), [shown.scans]);
  const muller = useMemo(() => mullerPlot(shown.history, state.clones, colors, mullerMode), [shown.history, state.clones, colors, mullerMode]);

  // Clones that exist in the body but shed too little to show in plasma: named in the ctDNA key so a
  // colour on the body view is never missing from it
  const undetected = state.clones.filter((clone) => clone.kind !== 'persister'
    && shown.lesions.some((lesion) => (lesion.cells[clone.id] ?? 0) > 0)
    && !ctdna.lines.some((line) => line.id === clone.id));
  const targets = targetLesions(state.lesions);
  const measurable = state.lesions.filter((lesion) => lesion.detected && !lesion.ablated && totalCells(lesion) > 0);
  const irradiable = measurable.filter((lesion) => lesion.irradiatedWeek === undefined);
  // Local therapy is for limited disease, and three courses is the limit
  const radiationBlocked = state.radiationCourses >= MAX_RADIATION_COURSES
    ? `${MAX_RADIATION_COURSES} courses given; that is the limit`
    : measurable.length > OLIGOMETASTATIC_LIMIT
      ? `Too many masses (${measurable.length}): radiotherapy is for limited disease`
      : !irradiable.length
        ? 'Every mass has already been irradiated'
        : null;
  const lastScan = shown.scans[shown.scans.length - 1];
  // The headline number is a measurement, so it comes from the scan unless ground truth is on
  const sum = showTruth ? sumOfDiameters(state.lesions) : lastScan?.sumDiameters ?? sumOfDiameters(state.lesions);
  const changeFromBaseline = state.baselineSum ? (sum - state.baselineSum) / state.baselineSum : 0;
  const weeksToScan = SCAN_INTERVAL_WEEKS - (state.week % SCAN_INTERVAL_WEEKS);
  const died = state.outcome === 'died';
  const totalBurden = state.lesions.reduce((total, lesion) => total + totalCells(lesion), 0);
  const DEATH_TITLE: Record<string, string> = {
    toxicity: 'The patient died of treatment toxicity',
    disease: 'The patient died of progressive disease',
    cns: 'The patient died of progressive brain metastasis',
  };
  const DEATH_LESSON: Record<string, string> = {
    toxicity: 'Toxicity only falls on a treatment holiday, and part of it never falls at all. Controlling the tumor is not the whole job: the patient has to be able to tolerate what you give them.',
    disease: 'Roughly a kilogram of tumor is fatal whatever its makeup. Weeks of control are worth more than a line held too long after it stopped working.',
    cns: 'The brain kills at a size that is trivial elsewhere, and most drugs do not reach it. A CNS-penetrant drug, or radiation to that mass, is the move.',
  };
  const finished = state.outcome !== 'playing';

  // Keeping a pick that is no longer offered would silently treat with a drug the player cannot see
  useEffect(() => {
    setPicked((current) => current.filter((id) => catalog.some((drug) => drug.id === id)));
  }, [catalog]);

  // With one drug chosen, which others may be added to it. Without this the only way to find out was
  // to click and watch the first choice vanish.
  const partners = useMemo(() => {
    const chosen = picked.filter((id) => id !== 'holiday' && id !== 'radiation');
    const set = new Set<string>();
    if (chosen.length !== 1) return set;
    for (const [left, right] of ALLOWED_COMBINATIONS[scenario.cancerType]) {
      if (left === chosen[0]) set.add(right);
      if (right === chosen[0]) set.add(left);
    }
    return set;
  }, [picked, scenario.cancerType]);
  const soloPick = picked.length === 1 ? catalog.find((drug) => drug.id === picked[0]) : undefined;

  // The three charts, defined once and rendered either in the row or in the expanded overlay
  type ChartId = 'ctdna' | 'clones' | 'masses';
  interface ChartPanel { id: ChartId; title: string; badge?: ReactNode; note: ReactNode; controls?: ReactNode; body: ReactNode }

  const charts: ChartPanel[] = [
    {
      id: 'ctdna',
      title: 'ctDNA, weekly',
      note: 'variant fraction in plasma \u00b7 detection floor 0.1%',
      body: (
        <>
        <svg viewBox={`0 0 ${CTDNA_BOX.width} ${CTDNA_BOX.height}`} className="mt-1.5 h-auto w-full" role="img" aria-label="ctDNA over time, one line per clone that sheds a marker">
          <g stroke="#e2e8f0" strokeWidth="1">
            {ctdna.ticks.map((tick) => <line key={tick.label} x1={CTDNA_BOX.left} y1={tick.y} x2={CTDNA_BOX.right} y2={tick.y} />)}
          </g>
          <g fontSize="10" fill="#64748b">
            {ctdna.ticks.map((tick) => <text key={tick.label} x="8" y={tick.y + 3}>{tick.label}</text>)}
            <text x={CTDNA_BOX.left} y="168">wk 0</text>
            {shown.history.length > 1
              ? <text x={CTDNA_BOX.right - 28} y="168">wk {shown.history.length - 1}</text>
              : null}
          </g>
          {ctdna.floorY !== undefined ? (
            <>
              <line x1={CTDNA_BOX.left} y1={ctdna.floorY} x2={CTDNA_BOX.right} y2={ctdna.floorY} stroke="#cbd5e1" strokeDasharray="2 3" />
              <text x={CTDNA_BOX.right - 100} y={ctdna.floorY - 3} fontSize="9" fill="#94a3b8">detection floor 0.1%</text>
            </>
          ) : null}
          {ctdna.lines.map((line) => (
            <g key={line.id}>
              <polyline points={line.points} fill="none" stroke={line.color} strokeWidth="2.5" />
              {line.dots.map((dot, index) => <circle key={index} cx={dot.x} cy={dot.y} r="2.6" fill={line.color} />)}
            </g>
          ))}
        </svg>
        <div className="flex flex-wrap gap-x-4 text-xs text-slate-600">
          {ctdna.lines.length
            ? ctdna.lines.map((line) => <span key={line.id}><span style={{ color: line.color }} className="font-bold">━</span> {line.label} {line.latest.toFixed(2)}%</span>)
            : <span className="text-slate-500">Nothing above the 0.1% floor yet.</span>}
          {undetected.map((clone) => (
            <span key={clone.id} className="text-slate-400">
              <span style={{ color: colors[clone.id] }} className="font-bold">╌</span> {cloneDisplayName(clone)}: below the 0.1% floor
            </span>
          ))}
          <span className="text-slate-500">Persisters carry no DNA marker</span>
        </div>
        </>
      ),
    },
    ...(usedGroundTruth || finished ? [{
      id: 'clones' as const,
      title: 'Clone history',
      badge: (
        <span className="rounded bg-orange-100 px-1.5 py-0.5 text-[11px] font-semibold text-orange-900">
          {finished && !usedGroundTruth ? 'end of game' : 'ground truth'}
        </span>
      ),
      note: mullerMode === 'share'
        ? 'each band is a clone\u2019s share \u2014 shows a takeover before it shows as growth'
        : 'height is total tumor, each band a clone\u2019s share \u2014 \u201csmaller but worse\u201d is a narrowing shape one band takes over',
      controls: (
        <div className="flex rounded-lg bg-slate-100 p-0.5" role="group" aria-label="Clone history scale">
          {(['share', 'burden'] as MullerMode[]).map((mode) => (
            <button key={mode} type="button" onClick={() => setMullerMode(mode)} aria-pressed={mullerMode === mode} className={`rounded-md px-2.5 py-1.5 text-xs font-semibold capitalize ${mullerMode === mode ? 'bg-white text-slate-900 shadow-sm' : 'text-slate-500'}`}>{mode}</button>
          ))}
        </div>
      ),
      body: (
        <>
      {muller.bands.length ? (
        <>
          <svg viewBox={`0 0 ${MULLER_BOX.width} ${MULLER_BOX.height}`} className="h-auto w-full" role="img" aria-label={`Muller plot: ${muller.bands.map((band) => `${band.label} ${Math.round(band.share * 100)}%`).join(', ')} at week ${state.week}`}>
            <g stroke="#e2e8f0" strokeWidth="1">
              {muller.yTicks.map((tick) => (
                <g key={tick.label}>
                  <line x1={MULLER_BOX.left} y1={tick.y} x2={MULLER_BOX.right} y2={tick.y} />
                  {tick.mirrorY !== undefined ? <line x1={MULLER_BOX.left} y1={tick.mirrorY} x2={MULLER_BOX.right} y2={tick.mirrorY} /> : null}
                </g>
              ))}
            </g>
            {muller.bands.map((band) => <path key={band.id} d={band.path} fill={band.color} opacity="0.92" />)}
            {/* The sampled weeks on each band's upper edge, so the shape reads as data and not as a smooth curve */}
            {muller.bands.map((band) => (
              <g key={`dots-${band.id}`}>
                {band.dots.map((dot, index) => (
                  <circle key={index} cx={dot.x} cy={dot.y} r="1.9" fill={dark ? '#0f172a' : '#fff'} stroke={band.color} strokeWidth="1.1" />
                ))}
              </g>
            ))}
            <g fontSize="10" fill="#64748b">
              {muller.yTicks.map((tick) => <text key={tick.label} x={MULLER_BOX.left - 6} y={tick.y + 3} textAnchor="end">{tick.label}</text>)}
              {muller.xTicks.map((tick) => <text key={tick.label} x={tick.x} y={MULLER_BOX.bottom + 20} textAnchor="middle">{tick.label}</text>)}
            </g>
            {muller.markers.map((marker) => (
              <g key={marker.label + marker.x}>
                <line x1={marker.x} y1={MULLER_BOX.top} x2={marker.x} y2={MULLER_BOX.bottom} stroke="#0f172a" strokeWidth="1" strokeDasharray="3 3" />
                <text x={marker.x + 3} y={MULLER_BOX.top + 9} fontSize="9" fontWeight="700" fill="#0f172a">{marker.label}</text>
              </g>
            ))}
            <line x1={MULLER_BOX.left} y1={MULLER_BOX.bottom} x2={MULLER_BOX.right} y2={MULLER_BOX.bottom} stroke="#cbd5e1" />
          </svg>
          <div className="flex flex-wrap gap-x-4 gap-y-1 text-xs text-slate-600">
            {muller.bands.map((band) => (
              <span key={band.id} className="inline-flex items-center gap-1.5">
                <span className="h-2.5 w-2.5 rounded-full" style={{ background: band.color }} />
                {band.label} <strong className="tabular-nums">{Math.round(band.share * 100)}%</strong>
              </span>
            ))}
            {muller.markers.length ? <span className="text-slate-500">Dashed rules mark where you changed line.</span> : null}
            <span className="text-slate-500">Rings are sampled weeks; the makeup is recomputed every week.</span>
            {mullerMode === 'burden' ? <span className="text-slate-500">Each pair of rules encloses that much tumor; peak so far {formatVolume(muller.peakVolume)} cm³.</span> : null}
          </div>
        </>
      ) : <p className="mt-1 text-xs text-slate-500">Play a few weeks and the clone history appears here.</p>}
        </>
      ),
    }] : []),
    {
      id: 'masses',
      title: 'Mass sizes',
      note: 'one line per mass, at each scan \u2014 where one mass growing against the trend shows up',
      body: (
        <>
      {tracks.tracks.length ? (
        <>
          <svg viewBox={`0 0 ${TRACK_BOX.width} ${TRACK_BOX.height}`} className="h-auto w-full" role="img" aria-label={`Mass sizes by scan: ${tracks.tracks.map((track) => `${track.label} ${track.latest.toFixed(1)} cm`).join(', ')}`}>
            <g stroke="#e2e8f0" strokeWidth="1">
              {tracks.yTicks.map((tick) => <line key={tick.label} x1={TRACK_BOX.left} y1={tick.y} x2={TRACK_BOX.right} y2={tick.y} />)}
            </g>
            {tracks.progressions.map((marker, index) => (
              <line key={index} x1={marker.x} y1={TRACK_BOX.top} x2={marker.x} y2={TRACK_BOX.bottom} stroke="#f43f5e" strokeWidth="1" strokeDasharray="3 3" />
            ))}
            <g fontSize="10" fill="#64748b">
              {tracks.yTicks.map((tick) => <text key={tick.label} x={TRACK_BOX.left - 6} y={tick.y + 3} textAnchor="end">{tick.label}</text>)}
              {tracks.xTicks.map((tick) => <text key={tick.label} x={tick.x} y={TRACK_BOX.bottom + 18} textAnchor="middle">{tick.label}</text>)}
            </g>
            {tracks.tracks.map((track) => (
              <g key={track.id}>
                <polyline points={track.points} fill="none" stroke={track.color} strokeWidth="2.5" />
                {track.dots.map((dot, index) => <circle key={index} cx={dot.x} cy={dot.y} r="3.2" fill={dark ? '#0f172a' : '#fff'} stroke={track.color} strokeWidth="1.6" />)}
              </g>
            ))}
          </svg>
          <div className="flex flex-wrap gap-x-4 gap-y-1 text-xs text-slate-600">
            {tracks.tracks.map((track) => (
              <span key={track.id} className="inline-flex items-center gap-1.5">
                <span className="h-2.5 w-2.5 rounded-full" style={{ background: track.color }} />
                {track.label} <strong className="tabular-nums">{track.latest.toFixed(1)} cm</strong>
                <span className={track.change > 0.2 ? 'text-rose-700' : track.change < -0.3 ? 'text-emerald-700' : 'text-slate-500'}>
                  ({track.change >= 0 ? '+' : '−'}{Math.abs(Math.round(track.change * 100))}%{track.appearedWeek > 0 ? `, new at wk ${track.appearedWeek}` : ''})
                </span>
              </span>
            ))}
            {tracks.progressions.length ? <span className="text-slate-500">Dashed red marks a scan called progression.</span> : null}
            <span className="text-slate-500">Rings are scans; nothing is measured between them.</span>
          </div>
        </>
      ) : <p className="mt-1 text-xs text-slate-500">The first scan is at week {SCAN_INTERVAL_WEEKS}; sizes appear once there are two to compare.</p>}
        </>
      ),
    },
  ];
  const expandedChart = charts.find((chart) => chart.id === expanded) ?? null;

  // Title left, controls and the expand toggle pinned right, the explanatory note on its own line.
  // Putting the note in the same flex row was what pushed each chart's button to a different place.
  const chartHeader = (chart: ChartPanel, inModal: boolean) => (
    <div className="mb-1.5">
      <div className="flex flex-wrap items-center gap-2">
        <h4 className="text-[15px] font-bold text-slate-900">{chart.title}</h4>
        {chart.badge}
        <div className="ml-auto flex items-center gap-1.5">
          {chart.controls}
          <button
            type="button"
            onClick={() => setExpanded(inModal ? null : chart.id)}
            title={inModal ? 'Close' : `Expand ${chart.title}`}
            className="inline-flex items-center gap-1 rounded-lg border border-slate-300 px-2 py-1 text-[11px] font-semibold text-slate-500 hover:border-slate-900 hover:text-slate-900"
          >
            {inModal ? <Minimize2 size={12} aria-hidden="true" /> : <Maximize2 size={12} aria-hidden="true" />}
            {inModal ? 'Close' : 'Expand'}
          </button>
        </div>
      </div>
      <p className="mt-0.5 text-xs text-slate-500">{chart.note}</p>
    </div>
  );

  const togglePick = (id: string) => {
    setPicked((current) => {
      if (current.includes(id)) return current.filter((entry) => entry !== id);
      if (id === 'holiday' || id === 'radiation') return [id];
      const withoutSpecials = current.filter((entry) => entry !== 'holiday' && entry !== 'radiation');
      if (!withoutSpecials.length) return [id];
      const pair: [string, string] = [withoutSpecials[0], id];
      const allowed = ALLOWED_COMBINATIONS[scenario.cancerType].some(
        ([left, right]) => (left === pair[0] && right === pair[1]) || (left === pair[1] && right === pair[0]),
      );
      return allowed ? pair : [id];
    });
  };

  const advance = useCallback((weeks: number) => {
    setReviewWeek(null);
    setState((current) => {
      if (current.outcome !== 'playing') return current;
      let next = current;
      if (picked.length && picked.join('|') !== current.treatment.join('|')) {
        next = setTreatment(next, picked, next.awaitingDecision);
      }
      for (let step = 0; step < weeks; step += 1) {
        if (next.outcome !== 'playing' || next.awaitingDecision) break;
        if (next.toxicityWarned && !current.toxicityWarned) break;
        if (next.burdenWarned && !current.burdenWarned) break;
        next = stepWeek(next, {
          catalog,
          presentTargets: scenario.presentTargets,
          radiationTargetId: next.treatment.includes('radiation')
            ? (radiationTarget ?? next.lesions.find((lesion) => lesion.detected && !lesion.ablated && lesion.irradiatedWeek === undefined)?.id)
            : undefined,
        });
      }
      return next;
    });
    // A course is delivered once and is then spent, so it cannot be left selected to clear the body
    setPicked((current) => current.filter((id) => id !== 'radiation'));
  }, [catalog, picked, scenario.presentTargets, radiationTarget]);

  // The clock stops by itself on a scan, a ctDNA rise or a toxicity threshold, all of which the engine
  // reports as awaitingDecision or as the end of the game
  useEffect(() => {
    if (!running || !active) return;
    if (state.outcome !== 'playing' || state.awaitingDecision || state.toxicityWarned || state.burdenWarned) { setRunning(false); return; }
    timer.current = setTimeout(() => advance(SPEEDS.find((entry) => entry.id === speed)?.weeks ?? 1), 420);
    return () => { if (timer.current) clearTimeout(timer.current); };
  }, [running, active, state.week, state.outcome, state.awaitingDecision, state.toxicityWarned, state.burdenWarned, speed, advance]);

  useEffect(() => {
    if (finished && state.weeksOfControl > best) {
      setBest(state.weeksOfControl);
      saveBest('tumor-board', state.weeksOfControl);
    }
  }, [finished, state.weeksOfControl, best]);

  // Only a mass that is on the board being shown: rewinding past the scan that found one drops it
  const zoomLesion = zoom && lenses.some((lens) => lens.id === zoom)
    ? shown.lesions.find((lesion) => lesion.id === zoom)
    : undefined;
  const zoomMix = zoomLesion ? lesionMix(zoomLesion, state.clones, colors) : [];
  // Clones that had not arisen by the reviewed week are simply absent from that week's snapshot
  // Whatever picture is on screen, the key lists exactly the clones in it, so no colour is unlabelled.
  // Not zoomed that is every clone with any cells at all, not just those above the bar's threshold:
  // a clone can be a visible slice of one small mass and still round to nothing across the body. The
  // share quoted is always the whole-body one, so the numbers mean the same thing in both views.
  const legendMix = zoomLesion ? zoomMix : wholeBodyMix(shown, colors, 0);
  // A mass can vanish from the board when you rewind past the scan that found it
  const zoomDots = zoomLesion
    ? lensDots(140, 165, 130, 9, zoomMix.map((entry) => ({ ...entry, persister: entry.id === 'persister' })), `zoom-${zoomLesion.id}`, showTruth ? null : '#64748b')
    : [];

  const restart = () => {
    setState(createGame(scenario.input));
    setPicked([]);
    setRunning(false);
    setZoom(null);
    setReviewWeek(null);
    setExpanded(null);
    setUsedGroundTruth(false);
    setGroundTruth(false);
  };

  return (
    <div className="space-y-3.5">
      <div className="flex items-center gap-2.5 rounded-xl bg-amber-100 px-3.5 py-2 text-[13px] font-medium text-amber-900">
        <AlertTriangle size={16} aria-hidden="true" />
        Simulation for learning. Not a prediction for this patient.
      </div>

      <details className="rounded-2xl bg-white p-4 shadow-sm ring-1 ring-slate-200">
        <summary className="cursor-pointer text-[15px] font-bold text-slate-900">How to play</summary>
        <div className="mt-2 space-y-2 text-sm leading-6 text-slate-600">
          <p>
            <strong className="text-slate-800">The goal.</strong> Keep this patient&rsquo;s disease under control for as long as you
            can over five years. Your score is <strong>weeks of disease control</strong>: every week with less tumor than there was
            at week 0. Lines of therapy used and peak toxicity are shown alongside it, because getting there on fewer lines and with
            a patient who can still tolerate treatment is the better result.
          </p>
          <p>
            <strong className="text-slate-800">Each turn.</strong> Pick a treatment and advance. You may pick two drugs only where
            that pair is one that is actually given together. Treatment holidays and radiation to a single mass are choices too.
            A scan comes every {SCAN_INTERVAL_WEEKS} weeks and reports by RECIST; ctDNA is reported every week, but nothing below
            0.1% of plasma shows up, and brain lesions shed very little.
          </p>
          <p>
            <strong className="text-slate-800">What you are up against.</strong> Resistant cells are already there before you give
            the drug &mdash; treatment selects them, it does not create them. Each mass evolves on its own, new masses can seed
            during play, and drug-tolerant persisters survive almost anything but revert during a holiday. Toxicity builds while
            you treat and falls while you don&rsquo;t; at 100% the patient is forced off treatment, and some of it never reverses.
          </p>
          <p>
            <strong className="text-slate-800">Progression is a decision point, not a loss.</strong> When a scan shows progression
            the clock stops and asks for your next line, which is what a tumor board does. The game always runs the full five years.
            Expect to face progression two or three times.
          </p>
          <p>
            <strong className="text-slate-800">The ground-truth view is cheating, gently.</strong> By default you see what a scan
            and a blood test would show, which is all a tumor board ever has. Ground truth reveals the real subclone makeup of every
            mass and its size this week, rather than the last scan&rsquo;s measurements, and it unlocks the Clone history panel; no test can
            do any of that, so using it marks the game assisted. Once you have, the panel stays available whether the switch is on or off.
          </p>
        </div>
      </details>

      {/* Sticky under the patient banner: advancing a week is pointless if the numbers it changes have
          scrolled off the screen */}
      <div
        className="sticky z-20 flex flex-wrap items-end gap-6 rounded-2xl bg-white p-4 shadow-sm ring-1 ring-slate-200"
        style={{ top: bannerHeight + 8 }}
      >
        <div>
          <div className="text-xs font-semibold uppercase tracking-wide text-slate-500">Tumor Board Challenge</div>
          <h3 className="mt-0.5 text-lg font-bold text-slate-900">{scenario.cancerLabel} · {lenses.length} masses</h3>
        </div>
        <div className="ml-auto text-sm">
          <span className="text-slate-500">Week</span> <strong className="text-3xl">{shown.week}</strong>
          <span className="text-slate-400"> / {TOTAL_WEEKS} · year {Math.floor(shown.week / 52) + 1} of 5</span>
        </div>
        <Meter label="Toxicity" value={shown.toxicity / 100} caption={!reviewing && state.cumulativeToxicity > 5 ? `${Math.round(state.cumulativeToxicity)}% will not reverse` : undefined} danger />
        <div className="w-52">
          <div className="mb-1 flex justify-between text-xs font-semibold text-slate-600">
            <span>Sum of diameters vs baseline</span>
            <span>{changeFromBaseline >= 0 ? '+' : '−'}{Math.abs(Math.round(changeFromBaseline * 100))}%</span>
          </div>
          <div className="h-2.5 overflow-hidden rounded-full bg-slate-200">
            <div className={`h-full ${changeFromBaseline < -0.3 ? 'bg-emerald-500' : changeFromBaseline > 0.2 ? 'bg-rose-500' : 'bg-amber-500'}`} style={{ width: `${Math.min(100, Math.abs(changeFromBaseline) * 100)}%` }} />
          </div>
          <div className="mt-1 text-[11px] text-slate-500">{lastScan ? `Week ${lastScan.week} scan: ${lastScan.response}` : 'No scan yet'}{reviewing ? '' : ` · next in ${weeksToScan} wk`}</div>
        </div>
        <div className="text-sm">
          <div className="text-xs font-semibold uppercase tracking-wide text-slate-500">Line</div>
          <strong className="text-xl">{shown.line}</strong>
          <div className="text-[11px] text-slate-500">{reviewing ? 'as at this week' : `${state.weeksOfControl} wk of control${best ? ` · best ${best}` : ''}`}</div>
        </div>
      </div>

      {reviewing ? (
        <div className="flex flex-wrap items-center gap-3 rounded-2xl bg-sky-50 p-3 text-sm text-sky-900 ring-1 ring-sky-300">
          <strong>Reviewing week {shown.week}.</strong>
          <span>
            The board, the charts and the readouts are as they stood then, not where the patient is now; the clock is held at
            week {state.week}. Drag the slider with ground truth on to watch the subclones take the body over week by week.
          </span>
          <button type="button" onClick={() => setReviewWeek(null)} className="ml-auto rounded-lg bg-sky-900 px-3 py-1.5 text-xs font-semibold text-white">
            Return to week {state.week}
          </button>
        </div>
      ) : null}

      {!finished && !reviewing && (state.toxicityWarned || state.burdenWarned) ? (
        <div className="rounded-2xl bg-amber-50 p-4 text-sm text-amber-900 ring-1 ring-amber-300">
          {state.toxicityWarned ? (
            <>
              <strong className="block text-base">Toxicity is at {Math.round(state.toxicity)}%. At 100% the patient dies of treatment.</strong>
              <p className="mt-1">A treatment holiday lets it fall by 3 points a week. Staying on treatment will not bring it down.</p>
            </>
          ) : null}
          {state.burdenWarned ? (
            <>
              <strong className="mt-1 block text-base">Tumor burden is about {Math.round(totalBurden / 1e9)} cm³. Past roughly 1 kg the disease itself is fatal.</strong>
              <p className="mt-1">Something has to work, or shrink the biggest masses. A holiday will not help here.</p>
            </>
          ) : null}
        </div>
      ) : null}

      {state.awaitingDecision && !reviewing ? (
        <div className="rounded-2xl bg-rose-50 p-4 text-sm text-rose-900 ring-1 ring-rose-200">
          <strong className="block text-base">Progression at week {state.week}. The board has to decide.</strong>
          <p className="mt-1">
            {state.events.filter((event) => event.week === state.week).map((event) => event.text).join(' · ') || 'The scan shows growth over the nadir.'}
          </p>
          <p className="mt-1 text-rose-800">Pick the next line below and advance. Progression is a decision point, not the end of the game.</p>
        </div>
      ) : null}

      <div className="flex flex-wrap items-stretch gap-3.5">
        <section className="flex min-w-[380px] flex-1 flex-col gap-2.5 rounded-2xl bg-white p-4 shadow-sm ring-1 ring-slate-200">
          <div className="flex items-center gap-2.5">
            <h4 className="text-[15px] font-bold text-slate-900">Body</h4>
            <div className="ml-auto flex rounded-lg bg-slate-100 p-0.5" role="group" aria-label="What the game shows you: the last scan, or the ground truth behind it">
              <button type="button" onClick={() => setGroundTruth(false)} aria-pressed={!showTruth} className={`rounded-md px-2.5 py-1.5 text-xs font-semibold ${!showTruth ? 'bg-white text-slate-900 shadow-sm' : 'text-slate-500'}`}>
                Last scan{lastScan ? ` · week ${lastScan.week}` : ''}
              </button>
              <button type="button" onClick={() => { setGroundTruth(true); setUsedGroundTruth(true); }} aria-pressed={showTruth} className={`rounded-md px-2.5 py-1.5 text-xs font-semibold ${showTruth ? 'bg-white text-slate-900 shadow-sm' : 'text-slate-500'}`}>
                Ground truth · all clones
              </button>
            </div>
          </div>

          {showTruth && bodyMix.length ? (
            <div>
              <div className="mb-1 flex justify-between text-xs font-semibold text-slate-600">
                <span>All tumor cells, whole body</span>
                <span>{bodyMix.map((entry) => `${Math.round(entry.fraction * 100)}%`).join(' · ')}</span>
              </div>
              <div className="flex h-3 overflow-hidden rounded-full">
                {bodyMix.map((entry) => <div key={entry.id} style={{ width: `${entry.fraction * 100}%`, background: entry.color }} />)}
              </div>
            </div>
          ) : null}

          {zoomLesion ? (
            <svg viewBox="0 0 400 330" className="h-auto max-h-[46vh] w-full rounded-xl" style={{ background: dark ? '#0f172a' : '#f8fafc' }} role="img" aria-label={`${zoomLesion.label} magnified`}>
              <circle cx="140" cy="165" r="130" fill={dark ? '#1e293b' : '#fff'} stroke="#64748b" strokeWidth="2" />
              {zoomDots.map((dot, index) => (dot.square
                ? <rect key={index} x={dot.x - 3.1} y={dot.y - 3.1} width="6.2" height="6.2" rx="1" fill={dot.fill} />
                : <circle key={index} cx={dot.x} cy={dot.y} r="3.6" fill={dot.fill} />))}
              <text x="290" y="40" fontSize="13" fontWeight="700" fill={dark ? '#e2e8f0' : '#334155'}>{zoomLesion.label}</text>
              <text x="290" y="58" fontSize="10" fill={dark ? '#94a3b8' : '#64748b'}>{reportedDiameter(zoomLesion, scanSizes, showTruth).toFixed(1)} cm</text>
              {groundTruth
                ? <text x="290" y="82" fontSize="9" fill={dark ? '#94a3b8' : '#64748b'}>Makeup in the key below.</text>
                : <text x="290" y="82" fontSize="9" fill="#94a3b8">Clones hidden on scan.</text>}
            </svg>
          ) : (
            <svg viewBox="0 0 400 330" className="h-auto max-h-[46vh] w-full rounded-xl" style={{ background: dark ? '#0f172a' : '#f8fafc' }} role="img" aria-label="Body with a magnified lens for each mass, showing its cells colored by subclone">
              <g transform="translate(80 -10)">
                <g fill={dark ? '#1e293b' : '#fff'} stroke={dark ? '#475569' : '#cbd5e1'} strokeWidth="1.5">
                  <circle cx="120" cy="42" r="26" />
                  <path d="M108 66 h24 v12 h-24z" />
                  <path d="M70 80 Q120 70 170 80 L190 100 L200 220 L188 222 L176 120 L172 230 Q174 270 170 300 L70 300 Q66 270 68 230 L64 120 L52 222 L40 220 L50 100 Z" />
                  <path d="M72 300 L118 300 L116 345 L80 345 Z" />
                  <path d="M122 300 L168 300 L160 345 L124 345 Z" />
                </g>
                <g fill="none" stroke={dark ? '#334155' : '#e2e8f0'} strokeWidth="1.2">
                  <ellipse cx="97" cy="140" rx="20" ry="36" />
                  <ellipse cx="143" cy="140" rx="20" ry="36" />
                  <path d="M74 190 Q100 178 140 192 Q130 222 96 228 Q76 224 74 190Z" />
                  <path d="M92 290 L92 244 Q120 236 148 244 L148 282 Q146 296 130 296" />
                </g>
              </g>
              {lenses.map((lens) => (
                <g key={lens.id}>
                  <line x1={lens.x} y1={lens.y} x2={lens.cx} y2={lens.cy} stroke="#64748b" strokeWidth="1" />
                  <circle cx={lens.x} cy={lens.y} r={lens.r} fill={dark ? '#e2e8f0' : '#0f172a'} stroke="#64748b" strokeWidth="1" />
                  <circle cx={lens.cx} cy={lens.cy} r={lens.lensR} fill={dark ? '#1e293b' : '#fff'} stroke="#64748b" strokeWidth="1.5" />
                  {lens.dots.map((dot, index) => (dot.square
                    ? <rect key={index} x={dot.x - 1.7} y={dot.y - 1.7} width="3.4" height="3.4" fill={dot.fill} />
                    : <circle key={index} cx={dot.x} cy={dot.y} r="2" fill={dot.fill} />))}
                  <text x={lens.cx} y={lens.labelY} textAnchor="middle" fontSize="10" fontWeight="700" fill={dark ? '#e2e8f0' : '#334155'}>{lens.label}</text>
                  <text x={lens.cx} y={lens.subtitleY} textAnchor="middle" fontSize="9" fill={dark ? '#94a3b8' : '#64748b'}>{lens.subtitle}</text>
                </g>
              ))}
            </svg>
          )}

          <div className="flex flex-wrap items-center gap-1.5">
            <span className="mr-0.5 text-xs font-semibold text-slate-600">Zoom</span>
            <button type="button" onClick={() => setZoom(null)} className={`rounded-lg border px-2.5 py-1.5 text-xs font-semibold ${zoom === null ? 'border-slate-900 bg-slate-900 text-white' : 'border-slate-300 bg-white text-slate-700'}`}>Whole body</button>
            {lenses.map((lens) => (
              <button key={lens.id} type="button" onClick={() => setZoom(lens.id)} className={`rounded-lg border px-2.5 py-1.5 text-xs font-semibold ${zoom === lens.id ? 'border-slate-900 bg-slate-900 text-white' : 'border-slate-300 bg-white text-slate-700'}`}>{lens.label}</button>
            ))}
          </div>

          <div className="flex flex-wrap gap-x-3 gap-y-1.5 text-xs text-slate-600">
            <span className="font-semibold text-slate-700">{zoomLesion ? `${zoomLesion.label} makeup` : 'Whole body'}</span>
            {legendMix.map((entry) => (
              <span key={entry.id} className="inline-flex items-center gap-1.5">
                <span
                  className={`h-2.5 w-2.5 ${entry.id === 'persister' ? 'rounded-[1px]' : 'rounded-full'}`}
                  style={{ background: entry.color }}
                />
                {entry.label}{showTruth ? <strong className="tabular-nums"> {formatShare(entry.fraction)}</strong> : null}
              </span>
            ))}
          </div>
          <p className="text-[11px] text-slate-500">
            Cell pictures are schematic. Genetic subclones are drawn as patches because a clone descends from one cell;
            drug-tolerant persisters are scattered singles because they are a reversible state, not a lineage, and carry no ctDNA marker.
            Masses differ from each other because most metastases are founded by a single clone, so one can be almost entirely
            resistant while its neighbour is barely touched.
          </p>
          <p className="text-[11px] text-slate-500">This switch governs the Clone history panel below as well as the picture above.</p>
          {usedGroundTruth ? <div className="rounded-lg bg-orange-100 px-2.5 py-1.5 text-xs text-orange-900">Ground truth was used: this game is marked assisted.</div> : null}
        </section>

        <section className="flex min-w-[400px] flex-1 flex-col gap-2.5 rounded-2xl bg-white p-4 shadow-sm ring-1 ring-slate-200">
          <div className="flex items-baseline gap-2">
            <h4 className="text-[15px] font-bold text-slate-900">Treatment for week {state.week + 1}</h4>
            <span className="text-xs text-slate-500">
              {soloPick && partners.size
                ? `${soloPick.name} chosen — the outlined drug${partners.size > 1 ? 's' : ''} below can be added to it`
                : soloPick
                  ? `${soloPick.name} chosen — it has no partner here, so anything else you pick replaces it`
                  : 'up to two, where the pair is one that is actually given'}
            </span>
          </div>
          <div className="grid min-h-[12rem] flex-1 gap-2 overflow-y-auto pr-1 sm:grid-cols-2">
            {catalog.map((drug) => {
              const on = picked.includes(drug.id);
              const current = state.treatment.includes(drug.id);
              const tag = SOURCE_TAG[drug.source] ?? SOURCE_TAG.soc;
              const blocked = drug.id === 'radiation' ? radiationBlocked : null;
              const tol = tolerance(drug);
              const combinable = partners.has(drug.id);
              return (
                <button
                  key={drug.id}
                  type="button"
                  onClick={() => togglePick(drug.id)}
                  aria-pressed={on}
                  disabled={finished || blocked !== null}
                  title={blocked ?? undefined}
                  className={`rounded-xl border px-2.5 py-2 text-left disabled:opacity-50 ${
                    on ? 'border-2 border-sky-600 bg-sky-50'
                      : combinable ? 'border-2 border-emerald-500 bg-emerald-50'
                        : 'border-slate-300 bg-white'}`}
                >
                  <span className="flex justify-between gap-1.5 text-sm font-semibold text-slate-900">
                    <span>{drug.name}</span>
                    <span
                      className={`text-[11px] font-medium ${tol?.tone === 'bad' ? 'text-rose-700' : tol?.tone === 'good' ? 'text-emerald-700' : 'text-slate-500'}`}
                      title={tol?.detail}
                    >
                      {drug.id === 'radiation'
                        ? `toxicity +${RADIATION_TOXICITY}%/course · ${MAX_RADIATION_COURSES - state.radiationCourses} left`
                        : tol?.short}
                    </span>
                  </span>
                  <span className="mt-1 block">
                    <span className={`rounded px-1.5 py-0.5 text-[11px] font-semibold ${tag.className}`}>
                      {tag.label}{drug.evidence ? ` · level ${drug.evidence}` : ''}{drug.resistanceOnReport ? ' · resistance' : ''}
                    </span>
                    {current ? <span className="ml-1.5 rounded bg-emerald-100 px-1.5 py-0.5 text-[11px] font-semibold text-emerald-800">on it now</span> : null}
                    {combinable ? <span className="ml-1.5 rounded bg-emerald-600 px-1.5 py-0.5 text-[11px] font-semibold text-white">+ can be added</span> : null}
                  </span>
                  {drug.note ? <span className="mt-0.5 block text-[11px] text-slate-500">{drug.note}</span> : null}
                  {blocked ? <span className="mt-0.5 block text-[11px] font-medium text-rose-700">{blocked}</span> : null}
                </button>
              );
            })}
          </div>
          {picked.includes('radiation') && irradiable.length ? (
            <label className="flex flex-wrap items-center gap-2 rounded-xl bg-amber-50 px-3 py-2 text-xs text-amber-900 ring-1 ring-amber-200">
              <strong>Aim the course at</strong>
              <select
                value={radiationTarget ?? irradiable[0].id}
                onChange={(event) => setRadiationTarget(event.target.value)}
                className="rounded-lg border border-amber-300 bg-white px-2 py-1 text-xs"
              >
                {irradiable.map((lesion) => (
                  <option key={lesion.id} value={lesion.id}>{lesion.label} · {reportedDiameter(lesion, scanSizes, showTruth).toFixed(1)} cm</option>
                ))}
              </select>
              <span>Delivered when you advance, then spent. It costs toxicity once, and some of that never reverses.</span>
            </label>
          ) : null}
          <div className="flex flex-wrap items-center gap-2.5 pt-1">
            <button
              type="button"
              onClick={() => advance(SPEEDS.find((entry) => entry.id === speed)?.weeks ?? 1)}
              disabled={finished || reviewing}
              className="rounded-xl bg-emerald-600 px-4 py-2.5 text-sm font-semibold text-white disabled:opacity-50"
            >
              Advance
            </button>
            <button
              type="button"
              onClick={() => setRunning((value) => !value)}
              disabled={finished || reviewing || state.awaitingDecision}
              className="inline-flex items-center gap-1.5 rounded-xl border border-slate-300 px-3 py-2.5 text-sm font-semibold text-slate-700 disabled:opacity-50"
            >
              {running ? <Pause size={15} aria-hidden="true" /> : <Play size={15} aria-hidden="true" />}{running ? 'Pause' : 'Run'}
            </button>
            <div className="flex rounded-lg bg-slate-100 p-0.5" role="group" aria-label="Clock speed">
              {SPEEDS.map((entry) => (
                <button key={entry.id} type="button" onClick={() => setSpeed(entry.id)} aria-pressed={speed === entry.id} className={`rounded-md px-2.5 py-1.5 text-xs font-semibold ${speed === entry.id ? 'bg-white text-slate-900 shadow-sm' : 'text-slate-500'}`}>{entry.label}</button>
              ))}
            </div>
            <button type="button" onClick={restart} className="ml-auto inline-flex items-center gap-1.5 text-xs font-semibold text-slate-500 hover:text-slate-900">
              <RotateCcw size={14} aria-hidden="true" />Restart
            </button>
            {state.history.length > 1 ? (
              <label className="flex w-full items-center gap-2 text-xs text-slate-600">
                Review week
                <input
                  type="range"
                  min={0}
                  max={state.week}
                  value={reviewWeek ?? state.week}
                  onChange={(event) => {
                    const value = Number(event.target.value);
                    setReviewWeek(value >= state.week ? null : value);
                  }}
                  className="max-w-xs flex-1"
                />
                <span className="tabular-nums font-semibold">{shown.week}</span>
                {reviewing ? (
                  <button type="button" onClick={() => setReviewWeek(null)} className="rounded-lg bg-slate-900 px-2.5 py-1 text-xs font-semibold text-white">
                    Return to week {state.week}
                  </button>
                ) : <span className="text-slate-400">now</span>}
              </label>
            ) : null}
            <span className="w-full text-[11px] text-slate-500">The clock stops by itself on a scan that shows progression, and whenever toxicity forces a break.</span>
          </div>
        </section>
      </div>

      <div className="flex flex-wrap items-stretch gap-3.5">
        {charts.map((chart) => (
          <section key={chart.id} className="flex min-w-[320px] flex-1 flex-col rounded-2xl bg-white p-3.5 shadow-sm ring-1 ring-slate-200">
            {chartHeader(chart, false)}
            {chart.body}
          </section>
        ))}

        {usedGroundTruth || finished ? null : (
        <section className="flex min-w-[320px] flex-1 flex-col gap-2 rounded-2xl border border-dashed border-slate-300 bg-slate-50 p-3.5">
          <h4 className="text-[15px] font-bold text-slate-500">Clone history</h4>
          <p className="text-xs text-slate-500">
            Which subclone is taking the body over, week by week. No scan or blood test shows this, so it is part of the
            ground-truth view: revealing it marks the game assisted, and it stays available for the rest of the game.
          </p>
          <button
            type="button"
            onClick={() => { setGroundTruth(true); setUsedGroundTruth(true); }}
            className="self-start rounded-lg border border-slate-300 bg-white px-3 py-1.5 text-xs font-semibold text-slate-700 hover:border-slate-900 hover:text-slate-900"
          >
            Reveal it and mark this game assisted
          </button>
        </section>
        )}
      </div>

      {/* The expanded chart opens over the page rather than reflowing the row, so expanding one chart
          never changes the size of the other two. Backdrop click and Escape both close it. */}
      {expandedChart ? (
        <div
          className="fixed inset-0 z-50 flex items-center justify-center bg-slate-900/60 p-4"
          role="dialog"
          aria-modal="true"
          aria-label={`${expandedChart.title}, expanded`}
          onClick={() => setExpanded(null)}
        >
          <div
            className="max-h-[90vh] w-full max-w-6xl overflow-y-auto rounded-2xl bg-white p-5 shadow-2xl"
            onClick={(event) => event.stopPropagation()}
          >
            {chartHeader(expandedChart, true)}
            {expandedChart.body}
          </div>
        </div>
      ) : null}

      <section className="rounded-2xl bg-white p-3.5 text-[13px] text-slate-700 shadow-sm ring-1 ring-slate-200">
        <strong className="mr-3">Events</strong>
        {shown.events.length
          ? <span className="inline-flex flex-wrap gap-x-5 gap-y-1">{shown.events.slice(-8).map((event, index) => <span key={index} className={event.kind === 'bad' ? 'text-rose-700' : event.kind === 'good' ? 'text-emerald-700' : ''}>Wk {event.week}: {event.text}</span>)}</span>
          : <span className="text-slate-500">Nothing yet. Pick a treatment and advance.</span>}
      </section>

      <section className="rounded-2xl bg-slate-50 p-3.5 text-xs text-slate-600 ring-1 ring-slate-200">
        <strong className="text-slate-800">What came from the record, and what did not</strong>
        <ul className="mt-1 list-disc space-y-0.5 pl-5">
          {scenario.provenance.map((line) => <li key={line}>{line}</li>)}
          <li>Week 0 is today. Nothing the game simulates lands on the record&rsquo;s own timeline.</li>
          <li>RECIST target lesions this scan: {targets.map((lesion) => lesion.label).join(', ') || 'none'}.</li>
        </ul>
      </section>

      {finished ? (
        <section className={`rounded-2xl p-5 text-white ${died ? 'bg-rose-900' : 'bg-slate-900'}`}>
          <h4 className="text-lg font-bold">
            {died ? `${DEATH_TITLE[state.deathCause ?? 'disease']} at week ${state.week}` : 'Five years played'}
          </h4>
          <p className="mt-1 text-sm text-slate-200">
            {state.weeksOfControl} weeks of disease control across {state.line} {state.line === 1 ? 'line' : 'lines'} of therapy, peak toxicity {Math.round(state.peakToxicity)}%.
            {usedGroundTruth ? ' Marked assisted: the ground-truth view was used.' : ''}
          </p>
          <p className="mt-1 text-sm text-slate-300">
            {died
              ? DEATH_LESSON[state.deathCause ?? 'disease']
              : 'The clone history above shows what drove each failure. Resistance was there before the drug was: treatment picked it out, it did not create it.'}
          </p>
        </section>
      ) : null}
    </div>
  );
}

'use client';

import { useMemo, useState } from 'react';
import { Activity, Dna, LucideIcon, Microscope, Pill } from 'lucide-react';
import MutationHunter from './MutationHunter';
import TargetMatch from './TargetMatch';
import CloneControl from './CloneControl';
import TumorBoardChallenge from './TumorBoardChallenge';
import { buildScenario } from './tumorBoardScenario';
import { classifyClinicalRecord } from '@/lib/caseSummary';
import type { ClinicalState } from '@/lib/useClinicalRecord';
import type { CrosswalkRow } from '@/cancerFilter/tumorTypeCrosswalk';

type GameId = 'mutation-hunter' | 'target-match' | 'clone-control' | 'tumor-board';

const GAMES: { id: GameId; title: string; tagline: string; icon: LucideIcon; accent: string }[] = [
  { id: 'mutation-hunter', title: 'Mutation Hunter', tagline: 'Spot the variant and name its effect on the protein', icon: Dna, accent: 'from-sky-500 to-cyan-400' },
  { id: 'target-match', title: 'Target Match', tagline: 'A memory game pairing alterations with targeted therapies', icon: Pill, accent: 'from-violet-500 to-fuchsia-400' },
  { id: 'clone-control', title: 'Clone Control', tagline: 'Outwit tumor evolution: dose drugs before resistance takes over', icon: Microscope, accent: 'from-rose-500 to-amber-400' },
  { id: 'tumor-board', title: 'Tumor Board Challenge', tagline: 'Five years of the selected patient\u2019s metastatic disease, a week at a time', icon: Activity, accent: 'from-emerald-500 to-teal-400' },
];

interface GamesViewProps {
  // Tumor Board Challenge builds its board from the selected patient; the other three ignore these
  subjectId: string;
  clinicalState: ClinicalState;
  crosswalk: CrosswalkRow[];
  // False while the Games tab is hidden: the tab stays mounted, so a running clock must stop
  active: boolean;
}

// Three games are a break between cases and ignore the selected patient; Tumor Board Challenge is
// built from it, so it needs the record.
export default function GamesView({ subjectId, clinicalState, crosswalk, active }: GamesViewProps) {
  const [game, setGame] = useState<GameId>('mutation-hunter');

  const scenario = useMemo(() => {
    if (clinicalState.status !== 'loaded') return null;
    return buildScenario(classifyClinicalRecord(clinicalState.record, crosswalk), subjectId, crosswalk);
  }, [clinicalState, crosswalk, subjectId]);

  return (
    <div className="space-y-5">
      <div className="grid gap-3 sm:grid-cols-2 lg:grid-cols-4">
        {GAMES.map(({ id, title, tagline, icon: Icon, accent }) => {
          const isActive = game === id;
          return (
            <button
              key={id}
              type="button"
              onClick={() => setGame(id)}
              aria-pressed={isActive}
              className={`flex items-start gap-3 rounded-2xl bg-white p-4 text-left shadow-sm transition-all ${isActive ? 'ring-2 ring-slate-900' : 'ring-1 ring-slate-200 hover:ring-slate-400'}`}
            >
              <span className={`flex h-10 w-10 shrink-0 items-center justify-center rounded-xl bg-gradient-to-br text-white ${accent}`}>
                <Icon size={20} aria-hidden="true" />
              </span>
              <span>
                <span className="block font-semibold text-slate-900">{title}</span>
                <span className="block text-xs leading-5 text-slate-500">{tagline}</span>
              </span>
            </button>
          );
        })}
      </div>

      <section className="rounded-2xl bg-white p-5 shadow-sm ring-1 ring-slate-200">
        <h2 className="mb-4 text-lg font-bold text-slate-900">{GAMES.find((g) => g.id === game)?.title}</h2>
        {game === 'mutation-hunter' && <MutationHunter />}
        {game === 'target-match' && <TargetMatch />}
        {game === 'clone-control' && <CloneControl />}
        {game === 'tumor-board' && (
          scenario === null
            ? <p className="text-sm text-slate-500">Pick a patient with a clinical record to play this one. It builds the board from that patient&rsquo;s cancer, metastases and prior treatment.</p>
            : 'playable' in scenario
              ? <p className="text-sm text-slate-500">{scenario.reason}</p>
              : <TumorBoardChallenge scenario={scenario} active={active} />
        )}
      </section>

      <p className="text-center text-xs text-slate-400">For fun and learning only — not clinical guidance.</p>
    </div>
  );
}

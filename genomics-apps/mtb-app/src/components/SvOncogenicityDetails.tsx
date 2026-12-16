import Image from 'next/image';
import {
    FhirObservation,
    getConceptDisplayText,
    getConceptNarrativeText,
    getGaugeImagePath,
    getObservationCaveat,
    getPredictionTumorType,
    getPredictorVersionLabel,
    getSubmittedVariant,
    getSvGaugeKind,
    getSvGenomeBuild,
    getSvGene,
    getSvRuleOutcomes,
    OncogenicityPredictionResult,
} from '@/types/oncogenicity';

interface SvOncogenicityDetailsProps {
    result: OncogenicityPredictionResult;
    onClose: () => void;
}

const LABEL = 'text-xs font-semibold uppercase tracking-wide text-gray-500';
const LINK = 'font-medium text-blue-700 underline decoration-blue-300 underline-offset-2 hover:text-blue-800';

function criterionText(met: boolean | undefined) {
    if (met === undefined) {
        return 'Not enough information';
    }
    return met ? 'Met' : 'Not met';
}

// A card in the simple-variant modal's evidence-line layout: two short fields, then the details
function EvidenceCard({ title, titleLabel, value, valueLabel, details }: { title: string; titleLabel: string; value: string; valueLabel: string; details?: string }) {
    return (
        <div className="rounded-xl border border-gray-200 bg-white p-4 shadow-sm">
            <dl className="grid gap-3 sm:grid-cols-2">
                <div>
                    <dt className={LABEL}>{titleLabel}</dt>
                    <dd className="mt-1 text-sm text-gray-900">{title}</dd>
                </div>
                <div>
                    <dt className={LABEL}>{valueLabel}</dt>
                    <dd className="mt-1 text-sm font-semibold text-gray-900">{value}</dd>
                </div>
                <div className="sm:col-span-2">
                    <dt className={LABEL}>Details</dt>
                    <dd className="mt-1 text-sm text-gray-900 whitespace-normal break-words">{details ?? 'Unavailable'}</dd>
                </div>
            </dl>
        </div>
    );
}

// One gene: a card per rule tested; a gene no rule applies to (e.g. not a cancer gene) gets one card with the reason
function geneCards(observation: FhirObservation) {
    const rules = getSvRuleOutcomes(observation);
    if (rules.length === 0) {
        return [(
            <EvidenceCard
                key="reason"
                titleLabel="Evidence line"
                title="Rules tested"
                valueLabel="Criterion satisfied"
                value="None apply"
                details={getConceptNarrativeText(observation.interpretation)}
            />
        )];
    }
    return rules.map((rule) => (
        <EvidenceCard
            key={rule.rule}
            titleLabel="Evidence line"
            title={rule.rule}
            valueLabel="Criterion satisfied"
            value={criterionText(rule.met)}
            details={rule.explanation}
        />
    ));
}

/**
 * A structural variant's oncogenicity prediction, laid out like the simple-variant modal: the two-color gauge (the
 * needle on orange for Possibly oncogenic, on yellow for VUS) with the gene, overall prediction, submitted VCF row and
 * tumor type; then each rule tested as an evidence line. After a range search, one card per gene instead.
 */
export default function SvOncogenicityDetails({ result, onClose }: SvOncogenicityDetailsProps) {
    const observations = result.svObservations ?? (result.observation ? [result.observation] : []);
    const first = observations[0];
    const tumorType = getPredictionTumorType(first);
    const genomeBuild = getSvGenomeBuild(first);
    const caveat = getObservationCaveat(first);
    const isSingleGene = observations.length === 1;

    return (
        <div className="fixed inset-0 z-50 flex items-center justify-center bg-black/45 px-4 py-8" onClick={onClose}>
            <div
                role="dialog"
                aria-modal="true"
                aria-labelledby="sv-oncogenicity-modal-title"
                className="max-h-[85vh] w-full max-w-4xl overflow-y-auto rounded-2xl bg-white p-6 shadow-2xl"
                onClick={(event) => event.stopPropagation()}
            >
                <div className="mb-6 flex items-start justify-between gap-4">
                    <div>
                        <h2 id="sv-oncogenicity-modal-title" className="text-2xl font-bold text-gray-900">
                            Oncogenicity Prediction
                        </h2>
                        <p className="mt-2 text-sm text-gray-600">
                            Review the overall prediction, evidence lines, and supporting caveats for this variant.
                        </p>
                        <p className="mt-2 text-sm text-gray-600">
                            No published standard for predicting the oncogenicity of structural variants exists; these rules build on{' '}
                            <a href="https://pubmed.ncbi.nlm.nih.gov/35101336/" target="_blank" rel="noreferrer" className={LINK}>
                                Horak et al. 2022
                            </a>
                            {' '}and the{' '}
                            <a href="https://www.cancergenomeinterpreter.org/2021/genes" target="_blank" rel="noreferrer" className={LINK}>
                                Cancer Genome Interpreter catalog of cancer genes
                            </a>
                            {' '}and are not validated, implemented using{' '}
                            <a href="https://github.com/rhdolin/oncogenicity-predictor" target="_blank" rel="noreferrer" className={LINK}>
                                OncogenicityPredictor {getPredictorVersionLabel(first)}
                            </a>
                            .
                        </p>
                    </div>
                    <button
                        type="button"
                        onClick={onClose}
                        className="rounded-md border border-gray-300 px-3 py-1.5 text-sm font-medium text-gray-700 transition-colors hover:bg-gray-50 focus:outline-none focus:ring-2 focus:ring-blue-300 focus:ring-offset-2"
                    >
                        Close
                    </button>
                </div>

                <div className="mb-6 flex flex-wrap items-start gap-6 rounded-xl border border-gray-200 bg-gray-50 p-4">
                    <div className="rounded-2xl bg-white p-3 shadow-sm ring-1 ring-slate-200">
                        <Image
                            src={getGaugeImagePath(getSvGaugeKind(first))}
                            alt="Oncogenicity prediction gauge"
                            width={216}
                            height={122}
                            className="h-auto w-52"
                        />
                    </div>
                    <dl className="grid min-w-0 flex-1 gap-3 sm:grid-cols-2">
                        <div>
                            <dt className={LABEL}>{isSingleGene ? 'Gene' : 'Possibly oncogenic genes'}</dt>
                            <dd className="mt-1 text-xl font-bold text-gray-900">
                                {isSingleGene ? getSvGene(first).symbol ?? 'Unknown' : result.svGenes?.join(', ') || 'None'}
                            </dd>
                        </div>
                        <div>
                            <dt className={LABEL}>Overall prediction</dt>
                            <dd className="mt-1 text-lg font-semibold text-gray-900">
                                {getConceptDisplayText(first?.interpretation) ?? 'Unavailable'}
                            </dd>
                        </div>
                        <div className="sm:col-span-2">
                            <dt className={LABEL}>Submitted Variant</dt>
                            <dd className="mt-1 break-all font-mono text-sm text-gray-700">{getSubmittedVariant(first) ?? result.variant}</dd>
                        </div>
                        {genomeBuild && (
                            <div className="sm:col-span-2">
                                <dt className={LABEL}>Genome build</dt>
                                <dd className="mt-1 text-sm text-gray-700">{genomeBuild}</dd>
                            </div>
                        )}
                        {tumorType && (
                            <div className="sm:col-span-2">
                                <dt className={LABEL}>Tumor type</dt>
                                <dd className="mt-1 text-sm text-gray-700">{tumorType}</dd>
                            </div>
                        )}
                    </dl>
                </div>

                {result.incomplete && (
                    <section className="mb-6 rounded-xl border border-amber-200 bg-amber-50 p-4">
                        <h3 className="text-sm font-semibold uppercase tracking-wide text-amber-900">Incomplete</h3>
                        <p className="mt-2 text-sm text-amber-900">
                            VEP was unavailable, so a loss of function may be missed. It isn&apos;t kept; use Retry under the gauge in the table to compute it again.
                        </p>
                    </section>
                )}

                <section className="mb-6">
                    <h3 className="text-lg font-semibold text-gray-900">Evidence contributing to prediction</h3>
                    <div className="mt-3 space-y-3">
                        {isSingleGene
                            ? first && geneCards(first)
                            : observations.map((observation, index) => (
                                <EvidenceCard
                                    key={`${getSvGene(observation).symbol ?? 'gene'}-${index}`}
                                    titleLabel="Gene"
                                    title={getSvGene(observation).symbol ?? 'Unknown gene'}
                                    valueLabel="Prediction"
                                    value={getConceptDisplayText(observation.interpretation) ?? 'Unavailable'}
                                    details={getConceptNarrativeText(observation.interpretation)}
                                />
                            ))}
                    </div>
                </section>

                {caveat && (
                    <section className="mb-6 rounded-xl border border-amber-200 bg-amber-50 p-4">
                        <h3 className="text-sm font-semibold uppercase tracking-wide text-amber-900">Caveat</h3>
                        <p className="mt-2 whitespace-pre-wrap break-words text-sm text-amber-900">{caveat}</p>
                    </section>
                )}
            </div>
        </div>
    );
}

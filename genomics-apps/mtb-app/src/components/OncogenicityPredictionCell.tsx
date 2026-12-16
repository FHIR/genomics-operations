import Image from 'next/image';
import { Variant } from '@/types/variants';
import {
    getGaugeImagePath,
    getSvClassification,
    getSvGaugeKind,
    SV_CLASS_POSSIBLY_ONCOGENIC,
    ONCOGENICITY_RETRY_DELAYS_MS,
    ONCOGENICITY_SLOW_REQUEST_MS,
    OncogenicityPredictionResult,
} from '@/types/oncogenicity';
import { useHasElapsed } from '@/lib/useHasElapsed';
import { isGeneSearchTerm } from '@/services/variantService';

interface OncogenicityPredictionCellProps {
    variant: Variant;
    result?: OncogenicityPredictionResult;
    onComputePrediction: (variant: Variant) => void;
    onOpenDetails: (variant: Variant) => void;
}

export default function OncogenicityPredictionCell({
    variant,
    result,
    onComputePrediction,
    onOpenDetails,
}: OncogenicityPredictionCellProps) {
    const isSlow = useHasElapsed(
        result?.status === 'loading' ? result.startedAt : undefined,
        ONCOGENICITY_SLOW_REQUEST_MS,
    );

    // A reported variant the genomics server doesn't have can't be predicted there
    if (variant.isReportOnly) {
        return <span className="text-gray-400">—</span>;
    }

    if (!result) {
        return (
            <button
                type="button"
                onClick={() => onComputePrediction(variant)}
                className="rounded-md border border-blue-700 bg-blue-600 px-3 py-2 text-xs font-semibold text-white shadow-[0_2px_0_0_rgb(29_78_216)] transition-[transform,box-shadow,background-color] hover:bg-blue-700 hover:shadow-[0_1px_0_0_rgb(30_64_175)] active:translate-y-px active:shadow-none focus:outline-none focus:ring-2 focus:ring-blue-300 focus:ring-offset-2"
            >
                Compute prediction
            </button>
        );
    }

    if (result.status === 'loading') {
        const loadingMessage = result.retryAttempt
            ? `Annotation failed, retrying (${result.retryAttempt} of ${ONCOGENICITY_RETRY_DELAYS_MS.length})...`
            : isSlow
                ? 'Waking up prediction server, this can take up to a minute...'
                : 'Computing...';

        return (
            <div className="flex items-start gap-2 text-xs font-medium text-blue-700">
                <span className="h-4 w-4 flex-shrink-0 animate-spin rounded-full border-2 border-blue-200 border-t-blue-600" />
                <span className="whitespace-normal break-words">{loadingMessage}</span>
            </div>
        );
    }

    if (result.status === 'error') {
        return (
            <div className="flex flex-col items-start gap-2">
                <span
                    className="cursor-help text-xs font-semibold text-red-700"
                    title={result.errorMessage}
                >
                    Prediction failed
                </span>
                <button
                    type="button"
                    onClick={() => onComputePrediction(variant)}
                    className="rounded-md border border-gray-300 bg-white px-3 py-1.5 text-xs font-semibold text-gray-700 transition-colors hover:bg-gray-50 focus:outline-none focus:ring-2 focus:ring-blue-300 focus:ring-offset-2"
                >
                    Retry
                </button>
            </div>
        );
    }

    if (result.status === 'unavailable') {
        return (
            <div className="text-xs leading-5 text-gray-500 whitespace-normal break-words">
                Not assessable: {result.errorMessage}
            </div>
        );
    }

    // A structural variant's prediction is a classification, not a score: a two-color gauge (yellow left half, orange
    // right half) with the needle on orange for Possibly oncogenic, on yellow for VUS.
    // A range search names the possibly oncogenic genes under it.
    if (result.kind === 'structural') {
        const isPossiblyOncogenic = getSvClassification(result.observation) === SV_CLASS_POSSIBLY_ONCOGENIC;
        const showGenes = !isGeneSearchTerm(variant.range) && Boolean(result.svGenes?.length);
        const badge = (
            <button
                type="button"
                onClick={() => onOpenDetails(variant)}
                className="flex flex-col items-start gap-2 rounded-lg bg-white p-2 shadow-sm ring-1 ring-slate-200 transition-shadow hover:shadow-md focus:outline-none focus:ring-2 focus:ring-blue-300 focus:ring-offset-2"
            >
                <Image
                    src={getGaugeImagePath(getSvGaugeKind(result.observation))}
                    alt={`Oncogenicity prediction gauge: ${isPossiblyOncogenic ? 'Possibly oncogenic' : 'VUS'}`}
                    width={128}
                    height={72}
                    className="h-auto w-32"
                />
                {showGenes && (
                    <span className="max-w-32 text-left text-[11px] text-gray-600 whitespace-normal break-words">{result.svGenes?.join(', ')}</span>
                )}
            </button>
        );
        if (!result.incomplete) {
            return badge;
        }
        // VEP was unavailable, so a loss of function may be missed; offer to compute it again
        return (
            <div className="flex flex-col items-start gap-2">
                {badge}
                <div className="flex items-center gap-2">
                    <span
                        className="cursor-help text-xs font-semibold text-amber-700"
                        title="VEP was unavailable, so only coordinate checks were made; a loss of function may be missed"
                    >
                        Incomplete
                    </span>
                    <button
                        type="button"
                        onClick={() => onComputePrediction(variant)}
                        className="rounded-md border border-gray-300 bg-white px-2 py-1 text-xs font-semibold text-gray-700 transition-colors hover:bg-gray-50 focus:outline-none focus:ring-2 focus:ring-blue-300 focus:ring-offset-2"
                    >
                        Retry
                    </button>
                </div>
            </div>
        );
    }

    const gauge = (
        <button
            type="button"
            onClick={() => onOpenDetails(variant)}
            className="flex flex-col items-start gap-2 rounded-lg bg-white p-2 shadow-sm ring-1 ring-slate-200 transition-shadow hover:shadow-md focus:outline-none focus:ring-2 focus:ring-blue-300 focus:ring-offset-2"
        >
            <Image
                src={getGaugeImagePath(result.gauge)}
                alt="Oncogenicity prediction gauge"
                width={128}
                height={72}
                className="h-auto w-32"
            />
        </button>
    );

    if (!result.incomplete) {
        return gauge;
    }

    // Some evidence couldn't be retrieved, so the score may be too low; offer to compute it again
    return (
        <div className="flex flex-col items-start gap-2">
            {gauge}
            <div className="flex items-center gap-2">
                <span
                    className="cursor-help text-xs font-semibold text-amber-700"
                    title="Some evidence couldn't be retrieved, so the score may be too low"
                >
                    Incomplete
                </span>
                <button
                    type="button"
                    onClick={() => onComputePrediction(variant)}
                    className="rounded-md border border-gray-300 bg-white px-2 py-1 text-xs font-semibold text-gray-700 transition-colors hover:bg-gray-50 focus:outline-none focus:ring-2 focus:ring-blue-300 focus:ring-offset-2"
                >
                    Retry
                </button>
            </div>
        </div>
    );
}

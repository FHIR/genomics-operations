import { Variant } from '@/types/variants';
import {
    FhirObservation,
    getSvClassification,
    getSvGene,
    getSvRuleOutcomes,
    isPredictionOutOfDate,
    runWithRetries,
    SV_CLASS_POSSIBLY_ONCOGENIC,
} from '@/types/oncogenicity';
import { getGeneHgncId, isGeneSearchTerm } from '@/services/variantService';
import {
    getReleasedPredictorVersion,
    lookupStoredSvGenePrediction,
    lookupStoredSvPredictions,
    PredictionStore,
    saveSvPredictions,
} from '@/services/oncogenicityStore';
import { buildSvVcfRow } from './svVcfRow';

export type SvPredictionOutcome =
    | { status: 'ready'; observations: FhirObservation[]; genes: string[]; incomplete: boolean }
    | { status: 'unavailable'; reason: string };

// An error the predictor gives that a retry won't fix: the row refused (400), or the genes not found (502)
class SvPredictionError extends Error {
    constructor(message: string, readonly retryable: boolean) {
        super(message);
    }
}

// A prediction made while VEP was unavailable (the predictor then says so in a rule's explanation): a loss of
// function VEP would have found may be missed. Retried, and if still incomplete, shown flagged and not stored.
class IncompleteSvPredictionError extends Error {
    constructor(readonly shown: FhirObservation[]) {
        super('VEP was unavailable, so only coordinate checks were made');
    }
}

const madeWithoutVep = (observations: FhirObservation[]) => observations.some((observation) =>
    getSvRuleOutcomes(observation).some((rule) => rule.explanation?.includes('VEP was unavailable')));

async function requestBundle(build: string, vcf: string, tumorType?: string): Promise<FhirObservation[]> {
    const response = await fetch('/api/oncogenicity/predict-sv', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ build, vcf, tumorType }),
    });
    const payload = await response.json().catch(() => ({})) as { bundle?: { entry?: { resource?: FhirObservation }[] }; error?: string };
    if (response.status === 502) {
        throw new SvPredictionError(`The genomics server couldn't find the genes for this variant. ${payload.error ?? ''}`.trim(), false);
    }
    if (!response.ok) {
        throw new SvPredictionError(payload.error ?? `Prediction request failed (${response.status})`, response.status !== 400);
    }
    return (payload.bundle?.entry ?? []).map((entry) => entry.resource).filter((resource): resource is FhirObservation => Boolean(resource));
}

// Possibly oncogenic genes first, so the cell and the details lead with them
function sortForDisplay(observations: FhirObservation[]) {
    return [...observations].sort((left, right) =>
        Number(getSvClassification(right) === SV_CLASS_POSSIBLY_ONCOGENIC) - Number(getSvClassification(left) === SV_CLASS_POSSIBLY_ONCOGENIC));
}

function toOutcome(shown: FhirObservation[], isGeneSearch: boolean, searchTerm: string, incomplete: boolean): SvPredictionOutcome {
    if (shown.length === 0) {
        // e.g. an inversion's prediction covers only genes near a breakpoint
        return {
            status: 'unavailable',
            reason: isGeneSearch
                ? `The predictor didn't assess ${searchTerm} for this variant.`
                : 'The variant reaches no gene the predictor could assess.',
        };
    }
    const genes = isGeneSearch
        ? [getSvGene(shown[0]).symbol ?? searchTerm]
        : shown.filter((observation) => getSvClassification(observation) === SV_CLASS_POSSIBLY_ONCOGENIC).map((observation) => getSvGene(observation).symbol ?? '?');
    return { status: 'ready', observations: shown, genes, incomplete };
}

/**
 * Predicts a structural variant's oncogenicity. A gene search shows the searched gene's prediction; a range search
 * shows every gene the variant reaches, naming the possibly oncogenic ones.
 *
 * With a store (a patient with a clinical record), what is shown is stored, as for simple variants, and reused unless
 * a newer predictor version has been released since. The predictor's predictions for genes not shown aren't stored.
 */
export async function predictSvOncogenicity(
    variant: Variant,
    tumorType: string | undefined,
    store: PredictionStore | null,
    onRetry: (retryAttempt: number, error: unknown) => void,
): Promise<SvPredictionOutcome> {
    const vcfRow = buildSvVcfRow(variant.structural);
    if (!vcfRow.ok) {
        return { status: 'unavailable', reason: vcfRow.reason };
    }
    const key = { build: vcfRow.build, row: vcfRow.row, tumorType };
    const isGeneSearch = isGeneSearchTerm(variant.range);
    const searchedGene = isGeneSearch
        ? { symbol: variant.range.toUpperCase(), hgncId: await getGeneHgncId(variant.range).catch(() => undefined) }
        : undefined;

    // What the clinician is shown: the searched gene's prediction, or every gene's after a range search
    const selectShown = (observations: FhirObservation[]) => {
        if (!searchedGene) {
            return sortForDisplay(observations);
        }
        const observation = observations.find((candidate) => {
            const gene = getSvGene(candidate);
            return (searchedGene.hgncId && gene.hgncId === searchedGene.hgncId) || gene.symbol?.toUpperCase() === searchedGene.symbol;
        });
        return observation ? [observation] : [];
    };

    if (store) {
        const [stored, releasedVersion] = await Promise.all([
            searchedGene
                ? lookupStoredSvGenePrediction(store, key, searchedGene).then((observation) => observation ? [observation] : null)
                : lookupStoredSvPredictions(store, key),
            getReleasedPredictorVersion(),
        ]);
        if (stored && !(releasedVersion && isPredictionOutOfDate(stored[0], releasedVersion))) {
            return toOutcome(searchedGene ? stored : sortForDisplay(stored), isGeneSearch, variant.range, false);
        }
    }

    try {
        const shown = await runWithRetries(
            async () => {
                const selected = selectShown(await requestBundle(vcfRow.build, vcfRow.row, tumorType));
                if (madeWithoutVep(selected)) {
                    throw new IncompleteSvPredictionError(selected);
                }
                return selected;
            },
            onRetry,
            (error) => !(error instanceof SvPredictionError) || error.retryable,
        );
        // Only a complete prediction is stored; it doesn't wait on the save
        if (store && shown.length > 0) {
            void saveSvPredictions(store, key, shown, searchedGene ? 'gene' : 'range');
        }
        return toOutcome(shown, isGeneSearch, variant.range, false);
    } catch (error) {
        if (error instanceof IncompleteSvPredictionError) {
            return toOutcome(error.shown, isGeneSearch, variant.range, true);
        }
        throw error;
    }
}

export type FhirCoding = {
    system?: string;
    display?: string;
    text?: string;
    code?: string;
};

export type FhirCodeableConcept = {
    coding?: FhirCoding[];
    text?: string;
};

export type FhirAnnotation = {
    text?: string;
};

export type FhirObservationComponent = {
    code?: FhirCodeableConcept;
    valueInteger?: number;
    valueBoolean?: boolean;
    valueCodeableConcept?: FhirCodeableConcept;
    interpretation?: FhirCodeableConcept | FhirCodeableConcept[];
    dataAbsentReason?: FhirCodeableConcept;
};

export type FhirExtension = {
    url: string;
    valueString?: string;
};

export type FhirObservation = {
    resourceType?: string;
    id?: string;
    code?: FhirCodeableConcept;
    method?: {
        coding?: (FhirCoding & { version?: string })[];
        text?: string;
    };
    subject?: { reference?: string };
    extension?: FhirExtension[];
    valueInteger?: number;
    interpretation?: FhirCodeableConcept | FhirCodeableConcept[];
    note?: FhirAnnotation[];
    component?: FhirObservationComponent[];
    issued?: string;
    dataAbsentReason?: FhirCodeableConcept;
};

export type OncogenicityGaugeKind =
    | 'dark-green'
    | 'light-green'
    | 'yellow'
    | 'orange'
    | 'red'
    | 'undetermined'
    // A structural variant's two-color gauge (yellow left half, orange right half), needle on yellow or on orange
    | 'sv-vus'
    | 'sv-possibly-oncogenic';

export type OncogenicityEvidenceStatus = 'idle' | 'loading' | 'ready' | 'error';

export interface OncogenicityPredictionResult {
    key: string;
    variant: string;
    // 'unavailable': a structural variant the predictor can't take or didn't assess (reason in errorMessage)
    status: 'loading' | 'ready' | 'error' | 'unavailable';
    kind?: 'simple' | 'structural'; // absent means simple
    // A structural variant's Observations for the searched gene (one), or for every gene a range search reaches
    svObservations?: FhirObservation[];
    svGenes?: string[]; // The genes named in the cell: the searched gene, or a range search's possibly oncogenic ones
    startedAt?: number; // When the current prediction request began (ms since epoch)
    retryAttempt?: number; // Automatic retry in progress (1-based); undefined on the first try
    gauge: OncogenicityGaugeKind;
    score?: number;
    interpretation?: string;
    observation?: FhirObservation;
    // Some evidence couldn't be retrieved (a component with data-absent reason "error"), so the score may be too low
    incomplete?: boolean;
    errorMessage?: string;
    evidenceStatus: OncogenicityEvidenceStatus;
    evidenceStartedAt?: number;
    evidenceRetryAttempt?: number;
    evidenceJson?: unknown;
    evidenceError?: string;
}

// Wait before each automatic retry; the array length is the number of retries. One: the predictor already retries
// VEP and the genomics server itself, and each retry here can take as long as the first attempt.
export const ONCOGENICITY_RETRY_DELAYS_MS = [2000];

// After this long, a pending request is shown as slow: a first VEP annotation or a cold start of the predictor server
export const ONCOGENICITY_SLOW_REQUEST_MS = 8000;

export async function runWithRetries<T>(
    attempt: () => Promise<T>,
    onRetry: (retryAttempt: number, error: unknown) => void,
    shouldRetry: (error: unknown) => boolean = () => true,
): Promise<T> {
    for (let retryIndex = 0; ; retryIndex += 1) {
        try {
            return await attempt();
        } catch (error) {
            if (retryIndex >= ONCOGENICITY_RETRY_DELAYS_MS.length || !shouldRetry(error)) {
                throw error;
            }

            onRetry(retryIndex + 1, error);
            await new Promise((resolve) => setTimeout(resolve, ONCOGENICITY_RETRY_DELAYS_MS[retryIndex]));
        }
    }
}

function getFirstConcept(concept?: FhirCodeableConcept | FhirCodeableConcept[]): FhirCodeableConcept | undefined {
    if (!concept) {
        return undefined;
    }

    return Array.isArray(concept) ? concept[0] : concept;
}

export function getConceptDisplayText(concept?: FhirCodeableConcept | FhirCodeableConcept[]) {
    const resolvedConcept = getFirstConcept(concept);
    if (!resolvedConcept) {
        return undefined;
    }

    const firstCoding = resolvedConcept.coding?.[0];
    return firstCoding?.display || firstCoding?.text || resolvedConcept.text;
}

export function getConceptNarrativeText(concept?: FhirCodeableConcept | FhirCodeableConcept[]) {
    const resolvedConcept = getFirstConcept(concept);
    if (!resolvedConcept) {
        return undefined;
    }

    const firstCoding = resolvedConcept.coding?.[0];
    return resolvedConcept.text || firstCoding?.text || firstCoding?.display;
}

// The code the predictor puts on every prediction Observation; it's how stored predictions are recognized
export const ONCOGENICITY_PREDICTION_CODE_SYSTEM = 'https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes';
export const ONCOGENICITY_PREDICTION_CODE = 'oncogenicity-prediction';

export function isOncogenicityPredictionObservation(resource: { resourceType?: string; code?: FhirCodeableConcept }) {
    return resource.resourceType === 'Observation'
        && (resource.code?.coding ?? []).some((coding) => coding.system === ONCOGENICITY_PREDICTION_CODE_SYSTEM && coding.code === ONCOGENICITY_PREDICTION_CODE);
}

// A structural variant's prediction: code sv-oncogenicity-prediction; the classification (possibly-oncogenic or vus)
// in interpretation[0].coding, the reason in interpretation[0].text; the gene in the gene-studied component
// (LOINC 48018-6, HGNC ID as the code, symbol as the display); one component per rule tested
export const SV_ONCOGENICITY_PREDICTION_CODE = 'sv-oncogenicity-prediction';
export const SV_CLASS_POSSIBLY_ONCOGENIC = 'possibly-oncogenic';
const GENE_STUDIED_CODE = '48018-6';
const SV_RULE_CODES = new Set(['tsg-loss-of-function', 'oncogene-amplification']);

export function isSvOncogenicityPredictionObservation(resource: { resourceType?: string; code?: FhirCodeableConcept }) {
    return resource.resourceType === 'Observation'
        && (resource.code?.coding ?? []).some((coding) => coding.system === ONCOGENICITY_PREDICTION_CODE_SYSTEM && coding.code === SV_ONCOGENICITY_PREDICTION_CODE);
}

/**
 * An oncogenicity prediction the app stores (simple or structural variant); not part of the clinical record
 */
export function isStoredOncogenicityResource(resource: { resourceType?: string; code?: FhirCodeableConcept }) {
    return isOncogenicityPredictionObservation(resource) || isSvOncogenicityPredictionObservation(resource);
}

export function getSvClassification(observation?: FhirObservation) {
    return getFirstConcept(observation?.interpretation)?.coding?.[0]?.code;
}

// A structural variant's gauge: the needle on orange for Possibly oncogenic, on yellow for VUS
export function getSvGaugeKind(observation?: FhirObservation): OncogenicityGaugeKind {
    return getSvClassification(observation) === SV_CLASS_POSSIBLY_ONCOGENIC ? 'sv-possibly-oncogenic' : 'sv-vus';
}

export function getSvGene(observation?: FhirObservation): { symbol?: string; hgncId?: string } {
    const value = observation?.component?.find((component) => component.code?.coding?.some((coding) => coding.code === GENE_STUDIED_CODE))?.valueCodeableConcept;
    return { symbol: value?.coding?.[0]?.display ?? value?.text, hgncId: value?.coding?.[0]?.code };
}

// Each rule the predictor tested: met (true), not met (false) or not enough information (undefined), and why
export function getSvRuleOutcomes(observation?: FhirObservation) {
    return (observation?.component ?? [])
        .filter((component) => component.code?.coding?.some((coding) => SV_RULE_CODES.has(coding.code ?? '')))
        .map((component) => ({
            rule: component.code?.text ?? component.code?.coding?.[0]?.display ?? 'Rule',
            met: component.dataAbsentReason ? undefined : component.valueBoolean,
            explanation: component.dataAbsentReason?.text ?? getConceptNarrativeText(component.interpretation),
        }));
}

export const SUBMITTED_VARIANT_EXTENSION_URL = 'https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant';

// The variant or row the predictor was given, as it echoes it back
export function getSubmittedVariant(observation?: FhirObservation) {
    return observation?.extension?.find((extension) => extension.url === SUBMITTED_VARIANT_EXTENSION_URL)?.valueString;
}

// The genome build of a structural-variant prediction: its LOINC 62374-4 (Human reference sequence assembly
// version) component, e.g. GRCh37
const ASSEMBLY_BUILD_BY_ANSWER: Record<string, string> = { 'LA14029-5': 'GRCh37', 'LA26806-2': 'GRCh38' };

export function getSvGenomeBuild(observation?: FhirObservation) {
    const coding = observation?.component
        ?.find((component) => component.code?.coding?.some((item) => item.code === '62374-4'))
        ?.valueCodeableConcept?.coding?.[0];
    return coding?.display ?? ASSEMBLY_BUILD_BY_ANSWER[coding?.code ?? ''];
}

// The predictor echoes the tumor type it was given on each prediction (absent when none was sent)
export const TUMOR_TYPE_EXTENSION_URL = 'https://oncogenicity-predictor.example/fhir/StructureDefinition/tumor-type';

export function getPredictionTumorType(observation?: FhirObservation) {
    return observation?.extension?.find((extension) => extension.url === TUMOR_TYPE_EXTENSION_URL)?.valueString;
}

// The predictor version that made a prediction, from method.coding[0].version (never parsed from method.text).
// Predictions from v1 have no method.coding, so a missing version means v1.
export function getPredictorVersion(observation?: FhirObservation) {
    return observation?.method?.coding?.[0]?.version;
}

export function getPredictorVersionLabel(observation?: FhirObservation) {
    return `v${getPredictorVersion(observation) ?? '1'}`;
}

function majorMinor(version: string) {
    const [major = '0', minor = '0'] = version.split(/[-+]/)[0].split('.');
    return [Number(major) || 0, Number(minor) || 0];
}

// A stored prediction is out of date when its major.minor version is older than the released predictor's. Major
// releases can change scores, and so can minor ones (they include the curated-data refreshes); patches can't.
export function isPredictionOutOfDate(observation: FhirObservation, releasedVersion: string) {
    const [storedMajor, storedMinor] = majorMinor(getPredictorVersion(observation) ?? '1.0.0');
    const [releasedMajor, releasedMinor] = majorMinor(releasedVersion);
    return storedMajor < releasedMajor || (storedMajor === releasedMajor && storedMinor < releasedMinor);
}

// A component whose evidence couldn't be retrieved (e.g. VEP failed), as opposed to evidence that doesn't exist for
// the variant ("unknown", "unsupported"). The predictor still scores what it could evaluate.
export function hasRetrievalErrors(observation?: FhirObservation) {
    return (observation?.component ?? []).some((component) => component.dataAbsentReason?.coding?.some((coding) => coding.code === 'error'));
}

export function getObservationCaveat(observation?: FhirObservation) {
    return observation?.note?.map((note) => note.text).filter(Boolean).join('\n');
}

export function getGaugeKindForScore(score?: number): OncogenicityGaugeKind {
    if (typeof score !== 'number' || Number.isNaN(score)) {
        return 'undetermined';
    }

    if (score <= -7) {
        return 'dark-green';
    }

    if (score >= -6 && score <= -1) {
        return 'light-green';
    }

    if (score >= 0 && score <= 5) {
        return 'yellow';
    }

    if (score >= 6 && score <= 9) {
        return 'orange';
    }

    return 'red';
}

export function getGaugeImagePath(gauge: OncogenicityGaugeKind) {
    switch (gauge) {
        case 'dark-green':
            return '/gauge_dark_green.png';
        case 'light-green':
            return '/gauge_light_green.png';
        case 'yellow':
            return '/gauge_yellow.png';
        case 'orange':
            return '/gauge_orange.png';
        case 'red':
            return '/gauge_red.png';
        case 'sv-vus':
            return '/gauge_sv_vus.png';
        case 'sv-possibly-oncogenic':
            return '/gauge_sv_possibly_oncogenic.png';
        case 'undetermined':
        default:
            return '/gauge_undetermined.png';
    }
}

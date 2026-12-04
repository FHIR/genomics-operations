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
    code?: {
        text?: string;
    };
    valueInteger?: number;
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
    | 'undetermined';

export type OncogenicityEvidenceStatus = 'idle' | 'loading' | 'ready' | 'error';

export interface OncogenicityPredictionResult {
    key: string;
    variant: string;
    status: 'loading' | 'ready' | 'error';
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

// Wait before each automatic retry; the array length is the number of retries
export const ONCOGENICITY_RETRY_DELAYS_MS = [1000, 2000, 4000];

// After this long, a pending request is assumed to be waiting on a cold start of the predictor server
export const ONCOGENICITY_SLOW_REQUEST_MS = 8000;

export async function runWithRetries<T>(
    attempt: () => Promise<T>,
    onRetry: (retryAttempt: number, error: unknown) => void,
): Promise<T> {
    for (let retryIndex = 0; ; retryIndex += 1) {
        try {
            return await attempt();
        } catch (error) {
            if (retryIndex >= ONCOGENICITY_RETRY_DELAYS_MS.length) {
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
    const [major = '0', minor = '0'] = version.split('-')[0].split('.');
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
        case 'undetermined':
        default:
            return '/gauge_undetermined.png';
    }
}

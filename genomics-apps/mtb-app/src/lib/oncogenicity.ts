const PREDICTOR_BASE_URL = 'https://oncogenicity-predictor.onrender.com';

async function fetchJsonResponse(url: string) {
    const response = await fetch(url, {
        method: 'GET',
        headers: {
            Accept: 'application/json',
        },
        cache: 'no-store',
    });

    return response;
}

// The predictor's released version is its latest GitHub release, not the version of the code on main: work in progress,
// which Render also deploys, doesn't count until it is released. Read from GitHub, not the predictor server, so it costs
// no wait on the server's cold start.
const PREDICTOR_LATEST_RELEASE_URL = 'https://api.github.com/repos/rhdolin/oncogenicity-predictor/releases/latest';
const PREDICTOR_VERSION_CACHE_MS = 10 * 60 * 1000;

let cachedPredictorVersion: { version: string; fetchedAt: number } | null = null;

// The predictor's released version (its latest GitHub release's tag without the "v", e.g. "2.0.0"), kept for 10 minutes
export async function fetchReleasedPredictorVersion() {
    if (cachedPredictorVersion && Date.now() - cachedPredictorVersion.fetchedAt < PREDICTOR_VERSION_CACHE_MS) {
        return cachedPredictorVersion.version;
    }

    const response = await fetch(PREDICTOR_LATEST_RELEASE_URL, {
        cache: 'no-store',
        headers: { Accept: 'application/vnd.github+json' },
    });
    if (!response.ok) {
        throw new Error(`Request failed: ${response.status} ${response.statusText}`);
    }

    const tag = (await response.json() as { tag_name?: string }).tag_name;
    const version = tag?.replace(/^v/, '');
    if (!version) {
        throw new Error("The predictor's latest release has no tag");
    }

    cachedPredictorVersion = { version, fetchedAt: Date.now() };
    return version;
}

// An HTTP error from the predictor, with its status and its message ("detail") when it gives one
export class PredictorRequestError extends Error {
    constructor(readonly status: number, message: string) {
        super(message);
    }
}

async function predictorError(response: Response) {
    let detail: string | undefined;
    try {
        const payload = await response.json() as { detail?: unknown };
        detail = typeof payload.detail === 'string' ? payload.detail : payload.detail ? JSON.stringify(payload.detail) : undefined;
    } catch {
        // No JSON body
    }
    return new PredictorRequestError(response.status, detail ?? `Request failed: ${response.status} ${response.statusText}`);
}

type PredictionBundle = { resourceType?: string; entry?: { resource?: unknown }[] };

// Since 2.1.0, GET /predictOncogenicity returns a Bundle holding the Observation
export async function fetchPredictionObservation(variant: string, tumorType?: string) {
    const params = new URLSearchParams({ variant });
    if (tumorType) {
        params.set('tumorType', tumorType);
    }
    const response = await fetchJsonResponse(`${PREDICTOR_BASE_URL}/predictOncogenicity?${params.toString()}`);

    if (!response.ok) {
        throw await predictorError(response);
    }

    const payload = await response.json() as PredictionBundle;
    return payload.resourceType === 'Bundle' ? payload.entry?.[0]?.resource : payload;
}

/**
 * The predictor's Bundle for one structural variant: one Observation per gene the SV reaches. HTTP 400 (the row is
 * refused) and 502 (the genomics server was unavailable) come back as a PredictorRequestError.
 */
export async function fetchSvPredictionBundle(build: string, vcf: string, tumorType?: string) {
    const params = new URLSearchParams({ build, vcf });
    if (tumorType) {
        params.set('tumorType', tumorType);
    }
    const response = await fetchJsonResponse(`${PREDICTOR_BASE_URL}/predictSVOncogenicity?${params.toString()}`);

    if (!response.ok) {
        throw await predictorError(response);
    }

    return response.json() as Promise<unknown>;
}

export async function fetchEvidenceSummary(variant: string, tumorType?: string) {
    const params = new URLSearchParams({ variant });
    if (tumorType) {
        params.set('tumorType', tumorType);
    }
    const response = await fetchJsonResponse(`${PREDICTOR_BASE_URL}/summarizeEvidence?${params.toString()}`);

    if (!response.ok) {
        throw new Error(`Request failed: ${response.status} ${response.statusText}`);
    }

    return response.json() as Promise<unknown>;
}

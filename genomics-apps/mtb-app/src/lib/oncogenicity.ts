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

// The predictor's released version is read from its public repository, not from the predictor server, so it costs
// no wait on the server's cold start. Render deploys the predictor from main, so this is the deployed version (for
// the few minutes a deploy takes, it can be ahead of it).
const PREDICTOR_VERSION_FILE_URL = 'https://raw.githubusercontent.com/rhdolin/oncogenicity-predictor/main/app/version.py';
const PREDICTOR_VERSION_CACHE_MS = 10 * 60 * 1000;

let cachedPredictorVersion: { version: string; fetchedAt: number } | null = null;

// The predictor's released version (ALGORITHM_VERSION in app/version.py, e.g. "2.0.0"), kept for 10 minutes
export async function fetchReleasedPredictorVersion() {
    if (cachedPredictorVersion && Date.now() - cachedPredictorVersion.fetchedAt < PREDICTOR_VERSION_CACHE_MS) {
        return cachedPredictorVersion.version;
    }

    const response = await fetch(PREDICTOR_VERSION_FILE_URL, { cache: 'no-store' });
    if (!response.ok) {
        throw new Error(`Request failed: ${response.status} ${response.statusText}`);
    }

    const version = /^ALGORITHM_VERSION\s*=\s*["']([^"']+)["']/m.exec(await response.text())?.[1];
    if (!version) {
        throw new Error("The predictor's version file has no ALGORITHM_VERSION");
    }

    cachedPredictorVersion = { version, fetchedAt: Date.now() };
    return version;
}

export async function fetchPredictionObservation(variant: string, tumorType?: string) {
    const params = new URLSearchParams({ variant });
    if (tumorType) {
        params.set('tumorType', tumorType);
    }
    const response = await fetchJsonResponse(`${PREDICTOR_BASE_URL}/predictOncogenicity?${params.toString()}`);

    if (!response.ok) {
        throw new Error(`Request failed: ${response.status} ${response.statusText}`);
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

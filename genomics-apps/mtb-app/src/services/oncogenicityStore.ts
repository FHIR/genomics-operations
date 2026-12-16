import { CLINICAL_FHIR_BASE_URL, fetchClinicalRecord } from './clinicalService';
import {
  FhirObservation,
  ONCOGENICITY_PREDICTION_CODE_SYSTEM,
  SUBMITTED_VARIANT_EXTENSION_URL,
  SV_ONCOGENICITY_PREDICTION_CODE,
  TUMOR_TYPE_EXTENSION_URL,
  getSvGene,
  isOncogenicityPredictionObservation,
  isSvOncogenicityPredictionObservation,
} from '@/types/oncogenicity';

// Oncogenicity predictions are stored in the patient's clinical record, so a prediction is computed once and then
// read back. Only patients with a clinical record get storage. One prediction per patient, variant and tumor type,
// under a fixed id, so the lookup is a GET and the save a PUT. A stored prediction is reused until a newer
// major.minor version of the predictor is released (getReleasedPredictorVersion); the caller then recomputes it,
// overwriting it. Stored predictions can also be cleared by hand with scripts/clear_oncogenicity_predictions.py.

// Where a patient's predictions are stored: their Patient id on the clinical server, and their MRN for the ids
export interface PredictionStore {
  mrn: string;
  patientId: string;
}

/**
 * The predictor's released version (from its public repository; see fetchReleasedPredictorVersion), or null when it
 * can't be found out.
 */
export async function getReleasedPredictorVersion(): Promise<string | null> {
  try {
    const response = await fetch('/api/oncogenicity/version', { cache: 'no-store' });
    const payload = await response.json() as { version?: string; error?: string };
    if (!response.ok || !payload.version) {
      throw new Error(payload.error ?? `HTTP ${response.status}`);
    }
    return payload.version;
  } catch (error) {
    console.warn("The oncogenicity predictor's version couldn't be found out; a stored prediction is shown as it is", error);
    return null;
  }
}

/**
 * Where this patient's predictions are stored, or null when they have no clinical record (or it can't be loaded).
 */
export async function getPredictionStore(mrn: string): Promise<PredictionStore | null> {
  if (!mrn.trim()) {
    return null;
  }
  try {
    const record = await fetchClinicalRecord(mrn.trim());
    return record?.patient.id ? { mrn: record.mrn, patientId: record.patient.id } : null;
  } catch (error) {
    console.warn(`Oncogenicity predictions won't be stored: clinical record for MRN ${mrn} couldn't be loaded`, error);
    return null;
  }
}

async function getPredictionId(mrn: string, variant: string, tumorType?: string) {
  return getStoredId(mrn, `${variant}|${tumorType ?? ''}`);
}

async function getStoredId(mrn: string, key: string) {
  const digest = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(key));
  const hash = Array.from(new Uint8Array(digest).slice(0, 8), (byte) => byte.toString(16).padStart(2, '0')).join('');
  const id = `mtb-${mrn.toLowerCase()}-onco-${hash}`;
  // FHIR ids are 1-64 of [A-Za-z0-9-.]; an MRN that can't make a valid id gets no storage
  return /^[A-Za-z0-9.-]{1,64}$/.test(id) ? id : null;
}

function extensionValue(observation: FhirObservation, url: string) {
  return observation.extension?.find((extension) => extension.url === url)?.valueString;
}

/**
 * The stored prediction for this variant and tumor type, or null when none is stored (or the lookup fails).
 */
export async function lookupStoredPrediction(store: PredictionStore, variant: string, tumorType?: string): Promise<FhirObservation | null> {
  try {
    const id = await getPredictionId(store.mrn, variant, tumorType);
    if (!id) {
      return null;
    }
    const response = await fetch(`${CLINICAL_FHIR_BASE_URL}/Observation/${id}`, {
      headers: { Accept: 'application/fhir+json' },
      cache: 'no-store',
    });
    // 404: never stored; 410: stored, then cleared
    if (response.status === 404 || response.status === 410) {
      return null;
    }
    if (!response.ok) {
      throw new Error(`HTTP ${response.status}`);
    }
    const observation = await response.json() as FhirObservation;
    // Guard against a hash collision or a hand-edited resource
    const matches = isOncogenicityPredictionObservation(observation)
      && observation.subject?.reference === `Patient/${store.patientId}`
      && extensionValue(observation, SUBMITTED_VARIANT_EXTENSION_URL) === variant
      && extensionValue(observation, TUMOR_TYPE_EXTENSION_URL) === tumorType
      && typeof observation.valueInteger === 'number';
    return matches ? observation : null;
  } catch (error) {
    console.warn('Stored oncogenicity prediction lookup failed; computing instead', error);
    return null;
  }
}

/**
 * Store a complete prediction in the patient's record. Runs in the background: a failure is logged, and the
 * prediction is simply computed again next time.
 */
export async function savePrediction(store: PredictionStore, variant: string, tumorType: string | undefined, observation: FhirObservation) {
  try {
    const id = await getPredictionId(store.mrn, variant, tumorType);
    if (!id) {
      return;
    }
    const stored: FhirObservation = {
      ...observation,
      resourceType: 'Observation',
      id,
      subject: { reference: `Patient/${store.patientId}` },
    };
    const response = await fetch(`${CLINICAL_FHIR_BASE_URL}/Observation/${id}`, {
      method: 'PUT',
      headers: { 'Content-Type': 'application/fhir+json', Accept: 'application/fhir+json' },
      body: JSON.stringify(stored),
    });
    if (!response.ok) {
      throw new Error(`HTTP ${response.status}`);
    }
  } catch (error) {
    console.warn('Saving the oncogenicity prediction failed; it will be computed again next time', error);
  }
}

// --- Structural variant predictions ---------------------------------------------------------------------------
//
// The predictor returns one Observation per gene an SV reaches; only what the clinician is shown is stored. After a
// gene search, that's the searched gene's Observation; after a range search, the details list every gene, so every
// gene's Observation is stored, all in one transaction (stored whole or not at all). Each has the patient as subject
// and a fixed id from the SV's VCF row, build, tumor type, gene and the kind of search. A gene search looks its gene's
// Observation up by id. A range search can't know the genes in advance, so it searches the patient's SV predictions
// and keeps those with its row and tumor type whose id is the range-search id for their gene; that leaves out
// Observations stored by gene searches, so a lone gene's prediction is never taken for the whole set.

export interface StoredSvPredictionKey {
  build: string;
  row: string; // The VCF row sent to the predictor
  tumorType?: string;
}

type SearchScope = 'gene' | 'range';

const svKey = ({ build, row, tumorType }: StoredSvPredictionKey) => `sv|${build}|${row}|${tumorType ?? ''}`;

// A gene is keyed by its HGNC ID, else by its symbol in upper case
const geneKey = (gene: { symbol?: string; hgncId?: string }) => gene.hgncId ?? gene.symbol?.toUpperCase() ?? '';

function getSvObservationId(mrn: string, key: StoredSvPredictionKey, gene: string, scope: SearchScope) {
  return getStoredId(mrn, `${svKey(key)}|${gene}|${scope}`);
}

// Guard against a hash collision or a hand-edited resource
function isStoredSvObservation(observation: FhirObservation | null, store: PredictionStore, key: StoredSvPredictionKey): observation is FhirObservation {
  const value = (url: string) => observation?.extension?.find((extension) => extension.url === url)?.valueString;
  return Boolean(observation
    && isSvOncogenicityPredictionObservation(observation)
    && observation.subject?.reference === `Patient/${store.patientId}`
    && value(SUBMITTED_VARIANT_EXTENSION_URL) === key.row
    && value(TUMOR_TYPE_EXTENSION_URL) === key.tumorType);
}

/**
 * The stored prediction for one gene of this SV (by HGNC ID, else symbol), or null when none is stored or the lookup
 * fails. A range search's prediction for the gene counts too: it was shown as well.
 */
export async function lookupStoredSvGenePrediction(
  store: PredictionStore,
  key: StoredSvPredictionKey,
  gene: { symbol?: string; hgncId?: string },
): Promise<FhirObservation | null> {
  try {
    const genes = [gene.hgncId, gene.symbol?.toUpperCase()].filter((value): value is string => Boolean(value));
    for (const scope of ['gene', 'range'] as const) {
      for (const candidate of genes) {
        const id = await getSvObservationId(store.mrn, key, candidate, scope);
        if (!id) {
          continue;
        }
        const response = await fetch(`${CLINICAL_FHIR_BASE_URL}/Observation/${id}`, {
          headers: { Accept: 'application/fhir+json' },
          cache: 'no-store',
        });
        // 404: never stored; 410: stored, then cleared
        if (response.status === 404 || response.status === 410) {
          continue;
        }
        if (!response.ok) {
          throw new Error(`HTTP ${response.status}`);
        }
        const observation = await response.json() as FhirObservation;
        if (isStoredSvObservation(observation, store, key)) {
          return observation;
        }
      }
    }
    return null;
  } catch (error) {
    console.warn('Stored structural variant prediction lookup failed; computing instead', error);
    return null;
  }
}

/**
 * The predictions a range search stored for this SV (every gene's), or null when none is stored or the lookup fails.
 */
export async function lookupStoredSvPredictions(store: PredictionStore, key: StoredSvPredictionKey): Promise<FhirObservation[] | null> {
  try {
    const query = new URLSearchParams({
      subject: `Patient/${store.patientId}`,
      code: `${ONCOGENICITY_PREDICTION_CODE_SYSTEM}|${SV_ONCOGENICITY_PREDICTION_CODE}`,
      _count: '200',
    });
    const found: FhirObservation[] = [];
    let url: string | undefined = `${CLINICAL_FHIR_BASE_URL}/Observation?${query.toString()}`;
    while (url) {
      const response = await fetch(url, { headers: { Accept: 'application/fhir+json' }, cache: 'no-store' });
      if (!response.ok) {
        throw new Error(`HTTP ${response.status}`);
      }
      const bundle = await response.json() as { entry?: { resource?: FhirObservation }[]; link?: { relation?: string; url?: string }[] };
      found.push(...(bundle.entry ?? []).map((entry) => entry.resource).filter((resource): resource is FhirObservation => Boolean(resource)));
      url = bundle.link?.find((link) => link.relation === 'next')?.url;
    }

    const stored: FhirObservation[] = [];
    for (const observation of found) {
      if (!isStoredSvObservation(observation, store, key)) {
        continue;
      }
      const id = await getSvObservationId(store.mrn, key, geneKey(getSvGene(observation)), 'range');
      if (id && observation.id === id) {
        stored.push(observation);
      }
    }
    return stored.length > 0 ? stored : null;
  } catch (error) {
    console.warn('Stored structural variant prediction lookup failed; computing instead', error);
    return null;
  }
}

/**
 * Store the predictions shown for this SV: one gene's after a gene search, or every gene's after a range search, in
 * one transaction. Runs in the background: a failure is logged, and the prediction is computed again next time.
 */
export async function saveSvPredictions(store: PredictionStore, key: StoredSvPredictionKey, observations: FhirObservation[], scope: SearchScope) {
  try {
    if (observations.length === 0) {
      return;
    }
    const subject = { reference: `Patient/${store.patientId}` };
    const resources: FhirObservation[] = [];
    for (const observation of observations) {
      const id = await getSvObservationId(store.mrn, key, geneKey(getSvGene(observation)), scope);
      if (!id) {
        return;
      }
      resources.push({ ...observation, resourceType: 'Observation', id, subject });
    }
    const transaction = {
      resourceType: 'Bundle',
      type: 'transaction',
      entry: resources.map((resource) => ({
        fullUrl: `${CLINICAL_FHIR_BASE_URL}/Observation/${resource.id}`,
        resource,
        request: { method: 'PUT', url: `Observation/${resource.id}` },
      })),
    };
    const response = await fetch(CLINICAL_FHIR_BASE_URL, {
      method: 'POST',
      headers: { 'Content-Type': 'application/fhir+json', Accept: 'application/fhir+json' },
      body: JSON.stringify(transaction),
    });
    if (!response.ok) {
      throw new Error(`HTTP ${response.status}`);
    }
  } catch (error) {
    console.warn('Saving the structural variant prediction failed; it will be computed again next time', error);
  }
}

import { CLINICAL_FHIR_BASE_URL, fetchClinicalRecord } from './clinicalService';
import { FhirObservation, TUMOR_TYPE_EXTENSION_URL, isOncogenicityPredictionObservation } from '@/types/oncogenicity';

// Oncogenicity predictions are stored in the patient's clinical record, so a prediction is computed once and then
// read back. Only patients with a clinical record get storage. One prediction per patient, variant and tumor type,
// under a fixed id, so the lookup is a GET and the save a PUT. A stored prediction is reused until a newer
// major.minor version of the predictor is released (getReleasedPredictorVersion); the caller then recomputes it,
// overwriting it. Stored predictions can also be cleared by hand with scripts/clear_oncogenicity_predictions.py.

const SUBMITTED_VARIANT_EXTENSION_URL = 'https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant';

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
  const digest = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(`${variant}|${tumorType ?? ''}`));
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

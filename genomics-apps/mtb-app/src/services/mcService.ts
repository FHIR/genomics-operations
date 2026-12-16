// MOLECULAR CONSEQUENCE API CALL
import { FhirResponse, FhirObservation } from '@/utils/fhirInterfaces';
import { McComponentCodes } from '@/utils/ComponentCodes';
import { processFhirResponse } from '@/utils/fhirProcessor';

// URLs
const FHIR_BASE_URL = 'https://fhir-gen-ops.herokuapp.com';
const SUBJECT_OPS_URL = `${FHIR_BASE_URL}/subject-operations/phenotype-operations/$find-subject-molecular-consequences`;

export interface MolecularConsequence {
    featureConsequence: string;
    interpretation: string;
    impact: string;
    source?: string; // The annotation tool, e.g. snpEff or VEP (Observation.method.text); absent when not recorded
    hyperlink?: string; // The annotation tool's home page, when the tool is known
    proteinChange?: string;
    dnaChange?: string; // c.HGVS, e.g. NM_005228.5:c.2573T>G
    referenceTranscript?: string;
}

// Home pages of the annotation tools the genomics server records
const SOURCE_LINKS: Record<string, string> = {
    snpeff: 'https://pcingola.github.io/SnpEff/',
    vep: 'https://www.ensembl.org/info/docs/tools/vep/index.html',
};

// Helper to extract the impact and the annotation tool
const mcExtraFieldsExtractor = (resource: FhirObservation): Partial<MolecularConsequence> => {
    // Get the impact from the interpretation text
    const impact = resource.interpretation?.[0]?.text?.toUpperCase() || 'UNKNOWN';
    const source = resource.method?.text?.trim() || undefined;

    return {
        interpretation: impact,
        impact,
        source,
        hyperlink: source ? SOURCE_LINKS[source.toLowerCase()] : undefined,
    };
};

const toMolecularConsequence = (resource: FhirObservation): MolecularConsequence | undefined =>
    processFhirResponse<MolecularConsequence>(
        { parameter: [{ name: 'consequence', resource }] },
        McComponentCodes,
        undefined,
        mcExtraFieldsExtractor
    )[0];

export async function processMolecularConsequences(
    variant: string,
    subjectId: string
): Promise<MolecularConsequence[]> {
    try {
        const response = await fetch(
            `${SUBJECT_OPS_URL}?subject=${encodeURIComponent(subjectId)}&variants=${encodeURIComponent(variant)}`
        );

        if (!response.ok) {
            return [];
        }

        const data: FhirResponse = await response.json();
        return processFhirResponse<MolecularConsequence>(
            data,
            McComponentCodes,
            undefined,
            mcExtraFieldsExtractor
        );
    } catch (error) {
        console.error(`Error processMolecularConsequences:`, error);
        return [];
    }
}

/**
 * The molecular consequences in a range, by the id of the variant Observation each is derived from (e.g. "dv-4c64…").
 * The server returns only consequences on transcripts that overlap the range. With transcriptAccessions (RefSeq
 * accessions without versions), only consequences on those transcripts are kept: a gene search's padded range also
 * reaches neighbouring genes' transcripts.
 */
export async function processMolecularConsequencesForRange(
    range: string,
    subjectId: string,
    transcriptAccessions?: Set<string>
): Promise<Map<string, MolecularConsequence[]>> {
    const byVariantId = new Map<string, MolecularConsequence[]>();
    const response = await fetch(
        `${SUBJECT_OPS_URL}?subject=${encodeURIComponent(subjectId)}&ranges=${encodeURIComponent(range)}`
    );
    if (!response.ok) {
        throw new Error(`Molecular consequences request failed (HTTP ${response.status})`);
    }

    const data: FhirResponse = await response.json();
    for (const param of data.parameter ?? []) {
        if (param.name !== 'consequence' || !param.resource?.meta?.profile?.[0]?.includes('molecular-consequence')) {
            continue;
        }
        const consequence = toMolecularConsequence(param.resource);
        if (!consequence) {
            continue;
        }
        const transcript = consequence.referenceTranscript?.split('.')[0];
        if (transcriptAccessions && (!transcript || !transcriptAccessions.has(transcript))) {
            continue;
        }
        for (const { reference } of param.resource.derivedFrom ?? []) {
            const variantId = reference.replace(/^Observation\//, '');
            byVariantId.set(variantId, [...(byVariantId.get(variantId) ?? []), consequence]);
        }
    }
    return byVariantId;
}

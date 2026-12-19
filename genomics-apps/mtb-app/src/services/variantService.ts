import { StructuralDetails, Variant } from '@/types/variants';
import { getStructuralDescription } from '@/lib/variantDisplay';

/**
 * The genomics server has no data for this patient (it answers 404 "Patient (…) not found").
 * The patient may still have a clinical record, and reported variants, on the clinical FHIR server.
 */
export class PatientNotOnServerError extends Error {
    constructor(subjectId: string) {
        super(`The genomics server has no data for patient ${subjectId}`);
        this.name = 'PatientNotOnServerError';
    }
}

// API Configuration
const API_CONFIG = {
    baseUrl: 'https://fhir-gen-ops.herokuapp.com',
    defaultSubjectId: 'L2345', // Example patient identifier
    endpoints: {
        utilities: '/utilities',
        subjectOps: '/subject-operations/genotype-operations'
    }
} as const;

// FHIR Resource Interfaces
interface GeneInfoResponse {
    geneId: string;
    geneSymbol: string;
    geneLink: string;
    build37Coordinates: string;
    build38Coordinates: string;
    transcripts: string[];
    MANE: string[];
}

interface FhirVariantResource {
    id?: string;
    component?: {
        code?: {
            coding?: {
                code: string;
                display?: string;
            }[];
        };
        valueCodeableConcept?: {
            coding?: {
                code: string;
                display?: string;
            }[];
            text?: string;
        };
        valueQuantity?: {
            value?: number;
        };
        valueString?: string;
        valueRange?: {
            low?: {
                value?: number;
            };
            high?: {
                value?: number;
            };
        };
    }[];
}

interface FhirParameter {
    name: string;
    part?: {
        name: string;
        resource?: FhirVariantResource;
    }[];
}

interface FhirResponse {
    parameter?: FhirParameter[];
}

// Utility Functions
const isGenomicCoordinate = (input: string): boolean => /^NC_\d+\.\d+:\d+-\d+$/.test(input);
const isGeneSymbol = (input: string): boolean => /^[A-Z0-9-]+$/.test(input);

// A gene search covers the gene plus this many bases on each side, so promoter variants (e.g. TERT C228T/C250T)
// are found. Every call for the search uses the padded range.
export const GENE_SEARCH_PADDING = 5000;

const geneInfoCache = new Map<string, Promise<GeneInfoResponse>>();

// The gene's record from get-feature-coordinates, fetched once per gene
const fetchGeneInfo = (geneSymbol: string): Promise<GeneInfoResponse> => {
    let request = geneInfoCache.get(geneSymbol);
    if (!request) {
        request = (async () => {
            const response = await fetch(
                `${API_CONFIG.baseUrl}${API_CONFIG.endpoints.utilities}/get-feature-coordinates?gene=${encodeURIComponent(geneSymbol)}`
            );
            if (!response.ok) {
                throw new Error(`API error: ${response.status} ${response.statusText}`);
            }
            const data = await response.json() as GeneInfoResponse[];
            if (!data?.[0]?.build37Coordinates) {
                throw new Error(`No genomic coordinates found for gene: ${geneSymbol}`);
            }
            return data[0];
        })();
        // A failure isn't kept, so the next search tries again
        request.catch(() => geneInfoCache.delete(geneSymbol));
        geneInfoCache.set(geneSymbol, request);
    }
    return request;
};

const padRange = (range: string, padding: number): string => {
    const match = /^(NC_\d+\.\d+):(\d+)-(\d+)$/.exec(range);
    return match ? `${match[1]}:${Math.max(0, Number(match[2]) - padding)}-${Number(match[3]) + padding}` : range;
};

/**
 * The range a gene search covers: the gene's build 37 coordinates, padded by GENE_SEARCH_PADDING on each side.
 * A genomic range is returned as given.
 */
export const getFeatureCoordinates = async (geneSymbol: string): Promise<string> => {
    try {
        if (isGenomicCoordinate(geneSymbol)) {
            return geneSymbol;
        }
        const info = await fetchGeneInfo(geneSymbol);
        return padRange(info.build37Coordinates, GENE_SEARCH_PADDING);
    } catch (error) {
        console.error(`Error fetching coordinates for gene ${geneSymbol}:`, error);
        throw error;
    }
};

/**
 * The gene's RefSeq transcripts (MANE included), without versions, e.g. "NM_000038"
 */
export const getGeneTranscriptAccessions = async (geneSymbol: string): Promise<Set<string>> => {
    const info = await fetchGeneInfo(geneSymbol);
    return new Set([...(info.transcripts ?? []), ...(info.MANE ?? [])].map((transcript) => transcript.split('.')[0]));
};

/**
 * The gene's HGNC ID, e.g. "HGNC:583"
 */
export const getGeneHgncId = async (geneSymbol: string): Promise<string> => (await fetchGeneInfo(geneSymbol)).geneId;

export const isGeneSearchTerm = (term: string): boolean => !isGenomicCoordinate(term) && isGeneSymbol(term);

/**
 * Extract variant string from FHIR resource
 */
const extractVariantString = (resource: FhirVariantResource): string => {
    const variantComponent = resource.component?.find(
        c => c.code?.coding?.[0]?.code === "81252-9"
    );

    return variantComponent?.valueCodeableConcept?.coding?.[0]?.code || "Unknown variant";
};

const findComponent = (resource: FhirVariantResource, code: string) =>
    resource.component?.find(component =>
        component.code?.coding?.some(coding => coding.code === code)
    );

// The server's DNA change type codes (Sequence Ontology) for each VCF SVTYPE
const SV_TYPE_BY_CHANGE_TYPE_CODE: Record<string, string> = {
    'SO:0001019': 'CNV',
    'SO:1000035': 'DUP',
    'SO:1000036': 'INV',
    'SO:0000159': 'DEL',
    'SO:0000667': 'INS',
};

// A structural variant's fields: change type, location (outer range, else inner), copy number and inserted bases
const extractStructuralDetails = (resource: FhirVariantResource): StructuralDetails => {
    const outerRange = findComponent(resource, '81301-4')?.valueRange;
    const innerRange = findComponent(resource, '81302-2')?.valueRange;
    const range = outerRange?.low?.value !== undefined && outerRange?.high?.value !== undefined ? outerRange : innerRange;
    const insertedSequence = findComponent(resource, '69551-0')?.valueString;
    const changeTypeCoding = findComponent(resource, '48019-4')?.valueCodeableConcept?.coding?.[0];
    return {
        changeType: changeTypeCoding?.display,
        svType: changeTypeCoding?.code ? SV_TYPE_BY_CHANGE_TYPE_CODE[changeTypeCoding.code] : undefined,
        referenceSequence: findComponent(resource, '48013-7')?.valueCodeableConcept?.coding?.[0]?.code,
        start: range?.low?.value,
        end: range?.high?.value,
        innerStart: innerRange?.low?.value,
        innerEnd: innerRange?.high?.value,
        referenceAllele: findComponent(resource, '69547-8')?.valueString,
        copyNumber: findComponent(resource, '82155-3')?.valueQuantity?.value,
        // Only literal bases; a symbolic allele such as <INS> is not a sequence
        insertedSequence: insertedSequence && /^[ACGTN]+$/i.test(insertedSequence) ? insertedSequence : undefined,
    };
};

const extractGenomicSourceClass = (resource: FhirVariantResource): string =>
    findComponent(resource, '48002-0')?.valueCodeableConcept?.coding?.[0]?.display || '<unknown>';

const extractVariantAlleleFrequency = (resource: FhirVariantResource): number | undefined =>
    findComponent(resource, '81258-6')?.valueQuantity?.value;

const extractVariantResources = (data: FhirResponse): FhirVariantResource[] =>
    data.parameter
        ?.find(p => p.name === 'variants')
        ?.part
        ?.filter((p): p is { name: string; resource: FhirVariantResource } => p.name === 'variant' && !!p.resource)
        ?.map(p => p.resource) || [];

/**
 * API call to find variants for a given range
 */
export const findSubjectVariants = async (
    range: string,
    subjectId: string = API_CONFIG.defaultSubjectId
): Promise<Variant[]> => {
    try {
        if (!isGenomicCoordinate(range) && !isGeneSymbol(range)) {
            throw new Error(`Invalid input format: ${range}`);
        }

        // Convert gene symbol to genomic coordinates if needed
        const genomicRange = isGenomicCoordinate(range) ? range : await getFeatureCoordinates(range);

        const simpleVariantsUrl = `${API_CONFIG.baseUrl}${API_CONFIG.endpoints.subjectOps}/$find-subject-variants?subject=${subjectId}&ranges=${encodeURIComponent(genomicRange)}&includeVariants=true`;
        const structuralVariantsUrl = `${API_CONFIG.baseUrl}${API_CONFIG.endpoints.subjectOps}/$find-subject-structural-intersecting-variants?subject=${subjectId}&ranges=${encodeURIComponent(genomicRange)}&includeVariants=true`;

        const [simpleResponse, structuralResponse] = await Promise.all([
            fetch(simpleVariantsUrl),
            fetch(structuralVariantsUrl)
        ]);

        if (simpleResponse.status === 404 || structuralResponse.status === 404) {
            throw new PatientNotOnServerError(subjectId);
        }

        if (!simpleResponse.ok) {
            throw new Error(`API error: ${simpleResponse.status} ${simpleResponse.statusText}`);
        }

        if (!structuralResponse.ok) {
            throw new Error(`API error: ${structuralResponse.status} ${structuralResponse.statusText}`);
        }

        const [simpleData, structuralData] = await Promise.all([
            simpleResponse.json() as Promise<FhirResponse>,
            structuralResponse.json() as Promise<FhirResponse>
        ]);

        return [
            ...extractVariantResources(simpleData).map(resource => ({
                range,
                resolvedRange: genomicRange,
                sourceObservationId: resource.id,
                variant: extractVariantString(resource),
                variantType: 'simple' as const,
                genomicSourceClass: extractGenomicSourceClass(resource),
                variantAlleleFrequency: extractVariantAlleleFrequency(resource),
                dxImplications: [],
                txImplications: [],
                molecularConsequences: []
            } satisfies Variant)),
            ...extractVariantResources(structuralData).map(resource => {
                const structural = extractStructuralDetails(resource);
                return {
                    range,
                    resolvedRange: genomicRange,
                    sourceObservationId: resource.id,
                    variant: getStructuralDescription(structural),
                    variantType: 'structural' as const,
                    structural,
                    genomicSourceClass: extractGenomicSourceClass(resource),
                    variantAlleleFrequency: extractVariantAlleleFrequency(resource),
                    dxImplications: [],
                    txImplications: [],
                    molecularConsequences: []
                } satisfies Variant;
            })
        ];

    } catch (error) {
        console.error(`Error fetching variants for ${range}:`, error);
        throw error;
    }
};

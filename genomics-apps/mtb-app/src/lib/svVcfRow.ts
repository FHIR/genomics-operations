import { StructuralDetails } from '@/types/variants';

/**
 * Builds the VCF row the oncogenicity predictor's /predictSVOncogenicity takes, from a genomics server SV row.
 *
 * The server returns each SV as FHIR components, not as its VCF row, so the row is rebuilt:
 * - CHROM and the build come from the reference sequence accession (e.g. NC_000005.9 is chromosome 5 in GRCh37).
 * - POS: the server's ranges are 0-based, so VCF POS is the start + 1. An insertion is the exception: the VCF import
 *   stores it at the VCF POS itself, and every insertion on the server came from a VCF import, so it's sent as is.
 * - The server gives an imprecise SV's outer and inner ranges, not its POS and CIPOS. The row sent covers the same
 *   breakpoint windows: POS at the outer start with CIPOS=0,(inner start - outer start), END at the inner end with
 *   CIEND=0,(outer end - inner end). The predictor tests the ends of each window, so its answer is the same.
 * - ID, QUAL and FILTER aren't returned (the predictor doesn't use them): ".". ALT is the inserted bases of an
 *   insertion when recorded (the predictor reads the insertion length from them), else ".".
 * - INFO: SVTYPE, END (not for an insertion), CN when recorded, CIPOS and CIEND when imprecise.
 */

export type SvGenomeBuild = 'GRCh37' | 'GRCh38';

export type SvVcfRowResult =
    | { ok: true; build: SvGenomeBuild; row: string }
    | { ok: false; reason: string };

// GRCh37 RefSeq accession versions of chromosomes 1-22, X (23) and Y (24); GRCh38's are each one higher
const GRCH37_VERSIONS = [10, 11, 11, 11, 9, 11, 13, 10, 11, 10, 9, 11, 10, 8, 9, 9, 10, 9, 9, 10, 8, 10, 10, 9];

const SUPPORTED_SV_TYPES = new Set(['DEL', 'DUP', 'INS', 'INV', 'CNV']);

function chromosomeAndBuild(accession?: string): { chromosome: string; build: SvGenomeBuild } | undefined {
    const match = /^NC_0000(\d{2})\.(\d+)$/.exec(accession ?? '');
    if (!match) {
        return undefined;
    }
    const number = Number(match[1]);
    const version = Number(match[2]);
    const grch37Version = GRCH37_VERSIONS[number - 1];
    if (grch37Version === undefined) {
        return undefined;
    }
    const chromosome = number === 23 ? 'X' : number === 24 ? 'Y' : String(number);
    if (version === grch37Version) {
        return { chromosome, build: 'GRCh37' };
    }
    if (version === grch37Version + 1) {
        return { chromosome, build: 'GRCh38' };
    }
    return undefined;
}

export function buildSvVcfRow(structural?: StructuralDetails): SvVcfRowResult {
    const svType = structural?.svType;
    if (!structural || !svType || !SUPPORTED_SV_TYPES.has(svType)) {
        return { ok: false, reason: 'The predictor handles deletions, duplications, insertions, inversions and copy number changes only.' };
    }
    const location = chromosomeAndBuild(structural.referenceSequence);
    if (!location) {
        return { ok: false, reason: 'The predictor handles chromosomes 1-22, X and Y on GRCh37 or GRCh38 only.' };
    }
    if (structural.start === undefined || (svType !== 'INS' && structural.end === undefined)) {
        return { ok: false, reason: 'The variant has no recorded location.' };
    }
    if (svType === 'CNV' && structural.copyNumber === undefined) {
        return { ok: false, reason: 'The copy number change has no recorded copy number.' };
    }

    const outerStart = structural.start;
    const innerStart = structural.innerStart ?? outerStart;
    const pos = svType === 'INS' ? outerStart : outerStart + 1;
    const info = [`SVTYPE=${svType}`];

    if (svType !== 'INS') {
        const outerEnd = structural.end as number;
        let end = Math.min(structural.innerEnd ?? outerEnd, outerEnd);
        // Inner ranges of a small imprecise SV can cross; then the outer end is sent, without CIEND
        if (end < pos) {
            end = outerEnd;
        }
        info.push(`END=${end}`);
        if (outerEnd > end) {
            info.push(`CIEND=0,${outerEnd - end}`);
        }
    }
    if (structural.copyNumber !== undefined) {
        info.push(`CN=${structural.copyNumber}`);
    }
    if (innerStart > outerStart) {
        info.push(`CIPOS=0,${innerStart - outerStart}`);
    }

    const ref = /^[ACGTN]+$/i.test(structural.referenceAllele ?? '') ? structural.referenceAllele as string : 'N';
    const alt = svType === 'INS' && structural.insertedSequence ? structural.insertedSequence : '.';
    return {
        ok: true,
        build: location.build,
        row: [location.chromosome, pos, '.', ref, alt, '.', '.', info.join(';')].join(' '),
    };
}

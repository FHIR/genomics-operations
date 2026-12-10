import type { ProcessedTxImplication } from '@/services/txService';
import type { ReportCredit } from '@/types/variants';
import { matchesTumorType, TumorTypeCodeIndex } from '@/cancerFilter/tumorTypeCodes';

/**
 * How a variant's therapeutic implications are shown: the same statement is listed once, and the list is ordered for
 * reading. Only the display changes. The filters, co-occurrence and search still see every evidence item.
 *
 * Collapse: implications that say the same thing (subject, implication, drug and cancer type, compared as text
 * ignoring case and surrounding spaces; a clinical trial by its trial id) form one statement, shown at its highest
 * evidence level. An implication on the patient's genomic report is never hidden: when CIViC has the same statement
 * at a higher level, both are shown; at the same level or lower, CIViC's copies are hidden and the report entry keeps
 * CIViC's link. Different wordings, and a cancer type and its subtype, are different statements.
 *
 * Order: report implications first, then those for the patient's tumor type (pan-cancer evidence included), then
 * those for other cancer types; each band by evidence level (A first), then drug. With no tumor type, everything
 * after the report implications is one band.
 */

export type TxDisplayBand = 'report' | 'main' | 'other';

export interface TxDisplayEntry {
    implication: ProcessedTxImplication;
    band: TxDisplayBand;
}

const EVIDENCE_LETTERS = ['A', 'B', 'C', 'D', 'E'];
const BAND_ORDER: TxDisplayBand[] = ['report', 'main', 'other'];

// A first; levels without a leading A-E letter (e.g. "Clinical trial") after E
export function evidenceLevelRank(level: string | undefined) {
    const letter = level?.trim().match(/^([A-E])\b/)?.[1];
    return letter ? EVIDENCE_LETTERS.indexOf(letter) : EVIDENCE_LETTERS.length;
}

const normalize = (value: string | undefined) => (value ?? '').trim().toLowerCase();

const isClinicalTrial = (implication: ProcessedTxImplication) => /^clinical trial$/i.test(implication.evidenceLevel.trim());

const isOnReport = (implication: ProcessedTxImplication) => (implication.reportSources?.length ?? 0) > 0;

function statementKey(implication: ProcessedTxImplication) {
    if (isClinicalTrial(implication) && implication.clinicalTrialId) {
        return `trial|${normalize(implication.clinicalTrialId)}`;
    }
    return [
        implication.categoricalVariantName || 'Variant',
        implication.therapeuticImplication || implication.therapeuticImplicationDisplay,
        implication.medication,
        implication.phenotypicContext,
    ].map(normalize).join('|');
}

function mergeCredits(left: ReportCredit[] = [], right: ReportCredit[] = []) {
    const seen = new Set<string>();
    return [...left, ...right].filter((credit) => {
        const id = `${credit.title}|${credit.date ?? ''}`;
        return !seen.has(id) && Boolean(seen.add(id));
    });
}

const withLinkFrom = (entry: ProcessedTxImplication, source?: ProcessedTxImplication): ProcessedTxImplication =>
    entry.hyperlink || !source?.hyperlink
        ? entry
        : { ...entry, hyperlink: source.hyperlink, hyperlinkLabel: source.hyperlinkLabel, hyperlinkTitle: source.hyperlinkTitle };

// The first of the entries with the best evidence level
function best(entries: ProcessedTxImplication[]) {
    return entries.reduce<ProcessedTxImplication | undefined>(
        (current, entry) => (!current || evidenceLevelRank(entry.evidenceLevel) < evidenceLevelRank(current.evidenceLevel) ? entry : current),
        undefined
    );
}

// One statement's entries -> the ones to show
function collapseStatement(entries: ProcessedTxImplication[]) {
    // Report entries: one per evidence level, crediting every report that gives it
    const reportByLevel = new Map<string, ProcessedTxImplication>();
    entries.filter(isOnReport).forEach((entry) => {
        const level = normalize(entry.evidenceLevel);
        const existing = reportByLevel.get(level);
        reportByLevel.set(level, existing
            ? { ...withLinkFrom(existing, entry), reportSources: mergeCredits(existing.reportSources, entry.reportSources) }
            : entry);
    });

    const server = entries.filter((entry) => !isOnReport(entry));
    const bestServer = best(server);
    const reportEntries = Array.from(reportByLevel.values()).map((entry) =>
        // A report entry hides CIViC's copy at its level, so it takes that copy's link
        withLinkFrom(entry, server.find((candidate) => candidate.hyperlink && evidenceLevelRank(candidate.evidenceLevel) === evidenceLevelRank(entry.evidenceLevel)))
    );
    const bestReportRank = Math.min(...reportEntries.map((entry) => evidenceLevelRank(entry.evidenceLevel)));

    // CIViC's best entry shows unless a report entry is at its level or higher
    return bestServer && evidenceLevelRank(bestServer.evidenceLevel) < bestReportRank
        ? [...reportEntries, bestServer]
        : reportEntries;
}

export function buildTxImplicationDisplay(
    implications: ProcessedTxImplication[],
    tumorType?: string,
    tumorTypeCodes?: TumorTypeCodeIndex
): TxDisplayEntry[] {
    const statements = new Map<string, ProcessedTxImplication[]>();
    implications.forEach((implication) => {
        const key = statementKey(implication);
        statements.set(key, [...(statements.get(key) ?? []), implication]);
    });

    const bandOf = (implication: ProcessedTxImplication): TxDisplayBand => {
        if (isOnReport(implication)) {
            return 'report';
        }
        if (!tumorType || !tumorTypeCodes) {
            return 'main';
        }
        return matchesTumorType(implication.phenotypeCodings, tumorType, tumorTypeCodes) ? 'main' : 'other';
    };

    const drugOf = (implication: ProcessedTxImplication) =>
        (isClinicalTrial(implication) ? implication.clinicalTrialId : implication.medication) ?? '';

    return Array.from(statements.values())
        .flatMap(collapseStatement)
        .map((implication) => ({ implication, band: bandOf(implication) }))
        .sort((left, right) =>
            BAND_ORDER.indexOf(left.band) - BAND_ORDER.indexOf(right.band)
            || evidenceLevelRank(left.implication.evidenceLevel) - evidenceLevelRank(right.implication.evidenceLevel)
            || drugOf(left.implication).localeCompare(drugOf(right.implication)));
}

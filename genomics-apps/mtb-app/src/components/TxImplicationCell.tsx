import { useMemo, useState } from 'react';
import { ProcessedTxImplication } from '@/services/txService';
import { CooccurrenceProfile } from '@/services/cooccurrenceService';
import { TumorTypeCodeIndex } from '@/cancerFilter/tumorTypeCodes';
import { buildTxImplicationDisplay } from '@/lib/txImplicationDisplay';
import CooccurrenceBox from './CooccurrenceBox';

// Entries shown before "View all implications"
const COLLAPSED_COUNT = 2;

interface TxImplicationCellProps {
    implications?: ProcessedTxImplication[];
    cooccurrences?: CooccurrenceProfile[];
    // The case's tumor type and the cancer-type codes that count for it; implications for it are listed first
    tumorType?: string;
    tumorTypeCodes?: TumorTypeCodeIndex;
}

function ImplicationDisplay({ implication }: { implication: ProcessedTxImplication }) {
    const isClinicalTrialImplication = /^clinical trial$/i.test(implication.evidenceLevel);
    const subjectLabel = implication.categoricalVariantName || 'Variant';

    // Build the display string in the format: "{Variant | Cat-VRS name} {Implication} to {Medication} in {txPhenotype} [{txEvidence}]"
    const buildDisplayString = () => {
        if (isClinicalTrialImplication) {
            const parts = ['(Clinical Trial)', subjectLabel];

            if (implication.therapeuticImplicationDisplay || implication.therapeuticImplication) {
                parts.push(implication.therapeuticImplicationDisplay || implication.therapeuticImplication);
            }

            if (implication.clinicalTrialId) {
                parts.push('in clinical trial', implication.clinicalTrialId);
            }

            return parts.join(' ');
        }

        const parts = [];

        // Start with "Variant", or the Cat-VRS expression name when present
        parts.push(subjectLabel);

        // Add therapeutic implication if available
        if (implication.therapeuticImplication) {
            parts.push(implication.therapeuticImplication);
        }

        // Add "to" and medication if available
        if (implication.medication) {
            parts.push("to", implication.medication);
        }

        // Add "in" and phenotypic context if available
        if (implication.phenotypicContext) {
            parts.push("in", implication.phenotypicContext);
        }

        // Add evidence level in brackets if available
        if (implication.evidenceLevel) {
            parts.push(`[${implication.evidenceLevel}]`);
        }

        return parts.join(" ");
    };

    return (
        <div className="mb-2 border-t border-gray-200 pt-2 whitespace-normal break-words">
            <div className="text-gray-700 mb-2 whitespace-normal break-words">
                <span className="font-medium text-gray-900">{buildDisplayString()}</span>
            </div>
            {/* An implication from the patient's genetic report(s), with the CIViC link too when the server has it */}
            {(implication.reportSources?.length ?? 0) > 0 && (
                <span
                    title={implication.reportSources?.map((source) => [source.title, source.date].filter(Boolean).join(' · ')).join('; ')}
                    className="mr-2 inline-flex rounded bg-emerald-50 px-1.5 font-semibold text-emerald-800 ring-1 ring-inset ring-emerald-200"
                >
                    Report
                </span>
            )}
            {implication.hyperlink && (
                <a
                    href={implication.hyperlink}
                    target="_blank"
                    rel="noopener noreferrer"
                    title={implication.hyperlinkTitle}
                    className="text-blue-600 hover:text-blue-800 hover:underline"
                >
                    {implication.hyperlinkLabel
                        ? implication.hyperlinkLabel
                        : implication.hyperlink.includes('civicdb.org/')
                            ? 'CIViC entry'
                            : implication.hyperlink.includes('ncbi.nlm.nih.gov/clinvar/variation/')
                                ? 'ClinVar entry'
                                : implication.hyperlink.includes('cancer.gov')
                                    ? 'NCI PDQ entry'
                                    : 'External source'}
                </a>
            )}
        </div>
    );
}

export default function TxImplicationCell({ implications, cooccurrences = [], tumorType, tumorTypeCodes }: TxImplicationCellProps) {
    const [showAll, setShowAll] = useState(false);

    // Each statement once, at its best evidence level; report, this tumor type, then other cancer types
    const entries = useMemo(
        () => buildTxImplicationDisplay(implications ?? [], tumorType, tumorTypeCodes),
        [implications, tumorType, tumorTypeCodes]
    );
    const entriesToShow = showAll ? entries : entries.slice(0, COLLAPSED_COUNT);

    if (!implications) {
        return (
            <div className="p-3 whitespace-normal break-words">
                <span className="italic text-gray-400">Loading...</span>
            </div>
        );
    }

    if (implications.length === 0) {
        return (
            <div className="p-3 whitespace-normal break-words">
                <CooccurrenceBox profiles={cooccurrences} />
                <span className="text-gray-400">&lt;none found&gt;</span>
            </div>
        );
    }

    return (
        <div className="p-3 whitespace-normal break-words">
            {/* Co-occurring variants come first; the implications below are unchanged */}
            <CooccurrenceBox profiles={cooccurrences} />

            {entriesToShow.map((entry, index) => (
                <div key={index}>
                    {/* Marks where implications for other cancer types start, so their evidence levels restart at A */}
                    {entry.band === 'other' && index > 0 && entriesToShow[index - 1].band !== 'other' && (
                        <div className="mb-1 mt-3 text-xs font-semibold uppercase tracking-wide text-gray-500">
                            Other cancer types
                        </div>
                    )}
                    <ImplicationDisplay implication={entry.implication} />
                </div>
            ))}

            {entries.length > COLLAPSED_COUNT && (
                <div className="flex gap-4 mt-2">
                    <button onClick={() => setShowAll(!showAll)} className="text-blue-600 hover:underline">
                        {showAll ? 'View less' : `View all implications (${entries.length})`}
                    </button>
                </div>
            )}
        </div>
    );
}

import { Variant } from '@/types/variants';
import { findSubjectVariants, getGeneTranscriptAccessions, isGeneSearchTerm } from './variantService';
import { processDxImplications } from './dxService';
import { dedupeTxImplications, ProcessedTxImplication, processTxImplications, processTxImplicationsForRange } from './txService';
import { MolecularConsequence, processMolecularConsequences, processMolecularConsequencesForRange } from './mcService';
import cacheService from './cacheService';

interface ProcessedVariant extends Variant {
  id: string;
  searchId: number;
}

const mergeTxImplications = (
  primary: ProcessedTxImplication[],
  secondary: ProcessedTxImplication[]
): ProcessedTxImplication[] => dedupeTxImplications([...primary, ...secondary]);

/**
 * Cached version of findSubjectVariants that includes all implications
 * This function will check the cache first and return cached results if available
 */
export const findSubjectVariantsWithCache = async (
  range: string,
  subjectId: string,
  searchId: number,
  experimentalTxImplications = false
): Promise<ProcessedVariant[]> => {
  // Check cache first
  const cachedEntry = await cacheService.getCachedResults(range, subjectId, experimentalTxImplications);
  if (cachedEntry) {
    console.log(`Using cached data for ${range}`);

    // Convert cached data back to ProcessedVariant format
    return cachedEntry.response.processedVariants.map(cachedVariant => ({
      ...cachedVariant,
      id: `${range}-${cachedVariant.range}-${cachedVariant.variant}-${searchId}`,
      searchId,
      isLoading: false
    }));
  }

  console.log(` Fetching new data for ${range}`);

  // If not in cache, fetch from API
  const variants = await findSubjectVariants(range, subjectId);
  const resolvedRange = variants[0]?.resolvedRange;
  const experimentalTxImplicationsByObservationId = experimentalTxImplications && resolvedRange
    ? (await processTxImplicationsForRange(resolvedRange, subjectId, true)).reduce<Map<string, ProcessedTxImplication[]>>((map, implication) => {
      implication.sourceObservationIds?.forEach((observationId) => {
        const existingImplications = map.get(observationId) ?? [];
        map.set(observationId, dedupeTxImplications([...existingImplications, implication]));
      });

      return map;
    }, new Map<string, ProcessedTxImplication[]>())
    : new Map<string, ProcessedTxImplication[]>();

  if (variants.length === 0) {
    // Cache empty results too to avoid repeated API calls
    await cacheService.setCachedResults(range, subjectId, [], experimentalTxImplications);
    return [];
  }

  // Structural variants' molecular consequences come from one range call, matched to each row by the variant id.
  // A gene search keeps only that gene's transcripts.
  let structuralConsequences = new Map<string, MolecularConsequence[]>();
  if (resolvedRange && variants.some((variant) => variant.variantType === 'structural')) {
    try {
      const transcripts = isGeneSearchTerm(range) ? await getGeneTranscriptAccessions(range) : undefined;
      structuralConsequences = await processMolecularConsequencesForRange(resolvedRange, subjectId, transcripts);
    } catch (error) {
      console.error(`Structural variant molecular consequences failed for ${range}:`, error);
    }
  }

  // Process implications for all variants
  const processedVariants: ProcessedVariant[] = [];

  for (const variant of variants) {
    try {
      const rangeBasedTxImplications = variant.sourceObservationId
        ? experimentalTxImplicationsByObservationId.get(variant.sourceObservationId) ?? []
        : [];

      if (variant.variantType === 'structural') {
        processedVariants.push({
          ...variant,
          id: `${range}-${variant.range}-${variant.variant}-${searchId}`,
          dxImplications: [],
          txImplications: dedupeTxImplications(rangeBasedTxImplications),
          molecularConsequences: variant.sourceObservationId
            ? structuralConsequences.get(variant.sourceObservationId) ?? []
            : [],
          searchId,
          isLoading: false
        });
        continue;
      }

      // Fetch all implications concurrently
      const [dx, tx, mc] = await Promise.allSettled([
        processDxImplications(variant.variant, subjectId),
        processTxImplications(variant.variant, subjectId, experimentalTxImplications),
        processMolecularConsequences(variant.variant, subjectId)
      ]);

      // Extract results and handle failures gracefully
      const dxImplications = dx.status === 'fulfilled' ? dx.value : [];
      const exactVariantTxImplications = tx.status === 'fulfilled'
        ? tx.value.filter((implication) => {
          if (!variant.sourceObservationId) {
            return true;
          }

          if (!implication.sourceObservationIds || implication.sourceObservationIds.length === 0) {
            return true;
          }

          return implication.sourceObservationIds.includes(variant.sourceObservationId);
        })
        : [];
      const txImplications = mergeTxImplications(
        rangeBasedTxImplications,
        exactVariantTxImplications
      );
      const molecularConsequences = mc.status === 'fulfilled' ? mc.value : [];

      // Log individual failures
      if (dx.status === 'rejected') {
        console.error(`DX implications failed for ${variant.variant}:`, dx.reason);
      }
      if (tx.status === 'rejected') {
        console.error(`TX implications failed for ${variant.variant}:`, tx.reason);
      }
      if (mc.status === 'rejected') {
        console.error(`Molecular consequences failed for ${variant.variant}:`, mc.reason);
      }

      // Create processed variant
      const processedVariant: ProcessedVariant = {
        ...variant,
        id: `${range}-${variant.range}-${variant.variant}-${searchId}`,
        dxImplications,
        txImplications,
        molecularConsequences,
        searchId,
        isLoading: false
      };

      processedVariants.push(processedVariant);

    } catch (error) {
      console.error(`Error processing variant ${variant.variant}:`, error);

      // Create variant with error state
      const errorVariant: ProcessedVariant = {
        ...variant,
        id: `${range}-${variant.range}-${variant.variant}-${searchId}`,
        dxImplications: [],
        txImplications: [],
        molecularConsequences: [],
        searchId,
        isLoading: false,
        error: error instanceof Error ? error.message : 'Unknown error'
      };

      processedVariants.push(errorVariant);
    }
  }

  // Convert processed variants to cache format
  const cachedVariants = processedVariants.map(pv => ({
    id: pv.id,
    range: pv.range,
    sourceObservationId: pv.sourceObservationId,
    variant: pv.variant,
    variantType: pv.variantType,
    structural: pv.structural,
    genomicSourceClass: pv.genomicSourceClass,
    variantAlleleFrequency: pv.variantAlleleFrequency,
    dxImplications: pv.dxImplications,
    txImplications: pv.txImplications,
    molecularConsequences: pv.molecularConsequences
  }));

  // Cache the results for future use
  await cacheService.setCachedResults(range, subjectId, cachedVariants, experimentalTxImplications);

  console.log(`Cached results for ${range}`);

  return processedVariants;
};

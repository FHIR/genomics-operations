import os
import re
from collections import OrderedDict
from datetime import datetime
from itertools import groupby
from threading import Lock
from uuid import uuid4

import pyliftover
import pymongo
import requests
from flask import abort

from utilities.pyard import redux

# MongoDB Client URIs
FHIR_genomics_data_client_uri = f"mongodb+srv://readonly:{os.getenv('MONGODB_READONLY_PASSWORD')}@cluster0.8ianr.mongodb.net/FHIRGenomicsData"
utilities_data_client_uri = f"mongodb+srv://readonly:{os.getenv('MONGODB_READONLY_PASSWORD')}@cluster0.8ianr.mongodb.net/UtilitiesData"

# MongoDB Clients
client = pymongo.MongoClient(FHIR_genomics_data_client_uri)
utilities_client = pymongo.MongoClient(utilities_data_client_uri)

# Databases
db = client.FHIRGenomicsData
utilities_db = utilities_client.UtilitiesData

# Collections
patients_db = db.Patients
group_db = db.Group
variants_db = db.Variants
tests_db = db.Tests
genotypes_db = db.Genotypes
dxImplication_db = db.dxImplication
txImplication_db = db.txImplication
molCon_db = db.MolecConseq
beds = db.BEDs
phase_data = db.PhaseData

chromosomes_data = utilities_db.Chromosomes
genes_data = utilities_db.Genes
transcripts_data = utilities_db.Transcripts
exons_data = utilities_db.Exons
proteins_data = utilities_db.Proteins

# Liftover utilities
liftover_cache = {}
liftover_lock = Lock()


def get_liftover(from_db, to_db):
    key = from_db + "-" + to_db
    with liftover_lock:
        if key not in liftover_cache:
            liftover = pyliftover.LiftOver(from_db, to_db)
            liftover_cache[key] = liftover
        return liftover_cache[key]


# Constants
SVTYPE_TO_DNA_CHANGE_TYPE = {
    'CNV': ['SO:0001019', 'copy_number_variation'],
    'DUP': ['SO:1000035', 'duplication'],
    'INV': ['SO:1000036', 'inversion'],
    'DEL': ['SO:0000159', 'deletion'],
    'INS': ['SO:0000667', 'insertion']
}

DNA_CHANGE_TYPE_TO_CODE = {
    'SNV': 'SO:0001483',
    'MNV': 'SO:0002007',
    'INS': 'SO:0000667',
    'DEL': 'SO:0000159',
    'INV': 'SO:1000036',
    'DUP': 'SO:0001019',
    'CNV': 'SO:0001019',
    'delins': 'SO:1000032',
    'copy_number_variation': 'SO:0001019',
    'transcription_variant': 'SO:0001549',
    'haplotype': 'SO:0001024'
}

GENOMIC_SOURCE_CLASS_TO_CODE = {
    'GERMLINE': 'LA6683-2',
    'SOMATIC': 'LA6684-0'
}

GENOMIC_BUILD_TO_CODE = {
    'GRCh37': 'LA14029-5',
    'GRCh38': 'LA26806-2'
}

ALLELIC_STATE_TO_CODE = {
    'HETEROZYGOUS': 'LA6706-1',
    'HOMOZYGOUS': 'LA6705-3',
    'HEMIZYGOUS': 'LA6707-9'
}

CLIN_SIG_TO_CODE = {
    'Pathogenic': 'LA6668-3',
    'Likely pathogenic': 'LA26332-9',
    'Uncertain significance': 'LA26333-7',
    'Likely benign': 'LA26334-5',
    'Benign': 'LA6675-8'
}

OPERATOR_CODE_TO_OPERATOR = {
    'eq': '$eq',
    'ne': '$ne',
    'lt': '$lt',
    'gt': '$gt',
    'ge': '$gte',
    'le': '$lte',
    'sa': '$gte',
    'eb': '$lte'
}

SUPPORTED_GENE_SYSTEM_URLS = r'^https?:\/\/www\.genenames.org\/geneId$'
# SUPPORTED_FEATURE_CONSEQUENCE_SYSTEM_URLS = r'^http?:\/\/www\.sequenceontology.org\/$'
SUPPORTED_FEATURE_CONSEQUENCE_SYSTEM_URLS = 'http://sequenceontology.org'

SUPPORTED_DATE_FORMAT = '%Y-%m-%d'

SUPPORTED_GENOMIC_SOURCE_CLASSES = ['germline', 'somatic']

NCBI_VARIATION_SERVICES_BASE_URL = 'https://api.ncbi.nlm.nih.gov/variation/v0/'

CHROMOSOME_CSV_FILE = 'app/_Dict_Chromosome.csv'

# Utility Functions


def key_func(k):
    return k['CHROMOSOME']['RefSeq']


def is_overlapping(a, b):
    if b['RANGE']['L'] >= a['RANGE']['L'] and b['RANGE']['L'] <= a['RANGE']['H']:
        return True
    else:
        return False


def merge(arr):
    arr.sort(key=lambda x: x['RANGE']['L'])
    merged_list = []
    merged_list.append(arr[0])

    for i in range(1, len(arr)):
        pop_element = merged_list.pop()

        if is_overlapping(pop_element, arr[i]):
            pop_element['RANGE']['H'] = max(pop_element['RANGE']['H'], arr[i]['RANGE']['H'])
            merged_list.append(pop_element)
        else:
            merged_list.append(pop_element)
            merged_list.append(arr[i])

    return merged_list


def merge_ranges(ranges):
    ranges = sorted(ranges, key=key_func)

    merged_ranges = []

    for key, value in groupby(ranges, key_func):
        merged_ranges.extend(merge(list(value)))

    return merged_ranges


def get_hgvs_contextuals_url(hgvs):
    return f"{NCBI_VARIATION_SERVICES_BASE_URL}hgvs/{hgvs}/contextuals"


def get_spdi_all_equivalent_contextual_url(contextual_SPDI):
    return f'{NCBI_VARIATION_SERVICES_BASE_URL}spdi/{contextual_SPDI}/all_equivalent_contextual'


def get_spdi_canonical_representative_url(contextual_SPDI):
    return f'{NCBI_VARIATION_SERVICES_BASE_URL}spdi/{contextual_SPDI}/canonical_representative'


def build_spdi(seq_id, position, deleted_sequence, inserted_sequence):
    return f"{seq_id}:{position}:{deleted_sequence}:{inserted_sequence}"


def get_spdi_elements(response_object):
    return (response_object['seq_id'], response_object['position'], response_object['deleted_sequence'], response_object['inserted_sequence'])


def validate_subject(patient_id):
    if not patients_db.find_one({"patientID": patient_id}):
        abort(404, f"Patient ({patient_id}) not found.")


def get_group_members(group):
    if not group:
        return None

    record = group_db.find_one({"groupID": group.strip()})
    if not record:
        abort(404, f"Group ({group}) not found.")

    return set(record["memberID"])


def add_population_counts(parameter, patient_ids, group_members, includePatientList):
    if group_members is not None:
        patient_ids = set(patient_ids) & group_members
        denominator = len(group_members)
    else:
        denominator = patients_db.count_documents({})

    parameter["part"].append({
        "name": "numerator",
        "valueQuantity": {"value": len(patient_ids)}
    })

    parameter["part"].append({
        "name": "denominator",
        "valueQuantity": {"value": denominator}
    })

    if includePatientList:
        for patientID in sorted(patient_ids):
            parameter["part"].append({
                "name": "subject",
                "valueString": f"{patientID}"
            })


def get_variant(variant):
    variant = variant.strip()
    if variant.count(":") not in [1, 3]:
        abort(400, f'variant ({variant}) is not in the correct format(SPDI|HGVS)')

    variant = variant.lstrip()

    if variant.count(":") == 1:  # HGVS expression
        SPDIs = hgvs_2_contextual_SPDIs(variant)
        if not SPDIs:
            abort(400, f'Cannot normalize variant: {variant}')
        elif not SPDIs["GRCh37"] and not SPDIs["GRCh38"]:
            abort(400, f'Cannot normalize variant: {variant}')
        else:
            normalized_variant = {"variant": variant, "GRCh37": SPDIs["GRCh37"], "GRCh38": SPDIs["GRCh38"]}

    elif variant.count(":") == 3:  # SPDI expression
        SPDIs = SPDI_2_contextual_SPDIs(variant)
        if not SPDIs:
            abort(400, f'Cannot normalize variant: {variant}')
        elif not SPDIs["GRCh37"] and not SPDIs["GRCh38"]:
            abort(400, f'Cannot normalize variant: {variant}')
        else:
            normalized_variant = {"variant": variant, "GRCh37": SPDIs["GRCh37"], "GRCh38": SPDIs["GRCh38"]}
    else:
        abort(400, f'variant ({variant}) is not in the correct format(SPDI|HGVS)')

    return normalized_variant


def get_gene(gene):
    gene = gene.strip()
    gene_return = {'isSystem': False, 'gene': gene, 'system': None}
    if "|" in gene:
        if gene.count("|") == 1 and (re.match(SUPPORTED_GENE_SYSTEM_URLS, gene.rsplit('|')[0])):
            gene_system_url = gene.rsplit("|")[0]
            gene = gene.rsplit("|")[1]
            gene_return['isSystem'] = True
            gene_return['gene'] = gene
            gene_return['system'] = gene_system_url
        else:
            abort(400, f'gene ({gene}) is not in the correct format(codesystem|code)')

    return gene_return


def get_feature_consequence(feature_consequence):
    feature_consequence = feature_consequence.strip()
    feature_consequence_return = {'isSystem': False, 'feature_consequence': feature_consequence, 'system': None}
    if "|" in feature_consequence:
        # if feature_consequence.count("|") == 1 and (re.match(SUPPORTED_FEATURE_CONSEQUENCE_SYSTEM_URLS, feature_consequence.rsplit('|')[0])):
        if feature_consequence.count("|") == 1 and feature_consequence.rsplit('|')[0] == 'http://sequenceontology.org':
            feature_consequence_system_url = feature_consequence.rsplit("|")[0]
            feature_consequence = feature_consequence.rsplit("|")[1]
            feature_consequence_return['isSystem'] = True
            feature_consequence_return['feature_consequence'] = feature_consequence
            feature_consequence_return['system'] = feature_consequence_system_url
        else:
            abort(400, f'feature_consequence ({feature_consequence}) is not in the correct format(codesystem|code)')

    return feature_consequence_return


def get_haplotype(haplotype):
    haplotype = haplotype.strip()
    haplotype_return = {'isSystem': False, 'haplotype': haplotype, 'system': None, 'lgxHaplotype': None}
    try:
        haplotype_return['lgxHaplotype'] = redux(haplotype, "lgx")
    except Exception:
        haplotype_return['lgxHaplotype'] = None
    if "|" in haplotype:
        if "HTTP" in haplotype.split("|")[0].upper():
            haplotype_system_url = haplotype.split("|")[0]
            haplotype = haplotype.split("|", 1)[1]
            haplotype_return['isSystem'] = True
            haplotype_return['haplotype'] = haplotype
            haplotype_return['system'] = haplotype_system_url
            try:
                haplotype_return['lgxHaplotype'] = redux(haplotype, "lgx")
            except Exception:
                haplotype_return['lgxHaplotype'] = None

    return haplotype_return


def get_treatment(treatment):
    treatment = treatment.strip()
    treatment_return = {'isSystem': False, 'treatment': (treatment if not is_int(treatment) else int(treatment)), 'system': None}
    if "|" in treatment:
        if treatment.count("|") == 1:
            treatment_system_url = treatment.rsplit("|")[0]
            treatment = int(treatment.rsplit("|")[1])
            treatment_return['isSystem'] = True
            treatment_return['treatment'] = treatment
            treatment_return['system'] = treatment_system_url
        else:
            abort(400, f'treatment ({treatment}) is not in the correct format(codesystem|code)')

    return treatment_return


def get_condition(condition):
    condition = condition.strip()
    condition_return = {'isSystem': False, 'condition': condition, 'system': None}
    if "|" in condition:
        if condition.count("|") == 1:
            condition_system_url = condition.rsplit("|")[0]
            condition = condition.rsplit("|")[1]
            condition_return['isSystem'] = True
            condition_return['condition'] = condition
            condition_return['system'] = condition_system_url
        else:
            abort(400, f'condition ({condition}) is not in the correct format(codesystem|code)')

    return condition_return


def get_range(range):
    range = range.strip()

    ref_seq = range.split(':')[0]
    chrom = get_build_and_chrom_by_ref_seq(ref_seq)

    if chrom is None:
        abort(400, f'RefSeq({ref_seq}) is not valid')

    _range = list(map(int, range.split(':')[1].split('-')))

    if _range[0] > _range[1]:
        abort(400, f'Range start({_range[0]}) should be less than or equal to Range end({_range[1]})')

    chromosome = {'CHROM': chrom["chrom"], 'RefSeq': ref_seq}
    _range = {'L': _range[0], 'H': _range[1]}

    return {'CHROMOSOME': chromosome, 'BUILD': chrom["build"], 'RANGE': _range}


def get_lift_over_range(ranges):
    ranges_to_add = []
    for range in ranges:
        rse_other_build = lift_over(range['CHROMOSOME']['RefSeq'], range['RANGE']['L'], range['RANGE']['H'])
        if rse_other_build is not None:
            other_genomic_build = get_other_build(range["BUILD"])
            other_ref_seq = get_ref_seq_by_chrom_and_build(other_genomic_build, range['CHROMOSOME']['CHROM'])
            chromosome = {'CHROM': range['CHROMOSOME']['CHROM'], 'RefSeq': other_ref_seq}
            _range = {'L': rse_other_build["start"], 'H': rse_other_build["end"]}
            ranges_to_add.append({'CHROMOSOME': chromosome, 'BUILD': other_genomic_build, 'RANGE': _range})
    ranges.extend(ranges_to_add)


def get_variants(ranges, query):
    variants = []
    chromosome_to_ranges = []

    for range_ in ranges:
        temp_dict = {}

        chromosome = range_['CHROMOSOME']
        provided_genomic_build = range_['BUILD']
        _range = range_['RANGE']

        temp_dict["CHROM"] = chromosome['CHROM']
        temp_dict["RefSeq"] = chromosome['RefSeq']
        temp_dict["PGB"] = {"RefSeq": chromosome['RefSeq'], "BUILD": provided_genomic_build, "L": _range["L"], "H": _range["H"]}

        chromosome_to_ranges.append(temp_dict)

    for chrom in chromosome_to_ranges:
        variant_q = []
        genomic_builds = [chrom["PGB"]["BUILD"]]

        query["$and"] = []
        query["$and"].append({"SVTYPE": {"$exists": False}})
        query["$and"].append({"$expr": {"$gte": [{"$subtract": [{"$add": [{"$strLenCP": "$REF"}, "$POS"]}, "$POS"]}, 1]}})
        query["$and"].append({"$or": [
            {
                "$and": [
                    {"POS": {"$lte": chrom["PGB"]["L"]}},
                    {"$expr": {"$gt": [{"$add": [{"$strLenCP": "$REF"}, "$POS"]}, chrom["PGB"]["L"]]}}
                ]
            },
            {
                "$and": [
                    {"POS": {"$gte": chrom["PGB"]["L"]}},
                    {"POS": {"$lt": chrom["PGB"]["H"]}}
                ]
            }
        ]})
        query["$and"].append({"CHROM": {"$eq": chrom["CHROM"]}})

        query["genomicBuild"] = {"$in": genomic_builds}

        try:
            variant_q = variants_db.aggregate([{"$match": query}])
            variant_q = list(variant_q)
        except Exception as e:
            print(f"DEBUG: Error{e} under find_subject_variants query={query}")
            variant_q = []

        for variant in variant_q:
            if "SPDI" in variant:
                variants.append({'BUILD': chrom["PGB"]["BUILD"], 'SPDI': variant["SPDI"]})

    del query["genomicBuild"]
    del query["$and"]

    return variants


def get_date(dateRange):
    dateRange = dateRange.strip()

    operator_code = dateRange[:2]

    operator = OPERATOR_CODE_TO_OPERATOR[operator_code]
    date_ = datetime.strptime(dateRange[2:], SUPPORTED_DATE_FORMAT)

    return {'OPERATOR': operator, 'DATE': date_}


def get_genomic_source_class(genomic_source_class):
    genomic_source_class = genomic_source_class.strip()

    if (genomic_source_class.lower() not in SUPPORTED_GENOMIC_SOURCE_CLASSES):
        abort(400, "Genomic Source Class must be either 'germline' or 'somatic'")

    return genomic_source_class.lower()


def is_int(string):
    try:
        int(string)
        return True
    except ValueError:
        return False


def get_genomics_build_presence(query):
    genomics_build_presence = {"GRCh37": False, "GRCh38": False}

    query["genomicBuild"] = "GRCh37"
    if variants_db.find_one(query):
        genomics_build_presence["GRCh37"] = True

    query["genomicBuild"] = "GRCh38"
    if variants_db.find_one(query):
        genomics_build_presence["GRCh38"] = True

    query.pop("genomicBuild")

    return genomics_build_presence


def get_genomics_build_presence_tests_db(query):
    genomics_build_presence = {"GRCh37": False, "GRCh38": False}

    query["genomicBuild"] = "GRCh37"
    if tests_db.find_one(query):
        genomics_build_presence["GRCh37"] = True

    query["genomicBuild"] = "GRCh38"
    if tests_db.find_one(query):
        genomics_build_presence["GRCh38"] = True

    query.pop("genomicBuild")

    return genomics_build_presence


def get_chromosome_to_ranges(ranges, genomics_build_presence):
    chromosome_to_ranges = []

    if ranges:
        for range_ in ranges:
            temp_dict = {}

            chromosome = range_['CHROMOSOME']
            _range = range_['RANGE']

            provided_genomic_build = get_build_and_chrom_by_ref_seq(chromosome['RefSeq'])["build"]
            other_genomic_build = get_other_build(provided_genomic_build)

            temp_dict["CHROM"] = chromosome['CHROM']
            temp_dict["RefSeq"] = chromosome['RefSeq']
            temp_dict["PGB"] = {"RefSeq": chromosome['RefSeq'], "BUILD": provided_genomic_build, "L": _range["L"], "H": _range["H"]}

            if (genomics_build_presence is None or genomics_build_presence[other_genomic_build]):
                rse_other_build = lift_over(chromosome['RefSeq'], _range["L"], _range["H"])

                if rse_other_build is None:
                    abort(422, f"Failed LiftOver ({chromosome['RefSeq']}:{_range['L']}-{_range['H']})")
                else:
                    other_ref_seq = get_ref_seq_by_chrom_and_build(other_genomic_build, chromosome['CHROM'])
                    temp_dict["OGB"] = {"RefSeq": other_ref_seq, "BUILD": other_genomic_build, "L": rse_other_build["start"], "H": rse_other_build["end"]}

            else:
                temp_dict["OGB"] = None

            chromosome_to_ranges.append(temp_dict)

    return chromosome_to_ranges


def build_matched_range_clause(chrom, match):
    """
    Position clause for one entry of get_chromosome_to_ranges(), pairing each range with its own build:
    a record matches the provided range (PGB) only if it is in that build, and the lifted range (OGB)
    only if it is in the other build.

    Ranges and records are zero-based, half-open ([L, H) and [POS, END)), per the HL7 Genomics
    Reporting operations ("a variant at position X intersects the X..Y range, a variant at position Y does not").
    match:
      "intersect-simple"     - simple variant overlaps the range (end taken as POS + len(REF))
      "intersect-structural" - structural variant overlaps the range
      "subsume"              - structural variant covers the whole range
    """
    branches = []
    for build_range in (chrom["PGB"], chrom.get("OGB")):
        if build_range is None:
            continue
        low, high = build_range["L"], build_range["H"]
        if match == "intersect-simple":
            position = [{"POS": {"$lt": high}},
                        {"$expr": {"$gt": [{"$add": [{"$strLenCP": "$REF"}, "$POS"]}, low]}}]
        elif match == "intersect-structural":
            position = [{"POS": {"$lt": high}}, {"END": {"$gt": low}}]
        elif match == "subsume":
            position = [{"POS": {"$lte": low}}, {"END": {"$gte": high}}]
        else:
            raise ValueError(f"Unknown range match type: {match}")
        branches.append({"$and": [{"genomicBuild": {"$eq": build_range["BUILD"]}}] + position})

    return {"$or": branches}


def get_dna_chg(svtype):
    dna_chg = SVTYPE_TO_DNA_CHANGE_TYPE.get(svtype.upper())
    return {"CODE": dna_chg[0], "DISPLAY": dna_chg[1]}


def get_copy_number(cn):
    """CN may be stored as an int or as a single-item list (e.g. [10]); return an int, or None."""
    if isinstance(cn, list):
        cn = cn[0] if len(cn) == 1 else None
    try:
        return int(cn)
    except (TypeError, ValueError):
        return None


def create_fhir_variant_resource(record, ref_seq, subject):
    vid = f"dv-{str(record['_id'])}"

    resource = OrderedDict()
    resource["resourceType"] = "Observation"
    resource["id"] = vid
    resource["meta"] = {"profile": [
                        "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/variant"]}
    resource["status"] = "final"
    resource["category"] = [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                         "code": "laboratory"}]},
                            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074",
                                         "code": "GE"}]}]
    resource["code"] = {"coding": [{"system": "http://loinc.org",
                                   "code": "69548-6",
                                    "display": "Genetic variant assessment"}]}
    resource["subject"] = {"reference": f"Patient/{subject}"}
    resource["valueCodeableConcept"] = {"coding": [{"system": "http://loinc.org",
                                                    "code": "LA9633-4",
                                                    "display": "present"}]}

    resource["component"] = []

    if 'SVTYPE' in record:
        dna_chg = get_dna_chg(record['SVTYPE'])
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "48019-4",
                                                           "display": "DNA Change Type"}]},
                                      "valueCodeableConcept": {"coding": [{"system": "http://sequenceontology.org",
                                                                           "code": f"{dna_chg['CODE']}",
                                                                           "display": f"{dna_chg['DISPLAY']}"}]}})

    # Genomic Source Class
    if 'genomicSourceClass' in record and record['genomicSourceClass'].upper() in ['GERMLINE', 'SOMATIC']:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "48002-0",
                                                           "display": "Genomic Source Class"}]},
                                      "valueCodeableConcept": {"coding": [{"system": "http://loinc.org",
                                                                           "code": f"{GENOMIC_SOURCE_CLASS_TO_CODE[record['genomicSourceClass'].upper()]}",
                                                                           "display": f"{record['genomicSourceClass']}"}]}})

    # Genomic reference sequence ID
    resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                       "code": "48013-7",
                                                       "display": "Genomic reference sequence ID"}]},
                                  "valueCodeableConcept": {"coding": [{"system": "http://www.ncbi.nlm.nih.gov/nuccore",
                                                                       "code": ref_seq}]}})

    # Allelic State
    if "allelicState" in record and (('SVTYPE' not in record) or ('SVTYPE' in record and 'genomicSourceClass' in record and record['SVTYPE'] in ['DUP', 'DEL', 'INV', 'INS'] and record['genomicSourceClass'].lower() == 'germline')):
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "53034-5",
                                                           "display": "Allelic state"}]},
                                      "valueCodeableConcept": {"coding": [{"system": "http://loinc.org",
                                                                           "code": f"{ALLELIC_STATE_TO_CODE[record['allelicState'].upper()]}",
                                                                           "display": record["allelicState"]}]}})

    # Variation Code
    if "SPDI" in record:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "81252-9",
                                                           "display": "Discrete genetic variant"}]},
                                      "valueCodeableConcept": {"coding": [{"system": "https://api.ncbi.nlm.nih.gov/variation/v0/",
                                                                           "code": record["SPDI"],
                                                                           "display": record["SPDI"]}]}})

    # Allelic Frequency
    if ('SVTYPE' not in record):
        try:
            allelic_frequency = record["allelicFrequency"]
            resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                               "code": "81258-6",
                                                               "display": "Sample VAF"}]},
                                          "valueQuantity": {"value": allelic_frequency,
                                                            "unit": "relative frequency of a particular allele in the specimen",
                                                            "system": "http://unitsofmeasure.org",
                                                            "code": "1"}})
        except Exception as e:
            print(f"DEBUG: Error calculating Allelic Frequency - {e}")

    # Copy Number
    copy_number = get_copy_number(record.get('CN'))
    if (('SVTYPE' in record) and (record['SVTYPE'] in ['CNV', 'DUP', 'DEL']) and copy_number is not None):
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "82155-3",
                                                           "display": "Genomic Structural Variant copy Number"}]},
                                      "valueQuantity": {"value": copy_number,
                                                        "system": "http://unitsofmeasure.org",
                                                        "code": "1"}})

    # Genomic Ref Allele ID
    resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                           "code": "69547-8",
                                                       "display": "Genomic Ref allele [ID]"}]},
                                  "valueString": f"{record['REF']}"})

    # Genomic Alt Allele ID
    if ((('SVTYPE' not in record) or ('SVTYPE' in record and record['SVTYPE'] in ['INS'])) and ('ALT' in record) and (record['ALT'].isalpha())):
        alt = record['ALT']
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "69551-0",
                                                           "display": "Genomic Alt allele [ID]"}]},
                                      "valueString": f"{alt}"})

    # Genomic Coord System
    resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                       "code": "92822-6",
                                                       "display": "Genomic coord system"}]},
                                  "valueCodeableConcept": {"coding": [{"system": "http://loinc.org",
                                                                       "code": "LA30100-4",
                                                                       "display": "0-based interval counting"}]}})

    # Variant Exact Start and End
    if 'SVTYPE' not in record:
        exact_start = record["POS"]
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "81254-5",
                                                           "display": "Variant exact start-end"}]},
                                      "valueRange": {"low": {"value": exact_start}}})

    # Variant Outer/Inner Start and End
    if 'SVTYPE' in record:
        inner_start = outer_start = record['POS']
        inner_end = outer_end = record['END']
        if 'CIPOS' in record:
            inner_start = record['POS'] + abs(record['CIPOS'][1])
            outer_start = record['POS'] - abs(record['CIPOS'][0])
        if 'CIEND' in record:
            inner_end = record['END'] - abs(record['CIEND'][0])
            outer_end = record['END'] + abs(record['CIEND'][1])

        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org", "code": "81301-4", "display": "Variant outer start-end"}]},
                                     "valueRange": {"low": {"value": outer_start}, "high": {"value": outer_end}}})

        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org", "code": "81302-2", "display": "Variant inner start-end"}]},
                                     "valueRange": {"low": {"value": inner_start}, "high": {"value": inner_end}}})

    # Variant population allele frequency
    if 'popAlleleFreq' in record:
        resource["component"].append({"code": {"coding": [{
            "system": "http://loinc.org",
            "code": "92821-8",
            "display": "Allelic frequency in Population"
        }]},
            "valueQuantity": {"value": record['popAlleleFreq'],
                              "system": "http://unitsofmeasure.org",
                              "code": "1"}})
    return resource


def create_dx_implication_profile(implication, subject, vids):
    resource = OrderedDict()
    resource["resourceType"] = "Observation"
    resource["id"] = "dv-" + str(implication['_id'])
    resource["meta"] = {"profile": [
                        "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/diagnostic-implication"]}
    resource["status"] = "final"
    resource["category"] = [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                         "code": "laboratory"}]},
                            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074",
                                         "code": "GE"}]}]
    resource["code"] = {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                   "code": "diagnostic-implication"}]}
    resource["subject"] = {"reference": f"Patient/{subject}"}
    if len(vids) > 0:
        resource["derivedFrom"] = []
        for vid in vids:
            resource["derivedFrom"].append({"reference": f"Observation/dv-{vid}"})

    resource["component"] = []

    if implication['clinicalSignificance'] in CLIN_SIG_TO_CODE.keys():
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "53037-8",
                                                           "display": "Genetic variation clinical significance [Imp]"}]},
                                      "valueCodeableConcept": {"coding": [{"system": "http://loinc.org",
                                                                           "code": f"{CLIN_SIG_TO_CODE[implication['clinicalSignificance']]}",
                                                                           "display": f"{implication['clinicalSignificance']}"}]}})
    else:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "53037-8",
                                                           "display": "Genetic variation clinical significance [Imp]"}]},
                                      "valueCodeableConcept": {"text": f"{implication['clinicalSignificance']}"}})

    for predicted_phenotype in implication["predictedPhenotype"]:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "81259-4",
                                                           "display": "Associated phenotype"}]},
                                      "valueCodeableConcept": {"coding": [{"system": f"{predicted_phenotype['system']}",
                                                                           "code": f"{predicted_phenotype['code']}",
                                                                           "display": f"{predicted_phenotype['display']}"}]}})

    resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                       "code": "93044-6",
                                                       "display": "Level of evidence"}]},
                                  "valueCodeableConcept": {"text": f"{implication['evidenceLevel']}"}})

    return resource


def create_molecular_consequence_profile(molecular_consequence, subject, vids):
    resource = OrderedDict()
    resource["resourceType"] = "Observation"
    resource["id"] = "dv-" + str(molecular_consequence['_id'])
    resource["meta"] = {"profile": [
                        "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/molecular-consequence"]}
    resource["status"] = "final"
    resource["category"] = [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                         "code": "laboratory"}]},
                            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074",
                                         "code": "GE"}]}]
    resource["code"] = {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                   "code": "molecular-consequence"}]}
    resource["subject"] = {"reference": f"Patient/{subject}"}
    if len(vids) > 0:
        resource["derivedFrom"] = []
        for vid in vids:
            resource["derivedFrom"].append({"reference": f"Observation/dv-{vid}"})

    resource["component"] = []

    # Empty values are left out: FHIR doesn't allow empty strings
    if molecular_consequence.get('cHGVS'):
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "48004-6",
                                                           "display": "DNA change (c.HGVS)"}]},
                                      "valueCodeableConcept": {"coding": [{"system": "http://varnomen.hgvs.org",
                                                                           "code": f"{molecular_consequence['cHGVS']}"}],
                                                               "text": f"{molecular_consequence['cHGVS']}"}})

    if molecular_consequence.get('transcriptRefSeq'):
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "51958-7",
                                                           "display": "Transcript reference sequence [ID]"}]},
                                      "valueCodeableConcept": {"text": f"{molecular_consequence['transcriptRefSeq']}"}})

    if molecular_consequence.get('pHGVS'):
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "48005-3",
                                                           "display": "Amino acid change (pHGVS)"}]},
                                      "valueCodeableConcept": {"coding": [{"system": "http://varnomen.hgvs.org",
                                                                           "code": f"{molecular_consequence['pHGVS']}"}],
                                                               "text": f"{molecular_consequence['pHGVS']}"}})

    for feature_consequence in molecular_consequence["featureConsequence"]:
        resource["component"].append({"code": {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                                           "code": "feature-consequence",
                                                           "display": "Feature Consequence"}]},
                                      "valueCodeableConcept": {"coding": [{"system": f"{feature_consequence['system']}",
                                                                           "code": f"{feature_consequence['code']}",
                                                                           "display": f"{feature_consequence['display']}"}]}})

    if 'functionalEffect' in molecular_consequence:
        for functionalEffect in molecular_consequence["functionalEffect"]:
            resource["component"].append({"code": {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                                               "code": "functional-effect",
                                                               "display": "Functional Effect"}]},
                                          "valueCodeableConcept": {"coding": [{"system": f"{functionalEffect['system']}",
                                                                               "code": f"{functionalEffect['code']}",
                                                                               "display": f"{functionalEffect['display']}"}]}})

    if 'impact' in molecular_consequence:
        resource["interpretation"] = [{"text": molecular_consequence['impact']}]

    if molecular_consequence.get('source'):  # the annotation tool, e.g. VEP or snpEff
        resource["method"] = {"text": molecular_consequence['source']}

    return resource


def create_tx_implication_profile_civic(implication, subject, vids):
    resource = OrderedDict()
    resource["resourceType"] = "Observation"
    resource["id"] = "dv-" + str(implication['_id'])
    resource["meta"] = {"profile": [
                        "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/therapeutic-implication"]}
    resource["status"] = "final"
    resource["category"] = [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                         "code": "laboratory"}]},
                            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074",
                                         "code": "GE"}]}]
    resource["code"] = {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                   "code": "therapeutic-implication"}]}
    resource["subject"] = {"reference": f"Patient/{subject}"}
    if len(vids) > 0:
        resource["derivedFrom"] = []
        for vid in vids:
            resource["derivedFrom"].append({"reference": f"Observation/dv-{vid}"})

    resource["component"] = []

    for ptc in implication['phenotypicTreatmentContext']:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "81259-4",
                                                           "display": "Associated phenotype"}]},
                                      "valueCodeableConcept": {"coding": [{"system": f"{ptc['system']}",
                                                                           "code": f"{ptc['code']}",
                                                                           "display": f"{ptc['display']}"}]}})

    if 'evidenceLevel' in implication and implication['evidenceLevel']:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "93044-6",
                                                           "display": "Level of evidence"}]},
                                      "valueCodeableConcept": {"text": f"{implication['evidenceLevel']}"}})

    for med in implication['medicationAssessed']:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "51963-7",
                                                           "display": "Medication assessed [ID]"}]},
                                      "valueCodeableConcept": {"coding": [{"system": f"{med['system']}",
                                                                           "code": f"{med['code']}",
                                                                           "display": f"{med['display']}"}]}})

    resource["component"].append({"code": {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                                       "code": "therapeutic-implication",
                                                       "display": "Therapeutic Implication"}]},
                                  "valueCodeableConcept": {"text": implication['predictedImplication']}})

    if isinstance(implication.get('expression'), dict) and implication['expression'].get('name'):
        resource["interpretation"] = [{"text": implication['expression']['name']}]

    return resource


def create_tx_implication_profile_pharmgkb(implication, subject, gids):
    resource = OrderedDict()
    resource["resourceType"] = "Observation"
    resource["id"] = "dv-" + str(implication['_id'])
    resource["meta"] = {"profile": [
                        "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/therapeutic-implication"]}
    resource["status"] = "final"
    resource["category"] = [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                         "code": "laboratory"}]},
                            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074",
                                         "code": "GE"}]}]
    resource["code"] = {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                   "code": "therapeutic-implication"}]}
    resource["subject"] = {"reference": f"Patient/{subject}"}
    if len(gids) > 0:
        resource["derivedFrom"] = []
        for gid in gids:
            resource["derivedFrom"].append({"reference": f"Observation/dv-{gid}"})

    resource["component"] = []

    resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                       "code": "93044-6",
                                                       "display": "Level of evidence"}]},
                                  "valueCodeableConcept": {"text": f"{implication['evidenceLevel']}"}})

    for med in implication['medicationAssessed']:
        resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                           "code": "51963-7",
                                                           "display": "Medication assessed [ID]"}]},
                                      "valueCodeableConcept": {"coding": [{"system": f"{med['system']}",
                                                                           "code": f"{med['code']}",
                                                                           "display": f"{med['display']}"}]}})

    resource["component"].append({"code": {"coding": [{"system": "http://hl7.org/fhir/uv/genomics-reporting/CodeSystem/tbd-codes-cs",
                                                       "code": "therapeutic-implication",
                                                       "display": "Therapeutic Implication"}]},
                                  "valueCodeableConcept": {"text": implication['predictedImplication']}})

    return resource


def create_genotype_profile(genotype, subject, gids):
    resource = OrderedDict()
    resource["resourceType"] = "Observation"
    resource["id"] = "dv-" + str(genotype['_id'])
    resource["meta"] = {"profile": [
                        "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/genotype"]}
    resource["status"] = "final"
    resource["category"] = [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                         "code": "laboratory"}]},
                            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074",
                                         "code": "GE"}]}]
    resource["code"] = {"coding": [{"system": "http://loinc.org",
                                    "code": "84413-4",
                                    "display": "Genotype display name"}]}

    resource["valueCodeableConcept"] = {"coding": [{"system": f"{genotype['genotypeCodeSystem']}",
                                                    "code": f"{genotype['genotypeCode']}",
                                                    "display": f"{genotype['genotypeDesc']}"}]}

    resource["subject"] = {
        "reference": f"Patient/{subject}"
    }

    resource["component"] = []
    resource["component"].append({"code": {"coding": [{"system": "http://loinc.org",
                                                       "code": "48018-6",
                                                       "display": "Gene studied [ID]"}]},

                                  "valueCodeableConcept": {"coding": [{"system": "http://www.genenames.org/geneId",
                                                                       "code": f"{genotype['geneCode']}",
                                                                       "display": f"{genotype['geneDesc']}"}]}})

    return resource


def create_sequence_phase_relationship(subject, sequence_phase_data):
    resource = OrderedDict()
    resource["resourceType"] = "Observation"
    resource["id"] = f"sid-{str(sequence_phase_data['_id'])}"
    resource["meta"] = {"profile": [
                        "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/sequence-phase-relationship"]}
    resource["status"] = "final"
    resource["category"] = [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                         "code": "laboratory"}]},
                            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074",
                                         "code": "GE"}]}]
    resource["code"] = {"coding": [{"system": "http://loinc.org",
                                    "code": "82120-7",
                                    "display": "Allelic phase"}]}
    resource["subject"] = {"reference": f"Patient/{subject}"}
    resource["valueCodeableConcept"] = {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/sequence-phase-relationship-cs",
                                        "code": sequence_phase_data["phase"],
                                                    "display": sequence_phase_data["phase"]}]}
    resource["derivedFrom"] = [{"reference": f"Observation/dv-{sequence_phase_data['variantID1']}"},
                               {"reference": f"Observation/dv-{sequence_phase_data['variantID2']}"}]

    return resource


def get_sequence_phase_data(patient_id):
    try:
        results = phase_data.aggregate([{'$match': {"patientID": {"$eq": patient_id}}}])
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under get_sequence_phase_data(patient_id={patient_id})")
        results = []

    return results


def lift_over(ref_seq, start, end):
    try:
        start = int(start)
        end = int(end)
    except ValueError:
        return None

    tempDict = get_build_and_chrom_by_ref_seq(ref_seq)
    if tempDict:
        chrom = tempDict['chrom']
        build = tempDict['build']
    else:
        return None

    # convert build37 to build38
    if build == 'GRCh37':
        new_ref_seq = get_ref_seq_by_chrom_and_build('GRCh38', chrom)
        lo_b37_to_b38 = get_liftover('hg19', 'hg38')
        new_coor = lo_b37_to_b38.convert_coordinate(chrom, start, '+')
        if len(new_coor) != 1 or chrom != new_coor[0][0]:
            return None
        else:
            new_start = new_coor[0][1]
        new_coor = lo_b37_to_b38.convert_coordinate(chrom, end, '+')
        if len(new_coor) != 1 or chrom != new_coor[0][0]:
            return None
        else:
            new_end = new_coor[0][1]
        if new_start > new_end:
            return None
        else:
            return {"refSeq": new_ref_seq, "start": new_start, "end": new_end}

    # convert build38 to build37
    elif build == 'GRCh38':
        new_ref_seq = get_ref_seq_by_chrom_and_build('GRCh37', chrom)
        lo_b38_to_b37 = get_liftover('hg38', 'hg19')
        new_coor = lo_b38_to_b37.convert_coordinate(chrom, start, '+')
        if len(new_coor) != 1 or chrom != new_coor[0][0]:
            return None
        else:
            new_start = new_coor[0][1]
        new_coor = lo_b38_to_b37.convert_coordinate(chrom, end, '+')
        if len(new_coor) != 1 or chrom != new_coor[0][0]:
            return None
        else:
            new_end = new_coor[0][1]
        if new_start > new_end:
            return None
        else:
            return {"refSeq": new_ref_seq, "start": new_start, "end": new_end}
    else:
        return None


def get_build_and_chrom_by_ref_seq(ref_seq):
    chrom_data = chromosomes_data.find_one({'$or': [{'build37RefSeq': {'$eq': ref_seq}}, {'build38RefSeq': {'$eq': ref_seq}}]})

    if chrom_data:
        if chrom_data['build37RefSeq'] == ref_seq:
            return {"chrom": chrom_data['chr'], "build": 'GRCh37'}
        else:
            return {"chrom": chrom_data['chr'], "build": 'GRCh38'}

    return None


def get_ref_seq_by_chrom_and_build(build, chrom):
    chrom_data = chromosomes_data.find_one({'chr': {'$eq': chrom}})

    if chrom_data:
        if build == 'GRCh37':
            return chrom_data['build37RefSeq']
        if build == 'GRCh38':
            return chrom_data['build38RefSeq']

    return None


def get_other_build(build):
    return "GRCh37" if build == 'GRCh38' else "GRCh38"


def get_intersected_regions(bed_id, build, chrom, start, end, intersected_regions):
    try:
        result = beds.aggregate([
            {"$match": {"$and": [{"BedID": {"$eq": bed_id}},
                                 {"BED.Chromosome": {"$eq": chrom}},
                                 {'$or': [
                                     {"$and": [
                                         {"BED.Start": {"$gte": start}},
                                         {"BED.Start": {"$lte": end}}
                                     ]},
                                     {"$and": [
                                         {"BED.Start": {"$lte": start}},
                                         {"BED.End": {"$gte": start}}
                                     ]}]}]}},
            {"$unwind": "$BED"},
            {"$match": {"$and": [{"BED.Chromosome": {"$eq": chrom}},
                                 {'$or': [
                                     {"$and": [
                                         {"BED.Start": {"$gte": start}},
                                         {"BED.Start": {"$lte": end}}
                                     ]},
                                     {"$and": [
                                         {"BED.Start": {"$lte": start}},
                                         {"BED.End": {"$gte": start}}
                                     ]}]}]}},
            {"$group": {"_id": "$BedID", "BED": {"$push": "$$ROOT.BED"}}}])

        result = list(result)
    except Exception as e:
        print(f"DEBUG: Error({e}) under get_intersected_regions(bed_id={bed_id}, build={build}, chrom={chrom}, start={start}, end={end}, intersected_regions={intersected_regions})")
        result = []

    if result:
        result = result[0]["BED"]

        for csePair in result:
            ref_seq = get_ref_seq_by_chrom_and_build(build, csePair["Chromosome"])
            intersected_regions.append(f'{ref_seq}:{max(start, csePair["Start"])}-{min(end, csePair["End"])}')


def hgvs_2_contextual_SPDIs(hgvs):

    # convert hgvs to contextualSPDI
    url = get_hgvs_contextuals_url(hgvs)
    headers = {'Accept': 'application/json'}

    r = requests.get(url, headers=headers)
    if r.status_code != 200:
        return False

    response = r.json()
    raw_data = response['data']
    raw_SPDI = raw_data['spdis'][0]

    seq_id, position, deleted_sequence, inserted_sequence = get_spdi_elements(raw_SPDI)

    contextual_SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)

    # convert contextualSPDI to build37 and build38 contextual SPDIs
    url = get_spdi_all_equivalent_contextual_url(contextual_SPDI)
    headers = {'Accept': 'application/json'}

    r = requests.get(url, headers=headers)
    if r.status_code != 200:
        return False

    response = r.json()
    raw_SPDI_List = response['data']['spdis']

    b37SPDI = None
    b38SPDI = None
    for item in raw_SPDI_List:
        if item['seq_id'].startswith("NC_"):
            temp = get_build_and_chrom_by_ref_seq(item['seq_id'])
            if temp:
                seq_id, position, deleted_sequence, inserted_sequence = get_spdi_elements(item)

                if temp['build'] == 'GRCh37':
                    b37SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)
                elif temp['build'] == 'GRCh38':
                    b38SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)
            else:
                return False

    return {"GRCh37": b37SPDI, "GRCh38": b38SPDI}


def hgvs_2_canonical_SPDI(hgvs):

    # convert hgvs to contextualSPDI
    url = get_hgvs_contextuals_url(hgvs)
    headers = {'Accept': 'application/json'}

    r = requests.get(url, headers=headers)
    if r.status_code != 200:
        return False

    response = r.json()
    raw_data = response['data']
    raw_SPDI = raw_data['spdis'][0]

    seq_id, position, deleted_sequence, inserted_sequence = get_spdi_elements(raw_SPDI)

    contextual_SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)

    # convert contextualSPDI to canonical SPDI
    url = get_spdi_canonical_representative_url(contextual_SPDI)
    headers = {'Accept': 'application/json'}

    r = requests.get(url, headers=headers)
    if r.status_code != 200:
        return False

    response = r.json()
    raw_SPDI = response['data']

    seq_id, position, deleted_sequence, inserted_sequence = get_spdi_elements(raw_SPDI)

    canonical_SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)

    return {"canonicalSPDI": canonical_SPDI}


def SPDI_2_contextual_SPDIs(spdi):
    url = get_spdi_all_equivalent_contextual_url(spdi)
    headers = {'Accept': 'application/json'}

    r = requests.get(url, headers=headers)
    if r.status_code != 200:
        return False

    response = r.json()
    raw_SPDI_List = response['data']['spdis']

    b37SPDI = None
    b38SPDI = None
    for item in raw_SPDI_List:
        if item['seq_id'].startswith("NC_"):
            temp = get_build_and_chrom_by_ref_seq(item['seq_id'])
            if temp:
                seq_id, position, deleted_sequence, inserted_sequence = get_spdi_elements(item)

                if temp['build'] == 'GRCh37':
                    b37SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)
                elif temp['build'] == 'GRCh38':
                    b38SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)
            else:
                return False

    return {"GRCh37": b37SPDI, "GRCh38": b38SPDI}


def SPDI_2_canonical_SPDI(spdi):
    url = get_spdi_canonical_representative_url(spdi)
    headers = {'Accept': 'application/json'}

    r = requests.get(url, headers=headers)
    if r.status_code != 200:
        return False

    response = r.json()
    raw_SPDI = response['data']

    seq_id, position, deleted_sequence, inserted_sequence = get_spdi_elements(raw_SPDI)

    canonical_SPDI = build_spdi(seq_id, position, deleted_sequence, inserted_sequence)

    return {"canonicalSPDI": canonical_SPDI}


def query_clinvar_by_variants(normalized_variant_list, code_list, query, population=False):
    variant_list = []
    for item in normalized_variant_list:
        if "GRCh37" in item:
            variant_list.append(item["GRCh37"])
        if "GRCh38" in item:
            variant_list.append(item["GRCh38"])

    pipeline_part = [{'$match': {'$expr': {'$and': [{'$or': [{'$eq': ['$b37SPDI', '$$mySPDI']},
                                                             {'$eq': ['$b38SPDI', '$$mySPDI']}]}]}}},
                     {'$addFields': {}}]
    if code_list != []:
        pipeline_part.append({'$match': {'$or': []}})
        or_query = []
        for condition in code_list:
            if condition['isSystem']:
                or_query.append({'$and': [{'predictedPhenotype.code': {'$eq': condition['condition']}}, {'predictedPhenotype.system': {'$eq': condition['system']}}]})
            else:
                or_query.append({'$or': [
                    {'predictedPhenotype.code': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}},
                    {'predictedPhenotype.display': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}}
                ]})
        pipeline_part[-1]['$match']['$or'] = or_query
        pipeline_part.append({"$unwind": "$predictedPhenotype"})
        pipeline_part.append({'$match': {'$or': or_query}})
        pipeline_part.append({"$group": {"_id": "$_id",
                                         "variationID": {
                                             "$first": "$$ROOT.variationID"
                                         },
                                         "b37SPDI": {
                                             "$first": "$$ROOT.b37SPDI"
                                         },
                                         "b38SPDI": {
                                             "$first": "$$ROOT.b38SPDI"
                                         },
                                         "evidenceLevel": {
                                             "$first": "$$ROOT.evidenceLevel"
                                         },
                                         "clinicalSignificance": {
                                             "$first": "$$ROOT.clinicalSignificance"
                                         },
                                         "predictedPhenotype": {
                                             "$push": "$$ROOT.predictedPhenotype"
                                         }}})

    query['SPDI'] = {'$in': variant_list}

    query_string = [{'$match': query},
                    {'$lookup': {'from': 'dxImplication', 'let': {'mySPDI': '$SPDI'}, 'pipeline': pipeline_part,
                                 'as': 'dxImplicationMatches'}},
                    {'$addFields': {}},
                    {'$match': {'dxImplicationMatches': {'$exists': True, '$not': {'$size': 0}}}}]

    if population:
        query_string.append({'$group': {'_id': '$patientID'}})

    try:
        results = variants_db.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under query_clinvar_by_variants(normalized_variant_list={normalized_variant_list}, code_list={code_list}, query={query}, population={population})")
        results = []

    query_results = []

    for item in results:
        item["UUID"] = str(uuid4())
        query_results.append(item)

    return query_results


def query_clinvar_by_condition(code_list, query):
    condition_query = {'$or': []}

    or_query = []
    for condition in code_list:
        if condition['isSystem']:
            or_query.append({'$and': [{'predictedPhenotype.code': {'$eq': condition['condition']}}, {'predictedPhenotype.system': {'$eq': condition['system']}}]})
        else:
            or_query.append({'$or': [
                {'predictedPhenotype.code': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}},
                {'predictedPhenotype.display': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}}
            ]})

    condition_query['$or'] = or_query

    query_string = [
        {'$match': condition_query},
        {"$unwind": "$predictedPhenotype"},
        {'$match': {'$or': or_query}},
        {"$group": {"_id": "$_id",
                    "variationID": {
                        "$first": "$$ROOT.variationID"
                    },
                    "b37SPDI": {
                        "$first": "$$ROOT.b37SPDI"
                    },
                    "b38SPDI": {
                        "$first": "$$ROOT.b38SPDI"
                    },
                    "evidenceLevel": {
                        "$first": "$$ROOT.evidenceLevel"
                    },
                    "clinicalSignificance": {
                        "$first": "$$ROOT.clinicalSignificance"
                    },
                    "predictedPhenotype": {
                        "$push": "$$ROOT.predictedPhenotype"
                    }}},
        {'$lookup': {'from': 'Variants', 'let': {'b37SPDI': '$b37SPDI', 'b38SPDI': '$b38SPDI'},
                     'pipeline': [{'$match': query},
                                  {'$addFields': {}},
                                  {'$match': {'$expr': {'$and': [{'$or': [
                                      {'$eq': ['$SPDI', '$$b37SPDI']},
                                      {'$eq': ['$SPDI', '$$b38SPDI']}
                                  ]}]}}},
                                  {'$addFields': {}}],
                     'as': 'patientMatches'}},
        {'$addFields': {}},
        {'$match': {'patientMatches': {'$exists': True, '$not': {'$size': 0}}}}
    ]

    try:
        results = dxImplication_db.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under query_clinvar_by_condition(code_list={code_list}, query={query})")
        results = []

    query_results = []

    for item in results:
        for match in item["patientMatches"]:
            match["UUID"] = str(uuid4())
        query_results.append(item)

    return query_results


def query_CIVIC_by_variants(normalized_variant_list, code_list, treatment_list, query, population=False):
    variant_list = []
    for item in normalized_variant_list:
        if "GRCh37" in item:
            variant_list.append(item["GRCh37"])
        if "GRCh38" in item:
            variant_list.append(item["GRCh38"])

    pipeline_part = [{'$match': {'$expr': {'$and': [{'$or': [{'$eq': ['$b37SPDI', '$$mySPDI']},
                                                             {'$eq': ['$b38SPDI', '$$mySPDI']}]}]}}},
                     {'$addFields': {}}]

    if code_list != []:
        pipeline_part.append({'$match': {'$or': []}})
        or_query = []
        for condition in code_list:
            if condition['isSystem']:
                or_query.append({'$and': [{'phenotypicTreatmentContext.code': {'$eq': condition['condition']}}, {'phenotypicTreatmentContext.system': {'$eq': condition['system']}}]})
            else:
                or_query.append({'$or': [
                    {'phenotypicTreatmentContext.code': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}},
                    {'phenotypicTreatmentContext.display': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}}
                ]})
        pipeline_part[-1]['$match']['$or'] = or_query
        pipeline_part.append({"$unwind": "$phenotypicTreatmentContext"})
        pipeline_part.append({'$match': {'$or': or_query}})
        pipeline_part.append({"$group": {"_id": "$_id",
                                         "variationID": {
                                             "$first": "$$ROOT.variationID"
                                         },
                                         "b37SPDI": {
                                             "$first": "$$ROOT.b37SPDI"
                                         },
                                         "b38SPDI": {
                                             "$first": "$$ROOT.b38SPDI"
                                         },
                                         "evidenceLevel": {
                                             "$first": "$$ROOT.evidenceLevel"
                                         },
                                         "predictedImplication": {
                                             "$first": "$$ROOT.predictedImplication"
                                         },
                                         "medicationAssessed": {
                                             "$first": "$$ROOT.medicationAssessed"
                                         },
                                         "phenotypicTreatmentContext": {
                                             "$push": "$$ROOT.phenotypicTreatmentContext"
                                         }}})

    if treatment_list != []:
        pipeline_part.append({'$match': {'$or': []}})
        or_query = []
        for treatment in treatment_list:
            if treatment['isSystem']:
                or_query.append({'$and': [{'medicationAssessed.code': {'$eq': treatment['treatment']}}, {'medicationAssessed.system': {'$eq': treatment['system']}}]})
            else:
                or_query.append({'$or': [
                    {'medicationAssessed.code': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}},
                    {'medicationAssessed.display': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}}
                ]})
        pipeline_part[-1]['$match']['$or'] = or_query
        pipeline_part.append({"$unwind": "$medicationAssessed"})
        pipeline_part.append({'$match': {'$or': or_query}})
        pipeline_part.append({"$group": {"_id": "$_id",
                                         "variationID": {
                                             "$first": "$$ROOT.variationID"
                                         },
                                         "b37SPDI": {
                                             "$first": "$$ROOT.b37SPDI"
                                         },
                                         "b38SPDI": {
                                             "$first": "$$ROOT.b38SPDI"
                                         },
                                         "evidenceLevel": {
                                             "$first": "$$ROOT.evidenceLevel"
                                         },
                                         "predictedImplication": {
                                             "$first": "$$ROOT.predictedImplication"
                                         },
                                         "phenotypicTreatmentContext": {
                                             "$first": "$$ROOT.phenotypicTreatmentContext"
                                         },
                                         "medicationAssessed": {
                                             "$push": "$$ROOT.medicationAssessed"
                                         }}})

    query['SPDI'] = {'$in': variant_list}

    query_string = [{'$match': query},
                    {'$lookup': {'from': 'txImplication', 'let': {'mySPDI': '$SPDI'}, 'pipeline': pipeline_part,
                                 'as': 'txImplicationMatches'}},
                    {'$addFields': {}},
                    {'$match': {'txImplicationMatches': {'$exists': True, '$not': {'$size': 0}}}}]

    if population:
        query_string.append({'$group': {'_id': '$patientID'}})

    try:
        results = variants_db.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under query_CIVIC_by_variants(normalized_variant_list={normalized_variant_list}, code_list={code_list}, treatment_list={treatment_list}, query={query}, population={population})")
        results = []

    query_results = []

    for item in results:
        item["UUID"] = str(uuid4())
        query_results.append(item)

    return query_results


def query_CIVIC_by_condition(code_list, treatment_list, query):
    condition_query = {"$or": []}
    if code_list != []:
        condition_or_query = []
        for condition in code_list:
            if condition['isSystem']:
                condition_or_query.append({'$and': [{'phenotypicTreatmentContext.code': {'$eq': condition['condition']}}, {'phenotypicTreatmentContext.system': {'$eq': condition['system']}}]})
            else:
                condition_or_query.append({'$or': [
                    {'phenotypicTreatmentContext.code': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}},
                    {'phenotypicTreatmentContext.display': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}}
                ]})

        condition_query['$or'] = condition_or_query

    treatment_query = {"$or": []}
    if treatment_list != []:
        treatment_or_query = []
        for treatment in treatment_list:
            if treatment['isSystem']:
                treatment_or_query.append({'$and': [{'medicationAssessed.code': {'$eq': str(treatment['treatment'])}}, {'medicationAssessed.system': {'$eq': treatment['system']}}]})
            else:
                treatment_or_query.append({'$or': [
                    {'medicationAssessed.code': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}},
                    {'medicationAssessed.display': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}}
                ]})

        treatment_query['$or'] = treatment_or_query

    condition_query_string = [{'$match': condition_query},
                              {"$unwind": "$phenotypicTreatmentContext"},
                              {'$match': condition_query},
                              {"$group": {"_id": "$_id",
                                          "variationID": {
                                              "$first": "$$ROOT.variationID"
                                          },
                                          "b37SPDI": {
                                              "$first": "$$ROOT.b37SPDI"
                                          },
                                          "b38SPDI": {
                                              "$first": "$$ROOT.b38SPDI"
                                          },
                                          "evidenceLevel": {
                                              "$first": "$$ROOT.evidenceLevel"
                                          },
                                          "predictedImplication": {
                                              "$first": "$$ROOT.predictedImplication"
                                          },
                                          "medicationAssessed": {
                                              "$first": "$$ROOT.medicationAssessed"
                                          },
                                          "phenotypicTreatmentContext": {
                                              "$push": "$$ROOT.phenotypicTreatmentContext"
                                          }}}]

    treatment_query_string = [{'$match': treatment_query},
                              {"$unwind": "$medicationAssessed"},
                              {'$match': treatment_query},
                              {"$group": {"_id": "$_id",
                                          "variationID": {
                                              "$first": "$$ROOT.variationID"
                                          },
                                          "b37SPDI": {
                                              "$first": "$$ROOT.b37SPDI"
                                          },
                                          "b38SPDI": {
                                              "$first": "$$ROOT.b38SPDI"
                                          },
                                          "evidenceLevel": {
                                              "$first": "$$ROOT.evidenceLevel"
                                          },
                                          "predictedImplication": {
                                              "$first": "$$ROOT.predictedImplication"
                                          },
                                          "medicationAssessed": {
                                              "$push": "$$ROOT.medicationAssessed"
                                          },
                                          "phenotypicTreatmentContext": {
                                              "$first": "$$ROOT.phenotypicTreatmentContext"
                                          }}}]

    query_string = []
    if condition_query['$or']:
        query_string.extend(condition_query_string)

    if treatment_query['$or']:
        query_string.extend(treatment_query_string)

    query_string.extend([{'$lookup': {'from': 'Variants', 'let': {'b37SPDI': '$b37SPDI', 'b38SPDI': '$b38SPDI'},
                                      'pipeline': [{'$match': query},
                                                   {'$match': {'$expr': {'$and': [{'$or': [
                                                       {'$eq': ['$SPDI', '$$b37SPDI']},
                                                       {'$eq': ['$SPDI', '$$b38SPDI']}
                                                   ]}]}}},
                                                   {'$addFields': {}}],
                                      'as': 'patientMatches'}},
                         {'$addFields': {}},
                         {'$match': {'patientMatches': {'$exists': True, '$not': {'$size': 0}}}}])

    try:
        results = txImplication_db.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under query_CIVIC_by_condition(code_list={code_list}, treatment_list={treatment_list}, query={query})")
        results = []

    query_results = []

    for item in results:
        for match in item["patientMatches"]:
            match["UUID"] = str(uuid4())
        query_results.append(item)

    return query_results


def query_PharmGKB_by_haplotypes(normalizedHaplotypeList, treatmentCodeList, query, population=False):
    pipeline_part = [{'$match': {'$expr': {'$and': [{'$eq': ['$genotype.code', '$$mygenotypeCode']}]}}},
                     {'$addFields': {}}]

    if treatmentCodeList != []:
        pipeline_part.append({'$match': {'$or': []}})
        or_query = []
        for treatment in treatmentCodeList:
            if treatment['isSystem']:
                or_query.append({'$and': [{'medicationAssessed.code': {'$eq': treatment['treatment']}}, {'medicationAssessed.system': {'$eq': treatment['system']}}]})
            else:
                or_query.append({'$or': [
                    {'medicationAssessed.code': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}},
                    {'medicationAssessed.display': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}}
                ]})
        pipeline_part[-1]['$match']['$or'] = or_query
        pipeline_part.append({"$unwind": "$medicationAssessed"})
        pipeline_part.append({'$match': {'$or': or_query}})
        pipeline_part.append({"$group": {"_id": "$_id",
                                         "variationID": {
                                             "$first": "$$ROOT.variationID"
                                         },
                                         "b37SPDI": {
                                             "$first": "$$ROOT.b37SPDI"
                                         },
                                         "b38SPDI": {
                                             "$first": "$$ROOT.b38SPDI"
                                         },
                                         "evidenceLevel": {
                                             "$first": "$$ROOT.evidenceLevel"
                                         },
                                         "predictedImplication": {
                                             "$first": "$$ROOT.predictedImplication"
                                         },
                                         "genotype_code": {
                                             "$first": {"$first": "$$ROOT.genotype.code"}
                                         },
                                         "genotype_system": {
                                             "$first": {"$first": "$$ROOT.genotype.system"}
                                         },
                                         "genotype_display": {
                                             "$first": {"$first": "$$ROOT.genotype.display"}
                                         },
                                         "medicationAssessed": {
                                             "$push": "$$ROOT.medicationAssessed"
                                         }}})

    query['$or'] = []

    for haplotype in normalizedHaplotypeList:

        if haplotype['isSystem']:
            query['$or'].append({'genotypeCode': {"$eq": haplotype['haplotype']}})
        elif haplotype["lgxHaplotype"] is not None:
            query['$or'].append({'$or': [
                {'genotypeCode': {'$regex': ".*"+str(haplotype['haplotype']).replace('*', r'\*')+".*", "$options": "i"}},
                {'genotypeDesc': {'$regex': ".*"+str(haplotype['haplotype']).replace('*', r'\*')+".*", "$options": "i"}},
                {'hlaLgx': {'$regex': ".*"+str(haplotype['lgxHaplotype']).replace('*', r'\*')+".*"}}
            ]})
        else:
            query['$or'].append({'$or': [
                {'genotypeCode': {'$regex': ".*"+str(haplotype['haplotype']).replace('*', r'\*')+".*", "$options": "i"}},
                {'genotypeDesc': {'$regex': ".*"+str(haplotype['haplotype']).replace('*', r'\*')+".*", "$options": "i"}}
            ]})

    query_string = [{'$match': query},
                    {'$lookup': {'from': 'txImplication',
                                 'localField': 'genotypeCode',
                                 'foreignField': 'genotype.code',
                                 'as': 'txImplicationMatches'}},
                    {'$addFields': {}},
                    {'$match': {'txImplicationMatches': {'$exists': True, '$not': {'$size': 0}}}}]

    if population:
        query_string.append({'$group': {'_id': '$patientID'}})

    try:
        results = genotypes_db.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under query_PharmGKB_by_haplotypes(normalizedHaplotypeList={normalizedHaplotypeList}, treatmentCodeList={treatmentCodeList}, query={query}, population={population})")
        results = []

    query_results = []

    for item in results:
        item["UUID"] = str(uuid4())
        query_results.append(item)

    return query_results


def query_PharmGKB_by_treatments(code_list, treatment_list, query):
    condition_query = {"$or": []}
    if code_list != []:
        condition_or_query = []
        for condition in code_list:
            if condition['isSystem']:
                condition_or_query.append({'$and': [{'phenotypicTreatmentContext.code': {'$eq': condition['condition']}}, {'phenotypicTreatmentContext.system': {'$eq': condition['system']}}]})
            else:
                condition_or_query.append({'$or': [
                    {'phenotypicTreatmentContext.code': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}},
                    {'phenotypicTreatmentContext.display': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}}
                ]})

        condition_query['$or'] = condition_or_query

    treatment_query = {"$or": []}
    if treatment_list != []:
        treatment_or_query = []
        for treatment in treatment_list:
            if treatment['isSystem']:
                treatment_or_query.append({'$and': [{'medicationAssessed.code': {'$eq': str(treatment['treatment'])}}, {'medicationAssessed.system': {'$eq': treatment['system']}}]})
            else:
                treatment_or_query.append({'$or': [
                    {'medicationAssessed.code': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}},
                    {'medicationAssessed.display': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}}
                ]})

        treatment_query['$or'] = treatment_or_query

    condition_query_string = [{'$match': condition_query},
                              {"$unwind": "$phenotypicTreatmentContext"},
                              {'$match': condition_query},
                              {"$group": {"_id": "$_id",
                                          "variationID": {
                                              "$first": "$$ROOT.variationID"
                                          },
                                          "evidenceLevel": {
                                              "$first": "$$ROOT.evidenceLevel"
                                          },
                                          "predictedImplication": {
                                              "$first": "$$ROOT.predictedImplication"
                                          },
                                          "genotype_code": {
                                              "$first": {"$first": "$$ROOT.genotype.code"}
                                          },
                                          "genotype_system": {
                                              "$first": {"$first": "$$ROOT.genotype.system"}
                                          },
                                          "genotype_display": {
                                              "$first": {"$first": "$$ROOT.genotype.display"}
                                          },
                                          "medicationAssessed": {
                                              "$first": "$$ROOT.medicationAssessed"
                                          },
                                          "phenotypicTreatmentContext": {
                                              "$push": "$$ROOT.phenotypicTreatmentContext"
                                          }}}]

    treatment_query_string = [{'$match': treatment_query},
                              {"$unwind": "$medicationAssessed"},
                              {'$match': treatment_query},
                              {"$group": {"_id": "$_id",
                                          "variationID": {
                                              "$first": "$$ROOT.variationID"
                                          },
                                          "evidenceLevel": {
                                              "$first": "$$ROOT.evidenceLevel"
                                          },
                                          "predictedImplication": {
                                              "$first": "$$ROOT.predictedImplication"
                                          },
                                          "genotype_code": {
                                              "$first": {"$first": "$$ROOT.genotype.code"}
                                          },
                                          "genotype_system": {
                                              "$first": {"$first": "$$ROOT.genotype.system"}
                                          },
                                          "genotype_display": {
                                              "$first": {"$first": "$$ROOT.genotype.display"}
                                          },
                                          "medicationAssessed": {
                                              "$push": "$$ROOT.medicationAssessed"
                                          },
                                          "phenotypicTreatmentContext": {
                                              "$first": "$$ROOT.phenotypicTreatmentContext"
                                          }}}
                              ]

    query_string = []
    if condition_query['$or']:
        query_string.extend(condition_query_string)

    if treatment_query['$or']:
        query_string.extend(treatment_query_string)

    if 'genomicSourceClass' in query:
        query.pop('genomicSourceClass')

    query_string.extend([
        {'$lookup': {'from': 'Genotypes', 'let': {'genotype_code_v': '$genotype_code'},
                     'pipeline': [{'$match': query},
                                  {'$match': {'$expr': {'$and': [{'$eq': ['$genotypeCode', '$$genotype_code_v']}]}}},
                                  {'$addFields': {}}],
                     'as': 'patientMatches'}},
        {'$addFields': {}},
        {'$match': {'patientMatches': {'$exists': True, '$not': {'$size': 0}}}}])

    try:
        results = txImplication_db.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under query_PharmGKB_by_treatments(code_list={code_list}, treatment_list={treatment_list}, query={query})")
        results = []

    query_results = []

    for item in results:
        for match in item["patientMatches"]:
            match["UUID"] = str(uuid4())
        query_results.append(item)

    return query_results


def query_genes(gene):
    query = {}

    pipeline_part = [{'$match': {'$expr': {'$eq': ['$ncbiGeneSymbol', '$$geneSymbol']}}},
                     {'$addFields': {}}]

    query['$or'] = [{"HGNCgeneId": {"$eq": gene}},
                    {"HGNCgeneSymbol": {"$eq": gene}}]

    query_string = [{'$match': query},
                    {'$lookup': {'from': 'Transcripts', 'let': {'geneSymbol': '$NCBIgeneSymbol'}, 'pipeline': pipeline_part,
                                 'as': 'transcriptMatches'}},
                    {'$addFields': {}}]

    try:
        results = genes_data.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under get_feature_coordinates(gene={gene})")
        results = []

    return results


def query_genes_range(given_range):
    pipeline_part = [{'$match': {'$expr': {'$eq': ['$ncbiGeneSymbol', '$$geneSymbol']}}},
                     {'$addFields': {}}]

    ref_seq = given_range['CHROMOSOME']['RefSeq']
    build = get_build_and_chrom_by_ref_seq(ref_seq)['build']
    start = given_range['RANGE']['L']
    end = given_range['RANGE']['H']

    if build == 'GRCh37':
        query = {"$and": [{"build37RefSeq": {"$eq": ref_seq}},
                          {'$or': [
                              {"$and": [
                                  {"build37Start": {"$gte": start}},
                                  {"build37Start": {"$lte": end}}
                              ]},
                              {"$and": [
                                  {"build37Start": {"$lte": start}},
                                  {"build37End": {"$gte": start}}
                              ]}]}]}
    else:
        query = {"$and": [{"build38RefSeq": {"$eq": ref_seq}},
                          {'$or': [
                              {"$and": [
                                  {"build38Start": {"$gte": start}},
                                  {"build38Start": {"$lte": end}}
                              ]},
                              {"$and": [
                                  {"build38Start": {"$lte": start}},
                                  {"build38End": {"$gte": start}}
                              ]}]}]}

    query_string = [{'$match': query},
                    {'$lookup': {'from': 'Transcripts', 'let': {'geneSymbol': '$NCBIgeneSymbol'}, 'pipeline': pipeline_part,
                                 'as': 'transcriptMatches'}},
                    {'$addFields': {}}]

    try:
        results = genes_data.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under find_the_gene(given_range={given_range})")
        results = []

    return results


def query_transcript(transcript):
    query = {}

    gene_pipeline_part = [{'$match': {'$expr': {'$eq': ['$NCBIgeneSymbol', '$$geneSymbol']}}},
                          {'$addFields': {}}]

    exon_pipeline_part = [{'$match': {'$expr': {'$eq': ['$transcript', '$$refSeq']}}},
                          {'$addFields': {}}]

    cds_pipeline_part = [{'$match': {'$expr': {'$eq': ['$transcript', '$$refSeq']}}},
                         {'$addFields': {}}]

    query['transcriptRefSeq'] = {"$regex": ".*"+str(transcript).replace('*', r'\*')+".*"}

    query_string = [{'$match': query},
                    {'$lookup': {'from': 'Genes', 'let': {'geneSymbol': '$ncbiGeneSymbol'}, 'pipeline': gene_pipeline_part,
                                 'as': 'geneMatches'}},
                    {'$addFields': {}},
                    {'$lookup': {'from': 'Exons', 'let': {'refSeq': '$transcriptRefSeq'}, 'pipeline': exon_pipeline_part,
                                 'as': 'exonMatches'}},
                    {'$addFields': {}},
                    {'$lookup': {'from': 'CDS', 'let': {'refSeq': '$transcriptRefSeq'}, 'pipeline': cds_pipeline_part,
                                 'as': 'cdsMatches'}},
                    {'$addFields': {}}]

    try:
        results = transcripts_data.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error({e}) under get_feature_coordinates(transcript={transcript})")
        results = []

    if len(results) > 1:
        abort(400, "Unable to provide information on this transcript at this time")

    return results


def _hgvs_c_position(n, cs, ce):
    if n < cs:
        return str(n - cs)
    if n > ce:
        return f"*{n - ce}"
    return str(n - cs + 1)


def _transcript_coordinates_for_build(exons, cds, build):
    # Genomic coordinates are 0-based half-open. Exons must be sorted by exonNumber (transcript 5'->3').
    # Returns ([(n_start, n_end), ...], (cs, ce) or None), or None if the CDS can't be placed.
    n_ranges = []
    n = 0
    for exon in exons:
        length = exon[f'{build}End'] - exon[f'{build}Start']
        n_ranges.append((n + 1, n + length))
        n += length

    if not cds:
        return n_ranges, None

    strand = cds[f'{build}Strand']
    if strand == '+':
        first, last = cds[f'{build}CDSStart'] + 1, cds[f'{build}CDSEnd']
    elif strand == '-':
        first, last = cds[f'{build}CDSEnd'], cds[f'{build}CDSStart'] + 1
    else:
        return None

    def to_n(pos):
        # pos is a 1-based genomic position
        for exon, (n_start, _) in zip(exons, n_ranges):
            start, end = exon[f'{build}Start'], exon[f'{build}End']
            if start < pos <= end:
                offset = pos - (start + 1) if strand == '+' else end - pos
                return n_start + offset
        return None

    cs, ce = to_n(first), to_n(last)
    if cs is None or ce is None:
        return None

    return n_ranges, (cs, ce)


def get_hgvs_exon_coordinates(exons, cds):
    """
    Compute HGVS transcript coordinates for each exon.

    exons: exon records sorted by exonNumber. cds: the CDS record, or None.
    Returns a list (parallel to exons) of dicts with 'hgvsNCoordinates' and, when a CDS is available,
    'hgvsCCoordinates'. Returns None if the coordinates can't be computed reliably (build 37 and
    build 38 disagree, or the CDS start/end doesn't fall within an exon).
    """
    try:
        b38 = _transcript_coordinates_for_build(exons, cds, 'build38')
        b37 = _transcript_coordinates_for_build(exons, cds, 'build37')
    except (KeyError, TypeError):
        return None

    if b38 is None or b37 is None or b38 != b37:
        return None

    n_ranges, cds_bounds = b38
    output = []
    for n_start, n_end in n_ranges:
        coords = OrderedDict()
        if cds_bounds:
            cs, ce = cds_bounds
            coords['hgvsCCoordinates'] = f"c.{_hgvs_c_position(n_start, cs, ce)}_{_hgvs_c_position(n_end, cs, ce)}"
        coords['hgvsNCoordinates'] = f"n.{n_start}_{n_end}"
        output.append(coords)

    return output


def molecular_consequence_lookup_pipeline(feature_consequence_list):
    """$lookup pipeline joining a variant to its MolecConseq records, filtered by feature consequence."""
    pipeline_part = [{'$match': {'$expr': {'$and': [{'$or': [{'$eq': ['$variantID', '$$myvariant_id']}]}]}}}]

    if feature_consequence_list != []:
        pipeline_part.append({'$match': {'$or': []}})
        or_query = []

        for feature_consequence in feature_consequence_list:
            if feature_consequence['isSystem']:
                or_query.append({'$and': [{'featureConsequence.code': {'$eq': feature_consequence['feature_consequence']}}, {'featureConsequence.system': {'$eq': feature_consequence['system']}}]})
            else:
                or_query.append({'$or': [
                    {'featureConsequence.code': {'$regex': ".*"+str(feature_consequence['feature_consequence']).replace('*', r'\*')+".*"}},
                    {'featureConsequence.display': {'$regex': ".*"+str(feature_consequence['feature_consequence']).replace('*', r'\*')+".*"}}
                ]})
        pipeline_part[-1]['$match']['$or'] = or_query

    return pipeline_part


def query_molecular_consequences_by_variants(normalized_variant_list, feature_consequence_list, query, population=False):
    variant_list = []
    for item in normalized_variant_list:
        if "GRCh37" in item:
            variant_list.append(item["GRCh37"])
        if "GRCh38" in item:
            variant_list.append(item["GRCh38"])

    pipeline_part = molecular_consequence_lookup_pipeline(feature_consequence_list)

    if normalized_variant_list != []:
        query['SPDI'] = {'$in': variant_list}

    query_string = [{'$match': query},
                    {'$lookup': {'from': 'MolecConseq', 'let': {'myvariant_id': '$_id'}, 'pipeline': pipeline_part,
                                 'as': 'molecularConsequenceMatches'}},
                    {'$match': {'molecularConsequenceMatches': {'$exists': True, '$not': {'$size': 0}}}}]

    if population:
        query_string.append({'$group': {'_id': '$patientID'}})

    try:
        results = variants_db.aggregate(query_string)
        results = list(results)
    except Exception as e:
        print(f"DEBUG: Error {e} under query_molecular_consequences_by_variants query={query}")
        results = []

    query_results = []

    for item in results:
        query_results.append(item)

    return query_results


def query_structural_variant_molecular_consequences(ranges, feature_consequence_list, query):
    """Structural variants overlapping any of the ranges, each with the MolecConseq records whose
    transcript overlaps one of those ranges in the variant's build.

    An SV can span many genes; without the transcript filter, a search on one gene would return the
    consequences for every gene the SV touches. To include a gene's promoter, the caller pads the
    gene's range. Ranges are zero-based, half-open, one build each (lifted ranges are separate
    entries). A consequence whose transcript has no coordinates is kept. Variants left with no
    consequence are dropped.
    """
    pipeline_part = molecular_consequence_lookup_pipeline(feature_consequence_list)
    variants = {}
    for range_ in ranges:
        low, high = range_['RANGE']['L'], range_['RANGE']['H']
        sv_query = dict(query)
        sv_query["$and"] = [{"SVTYPE": {"$exists": True, "$ne": None}},
                            {"END": {"$exists": True, "$ne": None}},
                            {"CHROM": {"$eq": range_['CHROMOSOME']['CHROM']}},
                            {"genomicBuild": {"$eq": range_['BUILD']}},
                            {"POS": {"$lt": high}}, {"END": {"$gt": low}}]
        try:
            found = list(variants_db.aggregate([
                {'$match': sv_query},
                {'$lookup': {'from': 'MolecConseq', 'let': {'myvariant_id': '$_id'}, 'pipeline': pipeline_part,
                             'as': 'molecularConsequenceMatches'}},
                {'$match': {'molecularConsequenceMatches': {'$exists': True, '$not': {'$size': 0}}}}]))
        except Exception as e:
            print(f"DEBUG: Error {e} under query_structural_variant_molecular_consequences query={sv_query}")
            found = []
        for record in found:
            entry = variants.setdefault(record['_id'], {'record': record, 'ranges': []})
            entry['ranges'].append((low, high))

    if not variants:
        return []

    # transcript coordinates, by accession, in each variant's build
    accessions = {mc['transcriptRefSeq'] for v in variants.values() for mc in v['record']['molecularConsequenceMatches']
                  if mc.get('transcriptRefSeq')}
    coords = {}
    # An accession can have one record per build (the other build's fields blank), e.g. when a
    # transcript version is annotated on only one build or under different gene symbols: merge them.
    for tx in transcripts_data.find({'transcriptRefSeq': {'$in': list(accessions)}}):
        merged = coords.setdefault(tx['transcriptRefSeq'], {})
        for field in ('build37Start', 'build37End', 'build38Start', 'build38End'):
            if isinstance(tx.get(field), int):
                merged[field] = tx[field]

    results = []
    for entry in variants.values():
        record = entry['record']
        build = '37' if record['genomicBuild'] == 'GRCh37' else '38'
        kept = []
        for mc in record['molecularConsequenceMatches']:
            tx = coords.get(mc.get('transcriptRefSeq')) or {}
            tx_low, tx_high = tx.get(f'build{build}Start'), tx.get(f'build{build}End')
            if tx_low is None or tx_high is None:
                kept.append(mc)  # no coordinates in this build to filter on
                continue
            if any(tx_low < high and tx_high > low for low, high in entry['ranges']):
                kept.append(mc)
        if kept:
            record['molecularConsequenceMatches'] = kept
            results.append(record)
    return results


def query_CIVIC_cat_var(ranges, normalized_variant_list, condition_code_list, treatment_code_list, query):
    # Query txImplication collection for those with relevant categorical expressions
    query_results = []
    if not ranges:
        # construct ranges from normalized variant list
        ranges = []
        for variant in normalized_variant_list:
            refseq = variant["GRCh38"].split(":")[0]
            start = int(variant["GRCh38"].split(":")[1])
            end = start + len(variant["GRCh38"].split(":")[2])
            ranges.append(f"{refseq}:{start}-{end}")

    txImpQuery = {'$and': []}
    if condition_code_list != []:
        condition_query = {'$or': []}
        for condition in condition_code_list:
            if condition['isSystem']:
                condition_query['$or'].append({'$and': [
                    {'phenotypicTreatmentContext.code': {'$eq': condition['condition']}},
                    {'phenotypicTreatmentContext.system': {'$eq': condition['system']}}]})
            else:
                condition_query['$or'].append({'$or': [
                    {'phenotypicTreatmentContext.code': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}},
                    {'phenotypicTreatmentContext.display': {'$regex': ".*"+str(condition['condition']).replace('*', r'\*')+".*"}}
                ]})
        txImpQuery['$and'].append(condition_query)

    if treatment_code_list != []:
        treatment_query = {'$or': []}
        for treatment in treatment_code_list:
            if treatment['isSystem']:
                treatment_query['$or'].append({'$and': [
                    {'medicationAssessed.code': {'$eq': treatment['treatment']}},
                    {'medicationAssessed.system': {'$eq': treatment['system']}}]})
            else:
                treatment_query['$or'].append({'$or': [
                    {'medicationAssessed.code': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}},
                    {'medicationAssessed.display': {'$regex': ".*"+str(treatment['treatment']).replace('*', r'\*')+".*"}}
                ]})
        txImpQuery['$and'].append(treatment_query)

    orGroup = []
    for item in ranges:
        refseq, low_high = item.split(':')
        low, high = map(int, low_high.split('-'))
        orElement = {
            '$or': [
                {
                    'b38Region.refseq': refseq,
                    'b38Region.start': {'$lt': high},
                    'b38Region.end': {'$gte': low},

                },
                {
                    'b37Region.refseq': refseq,
                    'b37Region.start': {'$lt': high},
                    'b37Region.end': {'$gte': low}
                }
            ]
        }
        orGroup.append(orElement)
    rangeQuery = {'$or': orGroup}
    txImpQuery['$and'].append(rangeQuery)
    txImpQueryResults = (txImplication_db.find(txImpQuery))

    # Now to test patient data against the expressions
    for txImpResult in txImpQueryResults:
        # First, we gather the patient data
        supported_constraint_types = {
            "FunctionConstraint",
            "DefiningAlleleConstraint",
            "CopyCountConstraint",
            "CopyChangeConstraint"
        }
        constraint = next(
            (
                expression_constraint
                for expression_constraint in txImpResult["expression"].get("constraints", [])
                if expression_constraint.get("type") in supported_constraint_types
            ),
            None
        )
        if constraint is None:
            continue
        type = constraint["type"]
        VariantQuery = query
        VariantQuery.pop("SPDI", {})
        VariantQuery["$or"] = [
                    {
                        "genomicBuild": "GRCh38",
                        "CHROM": txImpResult["b38Region"]["chrom"],
                        "POS": {'$lt': txImpResult["b38Region"]["end"]},
                        "END": {'$gte': txImpResult["b38Region"]["start"]}
                    },
                    {
                        "genomicBuild": "GRCh37",
                        "CHROM": txImpResult["b37Region"]["chrom"],
                        "POS": {'$lt': txImpResult["b37Region"]["end"]},
                        "END": {'$gte': txImpResult["b37Region"]["start"]}
                    }
                ]
        variantQueryResults = (variants_db.find(VariantQuery))
        variantQueryResults = list(variantQueryResults)
        if type in ["DefiningAlleleConstraint", "FunctionConstraint"]:
            VariantIDList = []
            for VariantQueryResult in variantQueryResults:
                VariantIDList.append(VariantQueryResult["_id"])
            MolConQuery = {"variantID": {"$in": VariantIDList}}
            molConQueryResults = molCon_db.find(MolConQuery)

        # Now we can compare patient data with txImplication results
        if type in ["CopyCountConstraint"]:
            """
            Cycle through each variantQueryResult, checking to see
            if any variant satisfies the expression constraints in txImpResult.
            """
            for variantQueryResult in variantQueryResults:
                criteriaSatisfied = False
                copies = constraint["copies"]
                if isinstance(copies, int):
                    allowed_copies = {copies}
                    max_copy = copies
                else:
                    allowed_copies = set(copies)
                    max_copy = max(allowed_copies)
                if "SPDI" in variantQueryResult:
                    REF = (variantQueryResult["SPDI"]).split(":")[2]
                    ALT = (variantQueryResult["SPDI"]).split(":")[3]
                    if len(REF) > len(ALT) and max_copy < 2:
                        criteriaSatisfied = True
                CN = get_copy_number(variantQueryResult.get("CN"))
                if CN is not None:
                    SVTYPE = variantQueryResult["SVTYPE"]
                    if CN in allowed_copies:
                        criteriaSatisfied = True
                    elif SVTYPE == "DEL" and ({0, 1} & allowed_copies):
                        criteriaSatisfied = True
                if criteriaSatisfied:
                    print(f" - Variant {variantQueryResult['_id']} satisfies txImp {txImpResult['_id']}")
                    variantQueryResult["txImplicationMatches"] = [txImpResult]
                    query_results.append(variantQueryResult)

        elif type in ["CopyChangeConstraint"]:
            """
            Cycle through each variantQueryResult, checking to see
            if any variant satisfies the expression constraints in txImpResult.
            """
            for variantQueryResult in variantQueryResults:
                criteriaSatisfied = False
                CopyChange = constraint["copyChange"]
                if "SPDI" in variantQueryResult:
                    REF = (variantQueryResult["SPDI"]).split(":")[2]
                    ALT = (variantQueryResult["SPDI"]).split(":")[3]
                    if len(REF) > len(ALT) and CopyChange == "loss":
                        criteriaSatisfied = True
                CN = get_copy_number(variantQueryResult.get("CN"))
                if CN is not None:
                    if (
                        (CN > 2 and CopyChange == "gain")
                        or (CN < 2 and CopyChange == "loss")
                    ):
                        criteriaSatisfied = True
                if "SVTYPE" in variantQueryResult:
                    SVTYPE = variantQueryResult["SVTYPE"]
                    if (
                        (SVTYPE == "DUP" and CopyChange == "gain")
                        or (SVTYPE == "DEL" and CopyChange == "loss")
                    ):
                        criteriaSatisfied = True
                if criteriaSatisfied:
                    print(f" - Variant {variantQueryResult['_id']} satisfies txImp {txImpResult['_id']}")
                    variantQueryResult["txImplicationMatches"] = [txImpResult]
                    query_results.append(variantQueryResult)

        elif type in ["DefiningAlleleConstraint"]:
            """
            Cycle through each molConQueryResult, checking to see
            if any molCon satisfies the expression constraints in txImpResult.
            """
            criteria = constraint["allele"]["expressions"][0]["value"]
            criteriaSatisfied = False
            for molConQueryResult in molConQueryResults:
                criteriaSatisfied = False
                variantID = molConQueryResult["variantID"]
                pHGVS = molConQueryResult["pHGVS"]
                if pHGVS == criteria:
                    criteriaSatisfied = True
                    break
            if criteriaSatisfied:
                print(f" - MolCon {molConQueryResult['_id']} of variant {variantID} satisfies txImp {txImpResult['_id']}")
                myVariant = next((d for d in variantQueryResults if d["_id"] == variantID), None)
                myVariant["txImplicationMatches"] = [txImpResult]
                query_results.append(myVariant)

        elif type in ["FunctionConstraint"]:
            """
            Cycle through each molConQueryResult, checking to see
            if any molCon satisfies the expression constraints in txImpResult.
            """
            criteria = constraint["functionConsequence"]["primaryCoding"]["code"]
            criteriaSatisfied = False
            for molConQueryResult in molConQueryResults:
                criteriaSatisfied = False
                variantID = molConQueryResult["variantID"]
                if "functionalEffect" in molConQueryResult:
                    for functionalEffect in molConQueryResult["functionalEffect"]:
                        if functionalEffect["code"] == criteria:
                            criteriaSatisfied = True
                            break
            if criteriaSatisfied:
                print(f" - MolCon {molConQueryResult['_id']} of variant {variantID} satisfies txImp {txImpResult['_id']}")
                myVariant = next((d for d in variantQueryResults if d["_id"] == variantID), None)
                myVariant["txImplicationMatches"] = [txImpResult]
                query_results.append(myVariant)

    return query_results

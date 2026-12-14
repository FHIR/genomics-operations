import tests.utilities as tu


"""
Find Subject Tx Implications Tests
----------------------------------
"""


def test_find_subject_tx_implications_subject_supplied(client):
    url = tu.find_subject_tx_implications_query('testDateRange=ge2010-01-01&includeVariants=true')
    response = client.get(url)

    assert response.status_code == 400


def test_find_subject_tx_implications_unknown_subject(client):
    url = tu.find_subject_tx_implications_query('subject=does-not-exist&treatments=http://www.nlm.nih.gov/research/umls/rxnorm|704')
    response = client.get(url)

    assert response.status_code == 404


def test_find_subject_tx_implications_1(client):
    url = tu.find_subject_tx_implications_query(
        'conditions=https://disease-ontology.org|DOID:3908,https://disease-ontology.org|DOID:1324,https://disease-ontology.org|DOID:3910&subject=CA12345&variants=NM_001354609.2:c.1799T>A')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}1.json', response.json)


def test_find_subject_tx_implications_2(client):
    url = tu.find_subject_tx_implications_query('subject=NB6TK328&treatments=http://www.nlm.nih.gov/research/umls/rxnorm|704')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}2.json', response.json)


def test_find_subject_tx_implications_3(client):
    url = tu.find_subject_tx_implications_query('subject=CA12345&treatments=http://www.nlm.nih.gov/research/umls/rxnorm|1147220')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}3.json', response.json)


def test_find_subject_tx_implications_4(client):
    url = tu.find_subject_tx_implications_query('subject=NB6TK328&haplotypes=CYP2C19 *1/*17,CYP2D6 *1/*41')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}4.json', response.json)


def test_find_subject_tx_implications_5(client):
    url = tu.find_subject_tx_implications_query('subject=CA12345&variants=NM_002524.5:c.182A>C,NM_001354609.2:c.1799T>A&conditions=https://disease-ontology.org|DOID:3908')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}5.json', response.json)


def test_find_subject_tx_implications_6(client):
    url = tu.find_subject_tx_implications_query('subject=CA12345&ranges=NC_000007.13:140413127-140624729')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}6.json', response.json)


def test_find_subject_tx_implications_7(client):
    url = tu.find_subject_tx_implications_query('subject=CA12345&ranges=NC_000001.11:20000000-40000000')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}7.json', response.json)


def test_find_subject_tx_implications_8(client):
    url = tu.find_subject_tx_implications_query('subject=CA12345&variants=NC_000001.10:27106893::T&conditions=https://disease-ontology.org|DOID:684')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_TX_IMPLICATIONS_OUTPUT_DIR}8.json', response.json)


"""
Find Subject Dx Implications Tests
----------------------------------
"""


def test_find_subject_dx_implications_subject_supplied(client):
    url = tu.find_subject_dx_implications_query('testDateRange=ge2010-01-01&includeVariants=true')
    response = client.get(url)

    assert response.status_code == 400


def test_find_subject_dx_implications_1(client):
    url = tu.find_subject_dx_implications_query('subject=huC30902&variants=NC_000001.10:161333381:C:T')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_DX_IMPLICATIONS_OUTPUT_DIR}1.json', response.json)


def test_find_subject_dx_implications_2(client):
    url = tu.find_subject_dx_implications_query('subject=huC30902&conditions=https://www.ncbi.nlm.nih.gov/medgen|C1708353')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_DX_IMPLICATIONS_OUTPUT_DIR}2.json', response.json)


def test_find_subject_dx_implications_3(client):
    url = tu.find_subject_dx_implications_query(
        'subject=NB6TK329&conditions=https://www.ncbi.nlm.nih.gov/medgen|C0677776,https://www.ncbi.nlm.nih.gov/medgen|C4552100,https://www.ncbi.nlm.nih.gov/medgen|C0020445')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_DX_IMPLICATIONS_OUTPUT_DIR}3.json', response.json)


def test_find_subject_dx_implications_4(client):
    url = tu.find_subject_dx_implications_query('subject=HG02657&conditions=https://www.ncbi.nlm.nih.gov/medgen|C3469186')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_DX_IMPLICATIONS_OUTPUT_DIR}4.json', response.json)


def test_find_subject_dx_implications_5(client):
    """
    Query with multiple ranges which have different chromosomes
    """
    url = tu.find_subject_dx_implications_query(
        'subject=HG00403&ranges=NC_000019.9:11200138-11244496,NC_000013.10:32889644-32974405,NC_000014.9:23412739-23435677')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_DX_IMPLICATIONS_OUTPUT_DIR}5.json', response.json)


"""
Find Subject Molecular Consequences Tests
----------------------------------
"""


def test_find_subject_molecular_consequences_1(client):
    url = tu.find_subject_molecular_consequences_query('subject=TCGA-DD-A1EH&variants=NC_000001.10:152785039:G:T')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_MOLEC_CONSEQ_OUTPUT_DIR}1.json', response.json)


def test_find_subject_molecular_consequences_2(client):
    url = tu.find_subject_molecular_consequences_query('subject=NA19240&variants=NC_000003.11:37050303:G:A&featureConsequences=http://sequenceontology.org|SO:0001589')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_MOLEC_CONSEQ_OUTPUT_DIR}2.json', response.json)


def test_find_subject_molecular_consequences_3(client):
    url = tu.find_subject_molecular_consequences_query('subject=NA19240&variants=NC_000003.11:37050303:G:A&featureConsequences=http://sequenceontology.org|SO:0001589a')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_MOLEC_CONSEQ_OUTPUT_DIR}3.json', response.json)


def test_find_subject_molecular_consequences_4(client):
    # TP53 +/- 5 kb in HCC1143: a simple variant (snpEff) and a structural variant (VEP). The SV
    # spans other genes too; only TP53's transcript consequence is returned.
    url = tu.find_subject_molecular_consequences_query('subject=HCC1143&ranges=NC_000017.10:7566738-7595808')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_MOLEC_CONSEQ_OUTPUT_DIR}4.json', response.json)


def test_find_subject_molecular_consequences_5(client):
    # APC +/- 5 kb in TCGA-05-4389: a deep deletion ending inside APC removes coding sequence
    # (feature_truncation + coding_sequence_variant), flagged loss of function.
    url = tu.find_subject_molecular_consequences_query('subject=TCGA-05-4389&ranges=NC_000005.9:112038194-112186936')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_MOLEC_CONSEQ_OUTPUT_DIR}5.json', response.json)


def test_find_subject_molecular_consequences_6(client):
    # ERBB2 +/- 5 kb in TCGA-EI-6509: an amplification (CN 8) covering ERBB2: transcript_amplification,
    # not loss of function. The segment covers other genes too; only transcripts overlapping the range
    # are returned (ERBB2 and its immediate neighbours MIEN1 and PGAP3, not GRB7).
    url = tu.find_subject_molecular_consequences_query('subject=TCGA-EI-6509&ranges=NC_000017.10:37839346-37889911')
    response = client.get(url)

    tu.compare_actual_and_expected_output(f'{tu.FIND_SUBJECT_MOLEC_CONSEQ_OUTPUT_DIR}6.json', response.json)

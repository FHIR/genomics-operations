# Higado Sobreviviente (MRN TCGA-DD-A1EH): clinical scenario

Synthetic patient for the MTB app clinical-data demo.

**Files**
- [TCGA-DD-A1EH-transaction-bundle.json](TCGA-DD-A1EH-transaction-bundle.json): the bundle (mCODE STU4 / US Core 6.1), **edited directly**.
  It was produced once from Bob's hand-authored bundle (2024) by a transform script applying the revisions below. The original and script were then retired (2026-10-22), so this JSON is now the source of truth.

## Base scenario (from Bob's case description)

> This case is derived from [TCGA-DD-A1EH](https://www.cbioportal.org/patient/summary?studyId=lihc_tcga_pan_can_atlas_2018&caseId=TCGA-DD-A1EH), modified for illustrative purposes. Patient Higado Sobreviviente (DOB 1998-04-14) is a Hispanic male with a known history of chronic Hep B, who was found in June 2021 at the age of 23 to have a liver mass, with biopsy showing hepatocellular carcinoma.

**Dates are moved to the present (Bob, 2026-10-22).** Every date shifts by the same 1,644 days, including the birth date, so intervals and the patient's age (23 at diagnosis) are unchanged. The last visit moves from 2022-04-15 to 2026-10-15. The case description keeps its original dates; the bundle uses the shifted ones:

| Bundle date | Case description date | Event |
|---|---|---|
| 2002-10-14 | 1998-04-14 | Date of birth |
| 2025-12-20 | 2021-06-20 | Initial presentation; liver mass noted and biopsied. Chronic hepatitis B; latex allergy |
| 2026-01-06 | 2021-07-07 | Initial diagnosis: HCC, clinical T3 N0 M0, stage IIIA. Child-Pugh 5 (class A), AFP, ECOG 0. Begin tenofovir |
| 2026-01-26 | 2021-07-27 | Surgical right lobe resection. Pathologic T3 N0 M0; inactive chronic hepatitis with fibrosis |
| 2026-05-02 | 2021-10-31 | Liver and lung recurrence. Begin sorafenib. Disease status: worsened |
| 2026-07-14 | 2022-01-12 | Clinical progressive disease. NGS ordered. Disease status: worsened |
| 2026-07-28 | 2022-01-26 | NGS results reviewed (MSS, TMB 1.3, fusion, simple variants); referred for clinical trial. ECOG 0 |
| 2026-10-15 | 2022-04-15 | Last visit: on trial NCT05023655, tazemetostat started, sorafenib stopped. Disease status: stable |

Hepatitis B onset (year only) moves from 2017 to 2022.

## Revisions made by the build script

The source bundle failed validation with 43 errors (20 in the genomic resources). It also used POST with server-assigned ids and absolute references to the authoring server, so loading it into HAPI would create new ids and duplicates on every reload. The script applies these changes:

**Structure (matching the other demo bundles)**
- Fixed `PUT` ids prefixed `mtb-tcga-dd-a1eh`, relative references, `meta` replaced (profile kept, `mtb-demo` tag added, server versionId/lastUpdated/source removed).
- MRN identifier system changed from `http://elimu.io/gacs` to the shared `http://elimu.io/fhir/mrn`. Patient profile is mCODE CancerPatient (plus birth sex).

**Confirmed by Bob 2026-10-22:** dates moved to the present, genomic resources dropped from the HAPI bundle, the two primary cancers merged, the MRN system changed.

**Content**
- **Genomic resources dropped (Bob, 2026-10-22):** 36 GenomicVariant, 3 therapeutic-implication and 3 diagnostic-implication Observations. The genomics server already holds this patient's variants (ARID1A, AXIN1, SI, PACS2 and others, on GRCh37 accessions), and genomics isn't duplicated on HAPI for the demo. Real-world feeds *will* carry genomic resources alongside clinical data; how the app handles that overlap was an open question at the time. MSI and TMB are kept as tumor markers. A **text-only NGS DiagnosticReport** summarizes the findings and candidate trials. It lists only variants the genomics server holds (ARID1A p.Arg1721* and p.Val2169fs; AXIN1 p.Arg647fs).
  - Revised 2026-10-22: the source bundle's APOB::CLU fusion isn't on the genomics server, and its second "AXIN1" variant (c.715C>T) was placed on chromosome 17, not at AXIN1 (chromosome 16). Both were removed from the report.
- **One primary cancer:** the source had two PrimaryCancerConditions, the original (right lobe, stage IIIA) and a recurrence copy (left lobe, onset 2021-10-31, stage IV, category encounter-diagnosis). The app would read two separate primary cancers. Now there is one primary with `clinicalStatus` = recurrence. The left-lobe recurrence is a **SecondaryCancerCondition** (metastatic malignant neoplasm to liver, left lobe). The stage-IV summary is dropped: AJCC stage isn't reassigned at recurrence.
- **Primary cancer details added:** histology (SNOMED 25370001 Hepatocellular carcinoma; ICD-O-3 8170/3), ICD-10-CM C22.0, verification status, links to both stage groups.
- **TNM:** added the missing `category` (9 errors), `focus` and `performer`; updated the AJCC 8th edition method display (the old one is inactive). The pathologic M (a data-absent-reason code placed in `valueCodeableConcept`) is replaced by the clinical cM0 in the pathologic stage group.
- **ECOG category:** the source used a US Core 3.x code system that no longer exists; now `survey`.
- **Disease status:** added category, evidence type (imaging) and performer.
- **Tumor markers:** linked to the cancer; TMB gets its unit (mutations/Mb).
- **Latex allergy:** category `environment` (was medication); verification status added.
- **Procedures:** performer, reason; resection gets curative intent and body site.
- **ResearchStudy:** the source's identifier was a placeholder (NCT01234567). Its title is that of **NCT05023655** (*Phase II Study of Tazemetostat in Solid Tumors Harboring an ARID1A Mutation*), so the identifier now matches.
- **Medications added** (in the case description, missing from the source):
  - tenofovir 300 mg daily (2021-07-07, active; US Core, for hepatitis B)
  - sorafenib 400 mg twice daily (2021-10-31 → 2022-04-15, stopped)
  - tazemetostat 800 mg twice daily (2022-04-15, active, on trial)

**Dates:** all shifted to the present by a fixed 1,644 days (see the table above). The shift is the last step of the build script, so the source bundle keeps its original dates.

**Left as authored:** the six Encounters, the Practitioner (Dr. Owen Oncologist), Child-Pugh (as a lab observation), AFP, the comorbidities observation, the ResearchSubject (start 2022-02-07, now 2026-08-09), and the Patient's race, ethnicity and address.

## Genomic data on the genomics operations server

Queried 2026-10-22 (subject `TCGA-DD-A1EH`). Variants returned include ARID1A NC_000001.10:27105549:C:T and NC_000001.10:27106893::T, AXIN1 NC_000016.9:347071:GG:GGG, SI NC_000003.11:164750328:G:A and PACS2 NC_000014.8:105858083:G:A. These are the same variants as the source bundle's GenomicVariant resources. Coordinates are on GRCh37 accessions.

## Trials (ClinicalTrials.gov, checked 2026-10-22)

| Trial | Title | Status today |
|---|---|---|
| NCT05023655 | Phase II Study of Tazemetostat in Solid Tumors Harboring an ARID1A Mutation | Terminated |
| NCT06005974 | A Study of REC-4881 in Participants With Cancers Which Have an AXIN1 or APC Mutation | Terminated |

The bundle keeps ResearchStudy status `active`. With the dates moved to 2026, this is illustrative: both trials have since been terminated in reality.

*Update (2026-11-06):* on the shifted timeline this is no longer only illustrative. Ipsen withdrew tazemetostat worldwide on 2026-03-09 and ended all its trials and expanded access (secondary hematologic malignancies in SYMPHONY-1), yet the bundle enrolls him on 2026-08-09 and has tazemetostat active (order 2026-10-15). The case synthesis flags this as a recommendation to stop tazemetostat. For a realistic case, either date the enrollment before March 2026 with the drug stopped at withdrawal, or use a trial that is open.

## Data-shape features this bundle exercises

- **Encounters, ResearchStudy, ResearchSubject:** resource types the other bundles don't have. They should land in "Other resources", or a future section.
- **LOINC staging codes** (21905-5, 21899-0, …) for TNM, where the other bundles use SNOMED.
- **Primary-cancer recurrence plus an intrahepatic SecondaryCancerCondition.**
- **A background liver disease (hepatitis B) recorded as a comorbidity**, with an active antiviral.

## Corrections (2026-10-23)

- **Missed dates:** the original date shift skipped values that include a time of day (e.g. `…T00:00:00Z`). 1 such value was still in the original years; now shifted by the same 1,644 days.
- **Missing displays:** 8 codings had a code but no `display` (e.g. LOINC 89247-1 ECOG), so the app fell back to showing the bare code. Displays added from tx.fhir.org `$lookup`. CPT 99213 on the Encounters was left without one (licensed text; the Encounters carry `text`).
- Revalidated (0 errors) and reloaded to hapi.fhir.org.

## Validation

HL7 FHIR validator against `hl7.fhir.us.mcode#4.0.0` with tx.fhir.org: **0 errors** (2026-10-22; the source had 43). The remaining warnings are the benign kinds seen in the other bundles: no narrative, RxNorm version mismatch, extensible value-set notes, partial ICD-O-3 support on tx.fhir.org, and the Child-Pugh interpretation code (SNOMED) falling outside the base interpretation value set.

## Loading (loaded to hapi.fhir.org 2026-10-22)

```bash
curl -X POST -H "Content-Type: application/fhir+json" \
  --data @TCGA-DD-A1EH-transaction-bundle.json https://hapi.fhir.org/baseR4
```

## Structured genomic report (2026-11-05)

Source: `higado (transaction).json` in this folder, an older transaction bundle from the Logica MTB server (36 variants, 3 therapeutic and 3 diagnostic implications, no report). Only variants in the 228 reportable genes are kept, and only drug implications.

- **Report** `mtb-tcga-dd-a1eh-ngs-2026-07-28`: adds the `mcode-genomics-report` profile (US Core note profile kept), category v2-0074 `GE` after Pathology, and `result` references to the four Observations below ahead of MSI and TMB. The conclusion now names only what's kept: ARID1A ×2 and JAK1, MSI/TMB, the ruxolitinib implication, and the NCT05023655 trial (the patient's enrolled study). AXIN1, its trial (NCT06005974) and the "additional variants of uncertain significance" are gone.
- **Variants** (mcode-genomic-variant, somatic, GRCh37, components as in the source plus displays):
  - `mtb-tcga-dd-a1eh-genomic-variant-arid1a-r1721`: ARID1A NM_006015.6:c.5161C>T, NP_006006.3:p.Arg1721*, stop gained (source 104)
  - `mtb-tcga-dd-a1eh-genomic-variant-arid1a-v2169fs`: ARID1A NM_006015.6:c.6504_6505insT, NP_006006.3:p.(Val2169CysfsTer56), frameshift (source 105)
  - `mtb-tcga-dd-a1eh-genomic-variant-jak1-a1086s`: JAK1 NM_001320923.2:c.3256G>T, NP_001307852.1:p.Ala1086Ser, missense (source 106)
  - Protein changes are new (the source has none). Arg1721* and Ala1086Ser match the genomics operations server; the frameshift is the full form computed from the NCBI transcript and confirmed by Mutalyzer (the server and old report text give the short form p.Val2169fs).
- **Therapeutic implication** `mtb-tcga-dd-a1eh-tx-implication-ruxolitinib` (from source 138), derived from the JAK1 variant: ruxolitinib (RxNorm 1193326), Hepatocellular Carcinoma (DOID:684), "Does Not Support Sensitivity/Response", evidence "D (Preclinical evidence)". Same shape as MRN1234's.
- **Left out:** AXIN1 c.1939dupC (not in Appendix A; findable only in the Genomics Explorer), the mislabeled second "AXIN1" variant (a PSMC5 variant), the other 30 variants, trial implications 139/140 and diagnostic implications 152–154.
- All dated 2026-07-22 (issued 2026-07-28), Dr. Owen Oncologist as performer. There's no Specimen resource in this bundle, so the variants have none.

**Validation** against `hl7.fhir.us.mcode#4.0.0` (2026-11-05): 3 errors, all from tx.fhir.org not recognizing the frameshift p.HGVS. It rejects every frameshift form tried, including Mutalyzer's own, while accepting the other two protein changes; this is a validator limitation, not an instance problem (Bob, 2026-11-05). The errors: the code is "unknown", so it fails the HGVS value set, and so the report's link to that variant finds no profile match. Warnings are the benign kinds seen in MRN1234.

**Reloaded to hapi.fhir.org 2026-11-05**: the four new Observations were created, the report updated, and all come back through `Patient/$everything`.

## Images and imaging reports (2026-11-16)

This patient is a real TCGA liver cancer case, and the NCI Imaging Data Commons (IDC, collection `tcga_lihc`) holds their own CT, MR and slides. Each IDC study is an ImagingStudy, linked from a new report, in the same shape as the generated TCGA patients' (Study UID identifier, modality, series, the shared `Endpoint/nci-idc-dicomweb`, and a note with the IDC viewer link and the real DICOM date). The MTB app's Imaging tab lists them and embeds the IDC viewer.

**Dates.** The scans span five months of 2001 and the slides are from 2014. Each scan is placed at a scenario event; the real gaps nearly fit, and only the gap between the two liver CTs changes (32 → 64 days). `ImagingStudy.started` is the record date; the note gives the real one, which is what the viewer shows.

| Real date | Study (DICOM description) | Record date | Scenario event | Report |
|---|---|---|---|---|
| 2001-01-26 | CT, `Abdomen^12_0_Liver_BiPhase (Adult)` | 2026-01-06 | Diagnosis, staging | CT Abdomen WO and W contrast IV (LOINC 36267-3) |
| 2014-06-19 | 3 slides, `Histopathology` (FFPE HE TP DX1, Frozen HE TP TS1, Frozen HE NT TSA) | 2026-01-26 | Right hepatectomy | Pathology study (11526-1), coded Hepatocellular carcinoma (SNOMED 25370001) |
| 2001-02-27 | CT, `Abdomen^12_0_Liver_BiPhase (Adult)` | 2026-03-11 | Post-resection baseline | CT Abdomen WO and W contrast IV |
| 2001-04-20 | CT, `*CT Chest,Abdomen,Pelv` | 2026-05-02 | Liver and lung recurrence | CT Chest and Abdomen and Pelvis W contrast IV (72254-6) |
| 2001-06-29 | CT, `Thorax^02_0_Chest_Routine (Adult)` (with arterial and portal venous liver phases) | 2026-07-13 | Progression | CT Chest and Abdomen W contrast IV (42275-8) |
| 2001-06-30 | MR, `MRI Abd wo&w` | 2026-07-14 | Progression | MR Abdomen WO and W contrast IV (24557-1) |

**Reports follow the scenario, not the pixels**, so an image may not show what its report says. Their findings are invented but fit the record: two right-lobe tumors (7.8 and 2.1 cm, consistent with cT3/pT3 N0 M0), a clear post-resection baseline, a 2.6 cm left-lobe recurrence with bilateral lung nodules (largest 1.4 cm) on 2026-05-02, and growth on 2026-07-13/14 (left lobe 3.9–4.0 cm, lung nodules to 2.2 cm, a new 1.2 cm segment 2 nodule). The pathology report adds margins negative and keeps the recorded background: chronic hepatitis, inactive, with fibrosis.

**Series order.** Each ImagingStudy lists every image series, with the one the viewer should open first at the top: the axial portal or venous phase for the liver CTs, Liver-Biphase for the recurrence CT, Chest Routine for 2026-07-13, the post-contrast LAVA series for the MR, and the FFPE diagnostic slide for the slides. Series descriptions are included (the generated patients' studies have none). AI annotation series (IDC's liver segmentations on the 2001-02-27 and 2001-06-29 CTs, TIL maps on the FFPE slide) aren't listed; the viewer offers them.

**Other changes**
- Two Practitioners, Dr. Rita Radiologist and Dr. Paul Pathologist, perform the new reports (as in L2345).
- `Endpoint/nci-idc-dicomweb` is included so the bundle stands alone; it is identical to the one the generated patients share.
- The 2026-05-02 and 2026-07-14 disease-status Observations cite the imaging they rest on in `derivedFrom`: the recurrence CT's ImagingStudy, and the progression CT's and MR's. (`derivedFrom` can't reference a DiagnosticReport in R4; the reports link the same studies.) The right hepatectomy Procedure cites the pathology report in `report`.

**Validation** against `hl7.fhir.us.mcode#4.0.0` with tx.fhir.org (2026-11-16): the 15 new resources have no errors; their warnings are the benign kinds (no narrative; the pathology report's LOINC code is outside the extensible US Core value set). The bundle has 3 errors, the frameshift p.HGVS that tx.fhir.org doesn't recognize (accepted 2026-11-05).
- Fixed the same day: the primary cancer's code, SNOMED CT 109841003, is active, but in the 2026-07-01 release its fully specified name changed to "Hepatocellular carcinoma (disorder)". The old display, "Liver cell carcinoma (disorder)", is now an inactive description, which caused 11 errors (the display itself, plus 10 profile-match errors in resources referencing the primary cancer). Only the display changed. The app's Dx now reads "Hepatocellular carcinoma"; the tumor-type mapping goes by code and is unchanged.

**Reloaded to hapi.fhir.org 2026-11-16**: 14 resources created, 43 updated (the shared IDC Endpoint already existed). `Patient/$everything` returns the 6 ImagingStudies, 7 DiagnosticReports and the Endpoint, and the MTB app's Imaging tab shows them. Reloaded again after the display fix (57 updated).

## Tumor board referral (2026-11-20)

The case's reason for presentation, so the MTB app can show it at the top of the Case Summary. Same shape as the referral the synthetic-data-generator writes for its patients; added by a one-off edit of the bundle.

- **ServiceRequest** `mtb-tcga-dd-a1eh-tumor-board`: SNOMED 384682003 "Multidisciplinary care conference", status active, intent order; requested by Dr. Owen Oncologist on 2026-11-24 for the tumor board on 2026-12-01 (the same board date as the generated patients); reason: the primary cancer.
- **Note:** "24-year-old man with recurrent hepatocellular carcinoma (initially stage IIIA), with liver and lung recurrence after resection, progression on sorafenib, and now on a clinical trial (tazemetostat). Presented for review of treatment options in light of tumor genomic results."

**Validation** against `hl7.fhir.us.mcode#4.0.0` (2026-11-20): 3 errors, the same frameshift p.HGVS ones as before (ARID1A); the referral itself has only the usual benign notes (no narrative, `mtb-demo` tag system unknown).

**Loaded to hapi.fhir.org 2026-11-20**: the ServiceRequest alone was created (nothing else changed), and it comes back through `Patient/$everything`.

## Therapeutic implications moved to Genomics Reporting STU3 (2026-12-28)

1 implication changed (in the bundle, edited directly); nothing else in the bundle did. Profile `therapeutic-implication|3.0.0`; the sensitivity/resistance component's code is `therapeutic-implication` (2.0.0: `predicted-therapeutic-implication`); category v2-0074 `GE` added after laboratory.

**Validation** against `hl7.fhir.us.mcode#4.0.0` and `hl7.fhir.uv.genomics-reporting#3.0.0` (2026-12-28): 3 errors, the same frameshift p.HGVS ones as before (ARID1A).

**Not yet loaded to hapi.fhir.org.**

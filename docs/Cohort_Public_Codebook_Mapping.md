# Cohort codebook and extract mapping

The three Python modules use 30 CSV extracts prepared from 11 studies. This dictionary separates variables in the source releases, fields calculated before the CSV export, and transformations performed by Python. The [Gateway release directory](https://g2aging.org/harmonized-data/get-data) lists the harmonized studies and their distributors. Obtain the editions listed below under the relevant data use agreements. Some modules, including HRS blood biomarkers, require separate access.

Use the file and column names in the [header inventory](#header-inventory). Keep linkage keys as text, preserve leading zeros and verify one row per key within each file. Use numeric codes for labeled responses. Preserve missing values and distinguish negative survey codes from observed responses. The repository contains field names only. Keep identifiers, linkage tables and records within the authorized analysis environment.

## Reading the longitudinal extracts

In source names, W denotes a wave number. For example, rWdiabe at Wave 4 is r4diabe. The cleaner lowercases non-key headers for the six longitudinal studies below. In the other five studies, case matters. RHGS_wW, WHtR_wW, CVD_wW, CMM_State_wW, Hypertension_wW, eGDR_wW and TyG_wW are computed fields. Use each study’s source variables and wave coverage below to prepare them.

| Concept | Source variables and transformation |
| --- | --- |
| Demographics | rWagey gives age in years, ragender gives sex and raeducl gives harmonized education. HRS uses rWagey_e, rasex and raeduc. Sex codes 1 and 2 denote male and female. Education codes 1, 2 and 3 denote low, medium and high. HRS groups 1–2, 3 and 4–5. |
| Baseline covariates | rWmstat codes 1–3 indicate married or partnered and 4–8 unpartnered. rWsmoken identifies current smoking and rWhibpe identifies diagnosed hypertension. CHARLS and ELSA use the composite hypertension indicator below. At the four-year visit only observed smoking and hypertension indicators enter the updated-covariate analyses. |
| Grip and adiposity | rWlgrip1, rWlgrip2, rWrgrip1 and rWrgrip2 record trials in kg. ELSA also has rWlgrip3 and rWrgrip3. rWlgrip and rWrgrip summarize each hand. Use the released dominant-hand summary rWgripsum for RHGS_wW, divided by the study-specific BMI in kg/m². Python multiplies the extracted ratio by the BMI column to recover grip. Preserve source precision, especially where the ratio and BMI come from different files. |
| Waist | With matching units, WHtR_wW = rWmwaist in cm / (100 × rWmheight in m). The primary screen retains BMI of 12–70 kg/m², grip of 2–90 kg and relative grip of 0.10–3.50. Ratios of waist to height outside 0.25–1.05 become missing for waist analyses. |
| Diagnosis | rWdiabe, rWhearte and rWstroke indicate diagnosed diabetes, heart disease and stroke. CVD_wW is 1 for either cardiovascular diagnosis, 0 for two known negatives and missing otherwise. Check interview status rWiwstat or inwW for the disease count. See CHARLS and MHAS for exceptions. |
| Death | radyear supplies year of death where available. HRS, SHARE, KLoSA and MHAS also use final rWiwstat codes 5 or 6. Among identified deaths the cleaner uses the recorded year if it follows the last interview, otherwise the last contact plus half a year. Death alone provides no additional disease assessment. |

### Interpreting the disease count

The extract definitions for the 31 CMM_State_wW columns count three conditions separately at each wave. Code 0 requires three known negatives. Code 1 requires one positive and two known negatives. Code 2 requires at least two positives. Other combinations remain missing. A participant with heart disease and stroke can therefore have code 2 without a diabetes diagnosis.

In python/01_clean_harmonize_11cohorts.py, components() interprets 2 as concurrent diabetes and CVD. For code 1 it uses CVD_wW in CHARLS, HRS, ELSA and SHARE, or rWdiabe in KLoSA and MHAS, to infer the other disease domain. Direct positive evidence can survive a missing composite. Follow-up accumulates positive domains over time. The resulting four states are disease-free, diabetes first, CVD first and multimorbidity. To verify a strict diabetes-plus-CVD endpoint, check all three original diagnosis items separately. The extracted counts alone cannot establish that every event satisfies this stricter definition.

### Laboratory calculations

Estimated glucose disposal rate (eGDR) = 21.158 − 0.09 × waist (cm) − 3.407 × hypertension (0 or 1) − 0.551 × HbA1c (%). For the composite hypertension measure, positive evidence includes mean systolic pressure ≥140 mmHg, mean diastolic pressure ≥90 mmHg, a diagnosis or treatment. Use the study-specific missingness rules below. The triglyceride–glucose index (TyG) is ln[triglycerides × fasting glucose / 2], with both concentrations in mg/dL. HOMA_IR is fasting insulin (µU/mL) × fasting glucose (mmol/L) / 22.5.

## CHARLS

Use Harmonized CHARLS vD with [CHARLS](https://charls.pku.edu.cn/) health, biomarker and exit modules. Map ID to merge_id. Use Wave 1 for entry and Wave 3 for repeat measures. Extract CMM_State and CVD for Waves 1–5 and separately for Wave 6 assessments in 2021, 2022 and 2023.

- **Examinations.** At Waves 1 and 3 use R1GRIPSUM / R1MBMI and R3GRIPSUM / R3MBMI, plus R1MWAIST, R1MHEIGHT, R3MWAIST and R3MHEIGHT for the waist ratios.
- **Disease history.** Waves 1–4 use the shared diagnosis fields and RWIWSTAT = 1. Wave 5 uses da003_3_, da003_7_ and da003_8_ for diabetes, heart disease and stroke respectively (1 yes, 2 no). CVD_w5 also accepts confirmation codes 1–3 from da002_7_ or da002_8_.
- **Wave 6.** For each of the same three item numbers, read da011_3_, da011_7_ or da011_8_ (1 yes, 2 no). For a missing response, the count accepts prior disease in zdisease_3_, zdisease_7_ or zdisease_8_ equal to 1 with the corresponding da012_3_, da012_7_ or da012_8_ in 1–3. For CVD, a positive response on either cardiovascular item or a confirmation code 1–3 suffices. Negative CVD requires two explicit negatives without positive confirmation.
- **Hypertension and blood.** For Waves 1 and 3 combine systolic qa003, qa007, qa011 and diastolic qa004, qa008, qa012 with RWHIBPE, RWRXHIBP and RWRXHIBP_C for the corresponding wave. All evidence absent gives a missing indicator. Wave 1 eGDR uses waist qm002, Hypertension_w1 and newhba1c. TyG_w1 uses newtg, newglu and fasting status qc1_va003.
- **Mortality.** Select the earliest post-entry year among RADYEAR and the 2020 exit module’s exb001_1.

## HRS

Link the [RAND HRS Longitudinal File 2022 v2 and Harmonized HRS D](https://g2aging.org/harmonized-data/get-data) through hhidpn and rahhidpn, exported as hrs_person_id. Entry at Wave 10 or 11 pairs with Wave 12 or 13, respectively. Disease waves are 10, 11, 12, 13, 14 and 16.

- Use RAND rWpmbmi in the CSV. For the four examination waves the RHGS calculation uses Harmonized HRS rWgripsum / rWmbmi, and the waist ratio uses rWmwaist and rWmheight. Only baseline rWsmoken and rWhibpe are present.
- The source definitions for CMM_State reference RAND 2022 v1 diagnosis items with rWiwstat = 1. CVD and the direct RAND fields reference v2. Check version alignment before comparing releases. Mortality uses radyear and r16iwstat.
- For eGDR_w10 and eGDR_w11 combine rWmwaist, rWsysto, rWdiasto, rWhibpe and rWrxhibp with adjusted HbA1c MA1C_ADJ (2010) or na1c_adj (2012). Retain waist 40–200 cm and HbA1c 2–25%. A negative hypertension indicator requires complete negative evidence.

## ELSA

Use [Harmonized ELSA vH, UK Data Service SN 5050](https://doc.ukdataservice.ac.uk/doc/5050/mrdoc/pdf/5050_gateway_harmonized_elsa_h_2002-2023.pdf) and the Wave 4 nurse file. Map idauniq to merge_id. The nurse examinations at Waves 4 and 6 supply rWgripsum / rWmbmi, waist and height. Waves 4, 6, 8 and 10 provide disease histories with rWiwstat = 1 for the count. The survival analysis ends at the last disease assessment without death linkage.

Combine rWsysto1, rWsysto2, rWsysto3, rWdiasto1, rWdiasto2, rWdiasto3, rWhibpe and rWrxhibp for Hypertension_w4 and Hypertension_w6. Leave the indicator missing if all evidence is absent. For eGDR_w4 use r4mwaist, Hypertension_w4 and hba1c. For TyG_w4 require fastelig = 1, convert fglu by multiplying by 18 and trig by 88.5, and use positive concentrations.

## SHARE

Use [Harmonized SHARE vG](https://g2aging.org/harmonized-data/get-data), release 9.0.0, Waves [4](https://doi.org/10.6103/SHARE.w4.900), [6](https://doi.org/10.6103/SHARE.w6.900), [7](https://doi.org/10.6103/SHARE.w7.900), [8](https://doi.org/10.6103/SHARE.w8.900) and [9](https://doi.org/10.6103/SHARE.w9.900). Map mergeid to merge_id for the one-to-one left join of SHARE and SHARE_w67. Retain country for geographic grouping.

Entry can occur at Waves 4, 6 or 7. Only Wave 4 entry supplies a four-year repeat. Use rWgripsum divided by BMI calculated from rWweight and rWheight, and export rWbmi for the cleaner. Use inw4, inw6, inw7c, inw8 and inw9 for the corresponding disease counts. Mortality uses radyear and r9iwstat. There is no waist-ratio input.

## KLoSA

Use [Harmonized KLoSA vE.2](https://g2aging.org/harmonized-data/get-data) and map pid to merge_id. Wave 1 entry and Wave 3 repeat use rWgripsum divided by BMI calculated from rWweight and rWheight, with rWbmi in the extract. At Waves 1, 3, 5, 7 and 8 use inwW and all three diagnoses for the count and retain rWdiabe separately. Mortality uses radyear and r8iwstat. There is no waist-ratio input.

## MHAS

Use [Harmonized MHAS vD](https://www.mhasweb.org/) and map unhhidnp to merge_id. For the Wave 3 anthropometry subsample use r3gripsum divided by BMI calculated from r3mweight and r3mheight, export r3mbmi, and derive the waist ratio with r3mwaist. At entry use r3diabe and the union of r3hrtatte and r3stroke. A negative requires two cardiovascular negatives. At Waves 4, 5 and 6 use inwW with the three diagnosis items, including rWhearte, and retain rWdiabe. Mortality uses radyear and r6iwstat.

## UKHLS

Use [Nurse Health Assessment, SN 7251](https://datacatalogue.ukdataservice.ac.uk/studies/study/7251) and [Mainstage, SN 6614](https://datacatalogue.ukdataservice.ac.uk/studies/study/6614), Waves 1–14. Begin with xindresp_ns. Left-join xlabblood_ns and the 16 questionnaire extracts by pidp. The two b_indresp extracts contain different fields, as do the two n_indresp extracts. Use the column sets below to prevent duplicate names.

| Source | Use in python/ukhls.py |
| --- | --- |
| xindresp_ns | wave identifies the nurse visit at Wave 2 or 3. confage is age and nsex is sex. mmgsdval is maximum valid dominant-hand grip, divided by bmival for relative grip. Use wstval (40–200 cm) and htval (120–220 cm) for waist-to-height ratio. hyper1 = 1 indicates untreated normotension. Codes 2–4 indicate treatment or hypertension. |
| xlabblood_ns | hba1c in mmol/mol contributes to exclusion of prevalent diabetes at 48 or above. Retain hscrp for inflammation analyses. |
| Mainstage education and behavior | Use b_qfhigh_dv, falling back to c_qfhigh_dv. Codes 1–6 indicate high, 7–12 medium and 13–16 or 96 low education. b_marstat_dv codes 1–2 indicate partnership. b_smnow = 1 indicates current smoking. Recode the specific skip −8 to 2 for this smoking item. |
| Baseline questionnaires | Check observed Wave 1 a_hcond items and the nurse-entry b_hcondn battery for Wave 2 or c_hcond battery for Wave 3. Items 3–7 identify cardiovascular conditions and 14 diabetes. Exclude observed positives. A missing questionnaire does not establish absence of disease. |
| Follow-up | After the nurse visit, use the wave letter c through i with _hcondn3 through _hcondn7 and _hcondn14. For j through n use _hcondncode3 through _hcondncode7 and _hcondncode34 (type 2 diabetes). Fill missing components from c_hcond or n_hcondcode at those waves. Accept only responses 0 or 1. Inapplicable disease items do not establish a visit. |

See the [Understanding Society health conditions guide](https://www.understandingsociety.ac.uk/wp-content/uploads/help-and-support/User_guidance_hcond.pdf) for questionnaire changes. The cleaner assigns interview years as 2008.5 plus the wave number. There is no death linkage in this extract.

## NHANES

Join [CDC/NCHS](https://wwwn.cdc.gov/nchs/nhanes/) examination, laboratory, demographic, questionnaire and mortality modules by SEQN. Append cycles G (2011–2012) and H (2013–2014). Set NHANES__CYCLE to 2011-2012 or 2013-2014 respectively. Keep all 19,931 records with a key before age and examination restrictions. The extracts use uppercase questionnaire names.

| CSV input | Public fields and computation |
| --- | --- |
| Demographics and survey design | DEMO_G and DEMO_H provide RIDAGEYR (age), RIAGENDR (sex), RIDRETH1 (race and ethnicity), DMDEDUC2 (education), SDMVPSU (masked primary sampling unit), SDMVSTRA (masked stratum) and WTMEC2YR (examination weight). Python divides the weight by two for four years. |
| BMXBMI and WHTR | Use BMXBMI directly and BMXWAIST / BMXHT in cm from the body measures file. |
| RELATIVE_HANDGRIP_STRENGTH | [MGX_G](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/MGX_G.htm) and [MGX_H](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/MGX_H.htm) provide MGXH1T1, MGXH1T2, MGXH1T3, MGXH2T1, MGXH2T2 and MGXH2T3. Require MGDEXSTS = 1 and six valid nonnegative trials. Map test order with MGATHAND. Select the mean for the dominant hand via MGD130 (1 right, 2 left, 3 average of both hand means) and divide by BMXBMI. MGDCGSZ measures combined grip and is unused. |
| ALMI and SVR | [DXX_G](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/DXX_G.htm) and [DXX_H](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/DXX_H.htm) supply limb lean mass excluding bone mineral content. Appendicular lean mass in kg = (DXDLALE + DXDRALE + DXDLLLE + DXDRLLE) / 1,000. ALMI divides this sum in kg by (BMXHT / 100)². SVR divides the same mass by DXXVFATA, visceral fat area in cm² from [DXXAG_G](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/DXXAG_G.htm) or [DXXAG_H](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/DXXAG_H.htm). Trunk fat mass DXXTRFAT is a different measurement. |
| T2DM_STRICT | The study phenotype uses diagnosis, treatment, glycemia, pregnancy and age at diagnosis as detailed below. |
| Cardiovascular items | [MCQ160B, MCQ160C, MCQ160D, MCQ160E and MCQ160F](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/MCQ_G.htm) indicate heart failure, coronary disease, angina, heart attack and stroke, respectively. Any code 1 is positive. In the absence of a positive, at least three valid 1 or 2 responses establish a negative. |
| HOMA_IR | Use LBDGLUSI and LBXIN from [GLU_G](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/GLU_G.htm) or GLU_H and [INS_H](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/INS_H.htm). LBXGLU is the mg/dL measure used in diabetes classification. |
| EGDR | Use BMXWAIST and LBXGH. For hypertension combine the means of BPXSY1–BPXSY4 and BPXDI1–BPXDI4 with history BPQ020 and treatment BPQ050A. A negative requires both means below threshold, history code 2 and medication code 2 or missing. |
| SII | Use [CBC_G](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/CBC_G.htm) or [CBC_H](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/CBC_H.htm). Compute LBXPLTSI × LBDNENO / LBDLYMNO from platelets, neutrophils and lymphocytes. |
| HLS4 | Sum four indicators when all are observed. Use SMQ020 and SMQ040 for never or former smoking, ALQ110, ALQ120Q, ALQ120U and ALQ130 for zero or at most seven drinks per week, PAQ605 and PAQ610, PAQ620 and PAQ625, PAQ650 and PAQ655, and PAQ665 and PAQ670 for any qualifying activity on at least two days per week, and BMXBMI from 18.5 to below 25. |
| MORTALITY_COMPETING_CVD and PERMTH_INT | In the [2019 Public-Use Linked Mortality File](https://www.cdc.gov/nchs/data/datalinkage/public-use-linked-mortality-files-data-dictionary.pdf), require ELIGSTAT = 1. MORTSTAT = 0 gives 0 (censored). With MORTSTAT = 1, UCOD_LEADING 001 or 005 gives 1 (heart or cerebrovascular death) and other known causes give 2 (competing death). Leave unknown status missing. Divide positive interview follow-up PERMTH_INT by 12 to obtain years. |

### NHANES diabetes phenotype

For adults aged 20 or older, require RIDEXPRG = 2 for women aged 20–44. Positive evidence includes [DIQ010, DIQ050 or DIQ070](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/DIQ_G.htm) equal to 1, LBXGH ≥6.5%, LBXGLU ≥126 mg/dL with PHAFSTHR ≥8, or an available LBXGLT ≥200 mg/dL. Accept HbA1c values from 3 to 20% and glucose values from 30 to 800 mg/dL. When DIQ010 is 2 or 3, treat skipped treatment responses as negative.

Type 2 support requires oral medication, no insulin, diagnosis at age 30 or older, or insulin alone after diagnosis before age 30 with insulin started more than one year after diagnosis. Determine this interval from RIDAGEYR − DID040 − DID060 in years. Code 666 represents 0.5 years in DID040 and 1/24 year in DID060 in this calculation. Assign 1 when diabetes and type 2 evidence coexist. Assign 0 for complete negative evidence on diagnosis, both treatments, HbA1c and fasting glucose in the absence of a positive classification. Retain uncertainty as missing.

## KNHANES

Use [KDCA KNHANES](https://knhanes.kdca.go.kr/) VI-3, HN15_ALL, year 2015, with 7,380 records before eligibility restrictions. Use ID as the key. Preserve kstrata, psu and wt_itvex for the examination design. Obtain the design identifiers from an authorized release.

- **Demographics.** Use age, sex, educ (1–3 low, 4–5 medium, 6–8 high), BS3_1 (1–2 current smoking, 3 or 8 noncurrent) and DI1_dg (diagnosed hypertension).
- **Examinations.** Take the maximum of valid 2–90 kg observations in GS_mea_r_1, GS_mea_r_2, GS_mea_r_3, GS_mea_l_1, GS_mea_l_2 and GS_mea_l_3. Divide by HE_BMI for relative grip. WHtR = HE_wc / HE_ht in cm.
- **Diseases.** Use DE1_dg for diabetes and DI3_dg, DI5_dg and DI6_dg for stroke, myocardial infarction and angina. Any positive establishes CVD. All three must be negative to exclude CVD.
- **Laboratory measures.** With HE_fst ≥8 hours, use HE_glu / 18.018 in mmol/L and HE_insulin for HOMA_IR. Use HE_TG and HE_glu in mg/dL for TyG. CRP_HDL_C = HE_hsCRP (mg/L) / HE_HDL_st2 (mg/dL). For eGDR use HE_wc and HE_HbA1c plus hypertension from HE_sbp, HE_dbp, DI1_dg and antihypertensive frequency DI1_2. A negative requires complete negative evidence.

## LASI

Use [Harmonized LASI vA.3](https://g2aging.org/harmonized-data/get-data), Wave 1. Map prim_key to merge_id, then left-join LASI_smoken to LASI for r1smoken. Keep r1agey, ragender, raeducl, r1mstat and r1hibpe. With inw1 = 1, use r1gripsum divided by BMI calculated from r1mweight and r1mheight for RHGS_w1. The cleaner multiplies this ratio by r1mbmi. Use r1mwaist and r1mheight for WHtR_w1. Use r1diabe, r1hearte and r1stroke to establish prevalent diabetes and CVD.

## CRELES

Use [ICPSR 35250, Pre-1945 Wave 3, 2009](https://www.icpsr.umich.edu/web/NACDA/studies/35250/versions/V2) and [Harmonized CRELES](https://g2aging.org/creles-downloads). Join the anthropometry and mobility file to the harmonized file by idsujeto and export the key as merge_id. Keep r3agey, ragender, raeducl, r3mstat, r3smoken and r3hibpe. Use the maximum valid grip from k13 and k14 in the range 2–90 kg and divide by r3bmi. Divide k6 (40–200 cm) by 100 and then by r3height (1.10–2.20 m). Use r3diabe, r3hearte and r3stroke for diabetes and CVD. Restrict the join to this cohort and wave.

## Header inventory

Paths are relative to data_raw. This inventory lists the exact case of headers in the extracts. The UKHLS and LASI smoking rows list only the columns selected at import. Survey export bookkeeping fields are omitted. Headers for ancillary measurements can remain in the CSV even when the cleaner does not use them.

| CSV file | Fields |
| --- | --- |
| CHARLS/extract.csv | merge_id, R1MBMI, R3MBMI, RADYEAR, R1AGEY, RAGENDER, RAEDUCL, H1RURAL, R1MSTAT, R1SMOKEN, R3SMOKEN, R1DRINKEV, exb001_1, RHGS_w1, RHGS_w3, WHtR_w1, WHtR_w3, CMM_State_w1, CMM_State_w2, CMM_State_w3, CMM_State_w4, CMM_State_w5, CMM_State_w6_2021, CMM_State_w6_2022, CMM_State_w6_2023, CVD_w1, CVD_w2, CVD_w3, CVD_w4, CVD_w5, CVD_w6_2021, CVD_w6_2022, CVD_w6_2023, MET_w1, Hypertension_w1, Hypertension_w3, eGDR_w1, TyG_w1 |
| CRELES/extract.csv | merge_id, merge_scope, k13, k14, k6, r3bmi, r3height, r3diabe, r3hearte, r3stroke, r3agey, ragender, raeducl, r3mstat, r3smoken, r3mdactx, r3hibpe |
| ELSA/extract.csv | merge_id, r4mbmi, r6mbmi, r8iwstat, r10iwstat, ragender, raeducl, r4agey, r4mstat, r4smoken, r6smoken, r4vgactx_e, RHGS_w4, RHGS_w6, WHtR_w4, WHtR_w6, CMM_State_w4, CMM_State_w6, CMM_State_w8, CMM_State_w10, CVD_w4, CVD_w6, CVD_w8, CVD_w10, Hypertension_w4, Hypertension_w6, eGDR_w4, TyG_w4 |
| HRS/extract.csv | hrs_person_id, r10pmbmi, r11pmbmi, r12pmbmi, r13pmbmi, radyear, r16iwstat, rasex, raeduc, r10agey_e, r11agey_e, r10mstat, r11mstat, r10smoken, r11smoken, r10vgactx, r11vgactx, r10hibpe, r11hibpe, RHGS_w10, RHGS_w11, RHGS_w12, RHGS_w13, WHtR_w10, WHtR_w11, WHtR_w12, WHtR_w13, CMM_State_w10, CMM_State_w11, CMM_State_w12, CMM_State_w13, CMM_State_w14, CMM_State_w16, CVD_w10, CVD_w11, CVD_w12, CVD_w13, CVD_w14, CVD_w16, eGDR_w10, eGDR_w11 |
| KLOSA/extract.csv | merge_id, r1bmi, r3bmi, r1diabe, r3diabe, r5diabe, r7diabe, r8diabe, radyear, r8iwstat, ragender, raeducl, r1agey, r1mstat, r1smoken, r3smoken, r1vigact, r1hibpe, r3hibpe, RHGS_w1, RHGS_w3, CMM_State_w1, CMM_State_w3, CMM_State_w5, CMM_State_w7, CMM_State_w8 |
| KNHANES/extract.csv | ID, year, kstrata, psu, wt_itvex, GS_use, GS_mea_r_1, GS_mea_r_2, GS_mea_r_3, GS_mea_l_1, GS_mea_l_2, GS_mea_l_3, HE_BMI, DE1_dg, DI5_dg, DI6_dg, DI3_dg, sex, age, educ, BS3_1, DI1_dg, wt_ntr, analysis_weight, dietary_analysis_weight, WHtR, TyG, CRP_HDL_C, HOMA_IR, eGDR |
| LASI/extract.csv | merge_id, r1mbmi, r1diabe, r1hearte, r1stroke, r1agey, ragender, raeducl, r1mstat, r1mdactx, r1hibpe, RHGS_w1, WHtR_w1 |
| LASI_smoken/extract.csv | merge_id, r1smoken |
| MHAS/extract.csv | merge_id, r3mbmi, r3diabe, r3hrtatte, r3stroke, r4diabe, r5diabe, r6diabe, radyear, r6iwstat, ragender, raeducl, r3agey, r3mstat, r3smoken, r3vigact, r3hibpe, RHGS_w3, WHtR_w3, CMM_State_w4, CMM_State_w5, CMM_State_w6 |
| NHANES/extract.csv | NHANES__CYCLE, SEQN, SDMVSTRA, SDMVPSU, WTMEC2YR, MCQ160B, MCQ160C, MCQ160D, MCQ160E, MCQ160F, PERMTH_INT, RIDAGEYR, RIAGENDR, RIDRETH1, DMDEDUC2, BMXBMI, RELATIVE_HANDGRIP_STRENGTH, WHTR, SVR, ALMI, HOMA_IR, EGDR, SII, T2DM_STRICT, MORTALITY_COMPETING_CVD, HLS4 |
| SHARE/extract.csv | merge_id, r4bmi, r6bmi, radyear, r9iwstat, country, ragender, raeducl, r4agey, r4mstat, r4smoken, r6smoken, r4vgactx, r4hibpe, r6hibpe, RHGS_w4, RHGS_w6, CMM_State_w4, CMM_State_w6, CMM_State_w8, CMM_State_w9, CVD_w4, CVD_w6, CVD_w8, CVD_w9 |
| SHARE_w67/extract.csv | merge_id, r6agey, r6mstat, r6vgactx, r7bmi, r7agey, r7mstat, r7smoken, r7vgactx, r7hibpe, RHGS_w7, CMM_State_w7, CVD_w7 |
| UKHLS/SN6614_03_b_indresp.csv | pidp, b_qfhigh_dv, b_marstat_dv, b_smnow |
| UKHLS/SN6614_04_a_indresp.csv | pidp, a_hcond3, a_hcond4, a_hcond5, a_hcond6, a_hcond7, a_hcond14 |
| UKHLS/SN6614_05_n_indresp.csv | pidp, n_hcondcode3, n_hcondcode4, n_hcondcode5, n_hcondcode6, n_hcondcode7, n_hcondcode34 |
| UKHLS/SN7251_01_xindresp_ns.csv | pidp, wave, mmgsdval, bmival, wstval, htval, confage, nsex, hyper1 |
| UKHLS/SN7251_02_xlabblood_ns.csv | pidp, hba1c, hscrp |
| UKHLS_long/SN6614_01_b_indresp.csv | pidp, b_hcondn3, b_hcondn4, b_hcondn5, b_hcondn6, b_hcondn7, b_hcondn14 |
| UKHLS_long/SN6614_02_c_indresp.csv | pidp, c_qfhigh_dv, c_hcond3, c_hcond4, c_hcond5, c_hcond6, c_hcond7, c_hcond14, c_hcondn3, c_hcondn4, c_hcondn5, c_hcondn6, c_hcondn7, c_hcondn14 |
| UKHLS_long/SN6614_03_d_indresp.csv | pidp, d_hcondn3, d_hcondn4, d_hcondn5, d_hcondn6, d_hcondn7, d_hcondn14 |
| UKHLS_long/SN6614_04_e_indresp.csv | pidp, e_hcondn3, e_hcondn4, e_hcondn5, e_hcondn6, e_hcondn7, e_hcondn14 |
| UKHLS_long/SN6614_05_f_indresp.csv | pidp, f_hcondn3, f_hcondn4, f_hcondn5, f_hcondn6, f_hcondn7, f_hcondn14 |
| UKHLS_long/SN6614_06_g_indresp.csv | pidp, g_hcondn3, g_hcondn4, g_hcondn5, g_hcondn6, g_hcondn7, g_hcondn14 |
| UKHLS_long/SN6614_07_h_indresp.csv | pidp, h_hcondn3, h_hcondn4, h_hcondn5, h_hcondn6, h_hcondn7, h_hcondn14 |
| UKHLS_long/SN6614_08_i_indresp.csv | pidp, i_hcondn3, i_hcondn4, i_hcondn5, i_hcondn6, i_hcondn7, i_hcondn14 |
| UKHLS_long/SN6614_09_j_indresp.csv | pidp, j_hcondncode3, j_hcondncode4, j_hcondncode5, j_hcondncode6, j_hcondncode7, j_hcondncode34 |
| UKHLS_long/SN6614_10_k_indresp.csv | pidp, k_hcondncode3, k_hcondncode4, k_hcondncode5, k_hcondncode6, k_hcondncode7, k_hcondncode34 |
| UKHLS_long/SN6614_11_l_indresp.csv | pidp, l_hcondncode3, l_hcondncode4, l_hcondncode5, l_hcondncode6, l_hcondncode7, l_hcondncode34 |
| UKHLS_long/SN6614_12_m_indresp.csv | pidp, m_hcondncode3, m_hcondncode4, m_hcondncode5, m_hcondncode6, m_hcondncode7, m_hcondncode34 |
| UKHLS_long/SN6614_13_n_indresp.csv | pidp, n_hcondncode3, n_hcondncode4, n_hcondncode5, n_hcondncode6, n_hcondncode7, n_hcondncode34 |

The source bookkeeping fields for NHANES and KNHANES indicate the original survey dataset, year, row, and survey-specific key. NHANES__CYCLE is required, as is year in KNHANES. Other bookkeeping fields do not enter the analysis. H1RURAL, R1DRINKEV and MET_w1 denote residence, drinking history and activity in CHARLS. Activity items ending in vgactx, vgactx_e, vigact or mdactx are ancillary survey fields. CRELES merge_scope denotes the join level. KNHANES GS_use identifies hand preference, wt_ntr is the nutrition weight and analysis_weight and dietary_analysis_weight are export aliases. None of these ancillary fields determines inclusion or adjustment.

In all four cross-sectional datasets both disease domains must be observed for the prevalent multimorbidity outcome. For any cardiometabolic disease a single positive is sufficient, while absence requires two negatives. The analysis flags unavailable covariates before filling. NHANES lacks marital status, smoking and baseline hypertension as separate adjustment fields in this extract. KNHANES lacks marital status.

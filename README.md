# Muscle–Adiposity Uncoupling, Four-State Diabetes–Cardiovascular Multimorbidity Progression, and Counterfactual Longitudinal Modified Treatment Policies Across 11 Multinational Studies

Harmonization, statistical modeling, and publication-figure code for:

> **Muscle–adiposity uncoupling, asymmetric progression across the diabetes–cardiovascular multimorbidity continuum, and counterfactual gains under longitudinal modified treatment policies across 11 multinational studies**  
> Lunwei Yang<sup>1</sup>, Fengyan Huang<sup>2</sup>, Chuning Zeng<sup>3</sup>, Xiaoying Zhong<sup>4*</sup>  
> <sup>1</sup> Department of Traditional Chinese Medicine, Children's Hospital of Chongqing Medical University, National Clinical Research Center for Children and Adolescents' Health and Diseases, Ministry of Education Key Laboratory of Child Development and Disorders, Chongqing, China  
> <sup>2</sup> The Second Clinical College of Guangzhou University of Chinese Medicine, Guangzhou, China  
> <sup>3</sup> The First Clinical College of Guangzhou University of Chinese Medicine, Guangzhou, China  
> <sup>4</sup> Department of Internal Medicine, Chongqing Nanan District Traditional Chinese and Western Medicine Hospital, Chongqing 400061, China  
> *Correspondence: Xiaoying Zhong (zhongxy119@163.com)*

---

## Study Overview

This repository provides the end-to-end analytic workflow for a two-tier harmonized individual-participant analysis across **11 national and multinational studies spanning 35 sovereign countries (38 cohort-country units; total N = 181,570)**:

- **Tier 1 — Prospective incidence, four-state transitions, multistate life tables, and two-wave LMTP shifts (7 cohorts; N = 106,330 baseline disease-free [S0] adults; 867,525 person-years; 3,786 incident CMM events):**
  - **CHARLS** (China; Harmonized vD, Waves 1–6, 2011–2023; n = 10,047)
  - **HRS** (United States; RAND Longitudinal 2022 v2, Waves 10–16, 2010–2022; n = 9,187)
  - **ELSA** (England; Harmonized vH, Nurse Waves 4, 6, 8, and 10, 2008–2022; n = 5,370)
  - **SHARE** (27 European countries & Israel; Harmonized vG / Release 9.0.0, Waves 4, 6, 7, 8, and 9, 2011–2022; n = 59,820)
  - **KLoSA** (South Korea; Harmonized vE.2, Waves 1, 3, 5, 7, and 8, 2006–2020; n = 6,856)
  - **MHAS** (Mexico; Harmonized vD, Waves 3–6 anthropometric subsample, 2012–2021; n = 1,391)
  - **UKHLS** (United Kingdom; Understanding Society Nurse Waves 2–3 [SN 7251] linked to Waves 1–14 [SN 6614], 2010–2023; n = 13,659)
- **Tier 2 — Whole-body DXA validation, competing cardiovascular mortality, exploratory biomarker mediation, and cross-regional replication (4 external surveys; N = 75,240):**
  - **NHANES** (United States; 2011–2014 examination & whole-body DXA cycles + 2019 National Death Index linkage; n = 9,665)
  - **KNHANES** (South Korea; 2015 dynamometry & biomarker cycle; n = 5,223)
  - **LASI** (India; Harmonized vA.3 Wave 1, 2017–2018; n = 58,751)
  - **CRELES** (Costa Rica; Pre-1945 Cohort Wave 3, 2009; n = 1,601)

---

## Repository Structure

<pre>
mau-cmm-lmtp-multinational/
├── python/
│   ├── 01_clean_harmonize_11cohorts.py      # Harmonizes 11 raw cohort extracts into analysis-ready CSVs
│   ├── ukhls.py                             # UKHLS nurse + annual mainstage longitudinal linkage module
│   ├── cross_sectional.py                   # Tier-2 survey harmonization (NHANES, KNHANES, LASI, CRELES)
│   ├── 02_verify_harmonized_cohorts.py      # Independent data-integrity, coding, and range verification
│   └── requirements.txt                     # Python package versions
├── R/
│   ├── 01_utils_and_setup.R                 # Shared I/O helpers, deterministic seed (20261228), SHA-256 check
│   ├── 02_lmtp_4yr_shift_policies.R         # 5-fold cross-fitted LMTP shift interventions at baseline & year 4
│   ├── 03_multistate_asymmetric_life_expectancy.R  # Four-state Cox, within-high-BMI contrasts, msm, life tables
│   ├── 04_dxa_biomarker_mediation.R         # Survey-weighted NHANES DXA validation & 500-draw mediation
│   ├── 05_external_transportability_and_sensitivities.R # 7-cohort LOCO over nonlinear BMI, REML meta, 12 Cox and two logistic diagnostics
│   ├── 06_publication_figures_400dpi.R      # Fig1–Fig6, FigS1–FigS2 and Graphical_Abstract
│   └── run_all_analyses.R                   # Master R pipeline entry point
├── docs/Cohort_Public_Codebook_Mapping.md   # Cohort data sources, extract fields and derivations
├── CITATION.cff
├── LICENSE
├── .gitignore
└── README.md
</pre>

---

## Data Access and Governance

In accordance with cohort Data Use Agreements, **individual-participant data are not redistributed in this repository** (and .gitignore blocks raw/cleaned participant data files). Access conditions vary. Consult each data provider for registration and release-specific permissions.

1. **CHARLS** (Harmonized CHARLS vD): Peking University Open Research Data / Gateway to Global Aging Data (https://charls.pku.edu.cn/)
2. **HRS** (RAND HRS Longitudinal File 2022 v2): University of Michigan (https://hrs.isr.umich.edu/)
3. **ELSA** (Harmonized ELSA vH, SN 5050) & **UKHLS** (SN 7251 & SN 6614): UK Data Service (https://ukdataservice.ac.uk/)
4. **SHARE** (Release 9.0.0 Waves 4, 6, 7, 8, and 9 / Harmonized SHARE vG): SHARE Research Data Center (doi:10.6103/SHARE.w4.900, doi:10.6103/SHARE.w6.900, doi:10.6103/SHARE.w7.900, doi:10.6103/SHARE.w8.900, doi:10.6103/SHARE.w9.900)
5. **KLoSA** (Harmonized KLoSA vE.2): Korea Employment Information Service (https://survey.keis.or.kr/)
6. **MHAS** (Harmonized MHAS vD): MHAS Data Portal (https://www.mhasweb.org/)
7. **NHANES** (2011–2014 & 2019 Public-Use Linked Mortality Files): US CDC/NCHS (https://wwwn.cdc.gov/nchs/nhanes/)
8. **KNHANES** (2015 cycle): Korea Disease Control and Prevention Agency (https://knhanes.kdca.go.kr/)
9. **LASI** (Harmonized LASI vA.3 Wave 1): IIPS / Gateway to Global Aging Data (https://g2aging.org/)
10. **CRELES** (Wave 3, 2009; ICPSR 35250): NACDA / ICPSR (doi:10.3886/icpsr35250.v2)

---

## Reproduction

### Prepare the input files

Read the [cohort dictionary](docs/Cohort_Public_Codebook_Mapping.md) before exporting any survey files. The harmonizer starts with cohort-specific CSV extracts. Obtain the surveys under their respective access agreements, construct the documented derived fields, and keep all participant files local. Preserve identifiers as text, including leading zeros. Use UTF-8, the documented case-sensitive column names and one row per source key in each extract. Use separate projections for overlapping UKHLS waves so that non-key columns do not repeat at the join.

Save the 30 input files at these paths relative to the repository root.

<pre>
data_raw/CHARLS/extract.csv
data_raw/CRELES/extract.csv
data_raw/ELSA/extract.csv
data_raw/HRS/extract.csv
data_raw/KLOSA/extract.csv
data_raw/KNHANES/extract.csv
data_raw/LASI/extract.csv
data_raw/LASI_smoken/extract.csv
data_raw/MHAS/extract.csv
data_raw/NHANES/extract.csv
data_raw/SHARE/extract.csv
data_raw/SHARE_w67/extract.csv
data_raw/UKHLS/SN6614_03_b_indresp.csv
data_raw/UKHLS/SN6614_04_a_indresp.csv
data_raw/UKHLS/SN6614_05_n_indresp.csv
data_raw/UKHLS/SN7251_01_xindresp_ns.csv
data_raw/UKHLS/SN7251_02_xlabblood_ns.csv
data_raw/UKHLS_long/SN6614_01_b_indresp.csv
data_raw/UKHLS_long/SN6614_02_c_indresp.csv
data_raw/UKHLS_long/SN6614_03_d_indresp.csv
data_raw/UKHLS_long/SN6614_04_e_indresp.csv
data_raw/UKHLS_long/SN6614_05_f_indresp.csv
data_raw/UKHLS_long/SN6614_06_g_indresp.csv
data_raw/UKHLS_long/SN6614_07_h_indresp.csv
data_raw/UKHLS_long/SN6614_08_i_indresp.csv
data_raw/UKHLS_long/SN6614_09_j_indresp.csv
data_raw/UKHLS_long/SN6614_10_k_indresp.csv
data_raw/UKHLS_long/SN6614_11_l_indresp.csv
data_raw/UKHLS_long/SN6614_12_m_indresp.csv
data_raw/UKHLS_long/SN6614_13_n_indresp.csv
</pre>

### Install dependencies

The reference run used Python 3.12.10 and R 4.5.1. In a Python virtual environment, run

    python -m pip install -r python/requirements.txt

In R, install the analysis and reporting packages.

    install.packages(c(
      "data.table", "dplyr", "survival", "cmprsk", "msm", "metafor",
      "lmtp", "SuperLearner", "ife", "future", "nnls", "mediation", "tmle",
      "ggplot2", "patchwork", "cowplot", "ragg", "svglite", "scales",
      "viridis", "RColorBrewer", "gridExtra", "jsonlite", "digest", "MASS"
    ))

The R scripts require R 4.4.0 or later. For comparable figures, use a Cairo-enabled build, Arial, Segoe UI for the exponent in Figure 2D and a local sRGB ICC profile. The PDF creation dates are fixed publication metadata. Actual analysis times are recorded in the execution log. Set MAU_SRGB_ICC to the profile path if the Windows system profile is unavailable. Without a profile, the program warns and saves an untagged JPEG. Parallel model fitting runs four modules. Set MAU_WORKERS to a positive integer to limit the number of additional workers in each of the LMTP and biomarker modules.

### Run from the repository root

    python -B python/01_clean_harmonize_11cohorts.py
    python -B python/02_verify_harmonized_cohorts.py
    Rscript R/run_all_analyses.R

Python writes 15 harmonized CSVs in data_clean/ and a local manifest in results/cleaning_11cohorts_summary.json. R logs the pooled SHA-256 hash and checks all 15 exports and 30 source CSVs against this manifest. Rebuild the manifest through the harmonizer whenever inputs change. Checksums establish consistency within a run. Cohort counts, coding rules and design-specific checks remain tied to the stated survey releases.

The R analysis writes results/numeric_results.json, results/analysis_execution.log, results/runtime_sessionInfo.txt, local model caches in results/cache/ and nine PDF and 400 dpi JPEG figure pairs in figures/. Set R_EXT_RESUME to yes to reuse completed modules with matching input, code, seed and package signatures. Keep local inputs, outputs and caches outside version control.

## Figure files

Each row gives the filename stem used directly by the R renderer. For example, the first row produces figures/Fig1.pdf and figures/Fig1.jpg. The matching layout record is results/cache/Fig1.layout.json.

| Filename stem | Width × height (mm) | Content |
|---|---|---|
| Fig1 | 290 × 204 | Baseline phenotypes, joint density and 12-year CMM risk |
| Fig2 | 290 × 214 | Cohort estimates, meta-analysis, splines and within-high-BMI contrast |
| Fig3 | 295 × 212 | Four-state transitions (A), state occupation by phenotype (B–C), expected years and CMM-free years lost (D–E) |
| Fig4 | 285 × 202 | Modeled risks in three policy specifications (A–C), absolute and relative effects (D), cases averted and numbers needed to shift (E) |
| Fig5 | 290 × 205 | Whole-body DXA, cardiovascular mortality and biomarker mediation |
| Fig6 | 295 × 218 | Prediction, external discrimination, subgroups and sensitivity analyses |
| FigS1 | 285 × 195 | Study flow and selection |
| FigS2 | 280 × 185 | Country-level comparisons and influence of individual cohorts |
| Graphical_Abstract | 300 × 185 | Study design, hazard estimates, disease pathways, grip policies and external replication |

## Statistical output index

The 70 CSV files below support the manuscript, supplementary tables, figures and diagnostic checks. Shared files appear under each relevant table. Table S1 also uses the cohort counts in results/cleaning_11cohorts_summary.json. For Table 2, read the within-high-BMI Model 3 contrast from transition 0 on the overall clock in phase3_multistate_within_bmi.csv. In Table S5, the strict follow-up columns describe 15,513 participants with updated covariates and the baseline follow-up columns describe 15,517 participants in the same three cohorts.

| Display or analysis | Content | CSV files under results/tables/ |
|---|---|---|
| Table 1 | Baseline and follow-up | <code>phase3_transport_table1.csv</code><br><code>phase3_transport_fixed_time_risks.csv</code> |
| Table 2 | Pooled and cohort-specific models, tests and interactions | <code>phase3_transport_table2_models.csv</code><br><code>phase3_transport_primary_tests.csv</code><br><code>phase3_transport_joint.csv</code><br><code>phase3_transport_interaction.csv</code><br><code>phase3_multistate_within_bmi.csv</code><br><code>phase3_multistate_joint_continuous.csv</code><br><code>phase3_transport_evalues.csv</code> |
| Table 2 | Four-phenotype and extreme-pair syntheses | <code>phase3_transport_cohort_hr.csv</code><br><code>phase3_transport_meta.csv</code><br><code>phase3_transport_cohort_pairwise_hr.csv</code><br><code>phase3_transport_pairwise_meta.csv</code> |
| Table 3 | Transition hazards, contrasts and rates | <code>phase3_multistate_cox.csv</code><br><code>phase3_multistate_asymmetry.csv</code><br><code>phase3_multistate_joint.csv</code><br><code>phase3_multistate_within_bmi.csv</code><br><code>phase3_multistate_within_bmi_asymmetry.csv</code><br><code>phase3_multistate_cohort_waves.csv</code> |
| Table 3 | State-specific years and years lost | <code>phase3_multistate_life.csv</code><br><code>phase3_multistate_loss.csv</code><br><code>phase3_multistate_loss_excluding_charls.csv</code> |
| Table 4 | 22 selected LMTP contrasts, including both fixed eight-year rows | <code>phase3_lmtp_table4.csv</code><br><code>phase3_lmtp_contrasts.csv</code><br><code>phase3_lmtp_risks.csv</code> |
| Table 5 | DXA, mortality and biomarker estimates | <code>phase3_mediation_dxa_validation.csv</code><br><code>phase3_mediation_dxa_models.csv</code><br><code>phase3_transport_external_extra.csv</code><br><code>phase3_mediation_mediation.csv</code> |
| Table 5 | Prediction, calibration and survey replication | <code>phase3_transport_prospective_loco_pred.csv</code><br><code>phase3_transport_external_odds.csv</code><br><code>phase3_transport_external_extra.csv</code><br><code>phase3_transport_bmi_benchmark.csv</code><br><code>phase3_transport_transport.csv</code> |
| Table S1 | Study populations and phenotype shares | <code>phase3_transport_architecture.csv</code> |
| Table S2 | Country-level estimates | <code>phase3_transport_countries.csv</code> |
| Table S3 | Visit timing and selection after first diagnosis | <code>phase3_multistate_cohort_waves.csv</code><br><code>phase3_multistate_stage2_selection.csv</code> |
| Table S4 | Fixed-horizon risks, sensitivity models, diagnostics and E-values | <code>phase3_transport_fixed_time_risks.csv</code><br><code>phase3_transport_sensitivity.csv</code><br><code>phase3_transport_cox_diagnostics.csv</code><br><code>phase3_transport_evalues.csv</code> |
| Table S5 | Policy populations, sensitivity contrasts and weights | <code>phase3_lmtp_flow.csv</code><br><code>phase3_lmtp_contrasts.csv</code><br><code>phase3_lmtp_weight_summary.csv</code> |
| Table S6 | Covariate availability before imputation | <code>phase3_transport_missingness.csv</code> |
| Table S7 | Study estimates and MHAS education sensitivity | <code>phase3_transport_cohort_hr.csv</code><br><code>phase3_transport_external_odds.csv</code><br><code>phase3_transport_mhas_check.csv</code><br><code>phase3_transport_meta_check.csv</code> |
| Table S8 | Single-mediator analyses | <code>phase3_mediation_mediation.csv</code> |
| Table S9 | Transition effects by time scale | <code>phase3_multistate_cox.csv</code> |
| Table S10 | Within-BMI and continuous grip contrasts | <code>phase3_multistate_within_bmi.csv</code><br><code>phase3_multistate_joint_continuous.csv</code> |
| Table S11 | Transition intensity ratios | <code>phase3_multistate_intensity.csv</code> |
| Table S12 | Years lost with and without CHARLS | <code>phase3_multistate_loss.csv</code><br><code>phase3_multistate_loss_excluding_charls.csv</code> |
| Table S13 | DXA and cardiovascular mortality regressions | <code>phase3_mediation_dxa_models.csv</code> |
| Table S14 | Internal prediction and external benchmarks | <code>phase3_transport_prospective_loco_pred.csv</code><br><code>phase3_transport_bmi_benchmark.csv</code><br><code>phase3_transport_transport.csv</code> |
| Table S15 | Subgroups and omission of each cohort | <code>phase3_transport_subgroups.csv</code><br><code>phase3_transport_loco.csv</code> |
| LMTP checks | Support, exposure cutoffs and fit messages | <code>phase3_lmtp_support.csv</code><br><code>phase3_lmtp_thresholds.csv</code><br><code>phase3_lmtp_diagnostics.csv</code> |
| DXA checks | Log-transformed ratio, phenotype profiles and ROC points | <code>phase3_mediation_dxa_log_svr.csv</code><br><code>phase3_mediation_dxa_phenotypes.csv</code><br><code>phase3_mediation_dxa_roc.csv</code> |
| Transition checks | Panel counts, model diagnostics, matrices and occupancy | <code>phase3_multistate_panel_counts.csv</code><br><code>phase3_multistate_diagnostics.csv</code><br><code>phase3_multistate_matrices.csv</code><br><code>phase3_multistate_occupation.csv</code> |
| Transition checks | Conditional pathway contrasts, mortality, risk time and rate models | <code>phase3_multistate_joint_continuous_asymmetry.csv</code><br><code>phase3_multistate_mortality.csv</code><br><code>phase3_multistate_risk_time.csv</code><br><code>phase3_multistate_schedules.csv</code> |
| Risk curves | Standardized and Kaplan–Meier risks, exposure densities and splines | <code>phase3_transport_adjusted.csv</code><br><code>phase3_transport_km.csv</code><br><code>phase3_transport_densities.csv</code><br><code>phase3_transport_spline_curves.csv</code><br><code>phase3_transport_spline_tests.csv</code> |
| Sensitivity checks | BRI, continuous adiposity and leave-one-out synthesis | <code>phase3_transport_central_bri.csv</code><br><code>phase3_transport_central_continuous.csv</code><br><code>phase3_transport_loco_meta.csv</code> |
| Score checks | Calibration, coefficients and ROC points | <code>phase3_transport_calibration.csv</code><br><code>phase3_transport_frozen_coefficients.csv</code><br><code>phase3_transport_roc.csv</code> |

## License

The [MIT License](LICENSE) applies to the code. Survey data remain subject to their providers’ terms.

"""Read-only, independent acceptance checks for the 15 harmonized CSVs and audit JSON.

Run after the cleaner with python -B python/02_verify_harmonized_cohorts.py. Uses only the
exported files, pandas and NumPy. Any failed check terminates with nonzero status.
"""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
CLEAN = ROOT / "data_clean"
LONG = ("CHARLS", "HRS", "ELSA", "SHARE", "KLOSA", "MHAS", "UKHLS")
CORE = set(LONG) - {"UKHLS", "SHARE"}
LMTP = set(LONG) - {"UKHLS", "MHAS"}
CROSS = ("NHANES", "KNHANES", "LASI", "CRELES")
ORDER = "mau_pheno4 sex educ_level married smoke_now hypertension person_id".split()
PHENO = ["0_Robust_Normoadipose", "1_Robust_HighAdiposity",
         "2_Dynapenic_Normoadipose", "3_Dynapenic_HighAdiposity"]
STATES = {1: "S0_Healthy", 2: "S1a_Diabetes_First", 3: "S1b_CVD_First", 4: "S2_CMM"}
ENDPOINTS = {"cmm": [4], "any_cmd": [2, 3, 4], "dm": [2, 4], "cvd": [3, 4]}
BASELINES = {"CHARLS": [2011], "HRS": [2010, 2012], "ELSA": [2008],
             "SHARE": [2011, 2015, 2017], "KLOSA": [2006], "MHAS": [2012],
             "UKHLS": [2010.5, 2011.5]}
FOLLOWUP = {"CHARLS": [2013, 2015, 2018, 2020, 2021, 2022, 2023],
            "HRS": [2012, 2014, 2016, 2018, 2022], "ELSA": [2012, 2016, 2022],
            "SHARE": [2015, 2017, 2019, 2022], "KLOSA": [2010, 2014, 2018, 2020],
            "MHAS": [2015, 2018, 2021], "UKHLS": np.arange(2011.5, 2023.5)}
MASTER = """person_id cohort region country_name t0_year age age_group sex educ_level
            married smoke_now hypertension bmi whtr bri grip_kg rhgs rhgs_z rhgs_inv_sd
            mau_resid_z mau_deficit_sd mau_pheno4 mau_pheno4_clin mau_severe_binary
            mau_severe_vs_ref time_cmm event_cmm time_any_cmd event_any_cmd time_dm
            event_dm time_cvd event_cvd competing_cmm_status time_cmm_comp
            first_transition_type complete_covar_flag egdr tyg""".split()


def check(test, message):
    if not test:
        raise AssertionError(message)


def columns(df, names):
    missing = set(names) - set(df.columns)
    check(not missing, f"Missing required columns {sorted(missing)}")


def load(name, cohorts, panel=False):
    print(f"Checking {name}", flush=True)
    df = pd.read_csv(CLEAN / name, low_memory=False, float_precision="round_trip")
    check(len(df) > 0 and set(df.cohort) == set(cohorts), "Empty or incorrect cohorts")
    required = ORDER + ["cohort", "age", "rhgs", "mau_deficit_sd", "rhgs_inv_sd",
                        "mau_severe_binary"]
    columns(df, required)
    check(not df[required].isna().any().any(), "Missing key, exposure or covariate")
    check(np.isfinite(df.select_dtypes("number").fillna(0)).all().all(), "Infinite value")
    check(df.mau_pheno4.iat[0] == PHENO[0] and df.mau_pheno4.isin(PHENO).all(), "Phenotype")
    check(df.sex.isin(["0_Female", "1_Male"]).all(), "Sex codes")
    categories = {
        "educ_level": ["0_Low", "1_Medium", "2_High"],
        "married": ["0_Unmarried", "1_Married_Partnered"],
        "smoke_now": ["0_NonSmoker", "1_CurrentSmoker"],
        "hypertension": ["0_No", "1_Yes"],
    }
    for key, values in categories.items():
        check(df[key].isin(values + ["9_Unknown", "9_Unavailable"]).all(), f"Invalid {key} code")
        if not panel:
            check(df.loc[df.complete_covar_flag.eq(1), key].isin(values).all(), f"Complete {key}")
    minimum = df.cohort.map({"UKHLS": 16, "NHANES": 20, "KNHANES": 19, "CRELES": 60})
    check(df.age.ge(minimum.fillna(45)).all() and df.rhgs.between(.1, 3.5).all(), "Age/RHGS")
    same = df.person_id.eq(df.person_id.shift())
    people = df.loc[~same] if panel else df
    check(people.person_id.is_unique, "Duplicate subject or non-contiguous panel")
    check(people.sort_values(ORDER).index.equals(people.index), "Reference-first sort order")
    ids = people.person_id
    check(ids.str.split("_", n=1).str[0].eq(people.cohort).all()
          and not ids.str.contains(r"(?:\.0+$|\s|_$|_nan$|_<NA>$)").any(), "Identifier")
    for key in df.filter(regex=r"^time_").columns:
        if key != "time_years":
            check(df[key].dropna().gt(0).all(), f"Nonpositive {key}")
    if not panel:
        check(df.complete_covar_flag.isin([0, 1]).all(), "Complete-case flag")
        check(df.bmi.between(12, 70).all() and df.grip_kg.between(2, 90).all(), "BMI/grip")
        np.testing.assert_allclose(df.grip_kg, df.bmi * df.rhgs, atol=1e-7)
        check(df.whtr.dropna().between(.25, 1.05).all(), "WHtR")
        bri = 364.2 - 365.5 * np.sqrt(1 - (df.whtr / np.pi) ** 2)
        np.testing.assert_allclose(df.bri, bri, atol=1e-7)
        check(df.age_group.eq(np.where(df.age < 65, "0_Under65", "1_65Plus")).all(), "Age bands")
    print(f"  {len(df):,} rows, {len(people):,} subjects, reference first")
    return df


def exposures(df):
    """Check fitted residuals via the OLS normal equations, independently of fitting."""
    np.testing.assert_allclose(df.rhgs_inv_sd, -df.rhgs_z)
    np.testing.assert_allclose(df.mau_deficit_sd, -df.mau_resid_z)
    for (cohort, sex), sub in df.groupby(["cohort", "sex"]):
        expected = (sub.rhgs - sub.rhgs.mean()) / sub.rhgs.std()
        np.testing.assert_allclose(sub.rhgs_z, expected, atol=1e-7)
        x = sub.age - sub.age.mean()
        adj = sub.grip_kg - (x @ sub.grip_kg) / (x @ x) * x
        check(sub.low_muscle.eq(adj.le(adj.quantile(1/3))).all(), f"{cohort} {sex} tertile")
        asian = cohort in {"CHARLS", "KLOSA", "KNHANES", "LASI"}
        threshold = (28 if asian else 27) if sex == "1_Male" else (18 if asian else 16)
        check(sub.low_muscle_clin.eq(sub.grip_kg.lt(threshold)).all(),
              f"{cohort} {sex} clinical cut-off")
        for key, size in [("mau_deficit_sd", "bmi"), ("mau_whtr_deficit_sd", "whtr")]:
            group = sub[sub[size].notna()]
            if group.empty:
                continue
            z = group[key]
            check(z.notna().all() and z.corr(group.grip_kg) < 0, f"{cohort} {sex} {key}")
            np.testing.assert_allclose([z.mean(), z.std(), z.corr(group.age),
                                        z.corr(group[size])], [0, 1, 0, 0], atol=1e-7)
    code = df.mau_pheno4.map(dict(zip(PHENO, range(4))))
    high = df.bmi.ge(df.cohort.map({"CHARLS": 24, "KLOSA": 23, "KNHANES": 23, "LASI": 23}).fillna(25))
    check((code % 2 == high).all() and (code // 2 == df.low_muscle).all(), "Phenotype assignment")
    check(df.mau_severe_binary.eq(code == 3).all(), "Severe indicator")
    np.testing.assert_allclose(df.mau_severe_vs_ref, code.map({0: 0, 3: 1}))
    clin = df.mau_pheno4_clin.map(dict(zip(PHENO, range(4))))
    check((clin == 2 * df.low_muscle_clin + high).all(), "Clinical phenotype")
    wc = df.mau_pheno4_whtr.map(dict(zip(PHENO, range(4))))
    np.testing.assert_allclose(wc, (2 * df.low_muscle + df.whtr.ge(.55)).where(df.whtr.notna()))


def check_cox(df, event, exposure, fit):
    """Verify a univariate Cox estimate and CI from risk sets, without statsmodels."""
    time = "time_mort_yr" if event == "event_cvd_mort" else event.replace("event_", "time_")
    x, t, y = df[[exposure, time, event]].dropna().to_numpy(dtype=float).T
    beta = np.log(fit["estimate"])
    weights = np.exp(beta * x)
    _, i = np.unique(t, return_inverse=True)
    cases = np.bincount(i, weights=y).astype(int)
    fraction = np.concatenate([np.arange(v) / v for v in cases if v])
    # Efron removes a fraction of the tied failures at each step in a tie.
    moments = []
    for a in (weights, x * weights, x**2 * weights):
        at_risk = np.bincount(i, weights=a)[::-1].cumsum()[::-1]
        failures = np.bincount(i, weights=a * y)
        moments.append(np.repeat(at_risk, cases) - fraction * np.repeat(failures, cases))
    mean = moments[1] / moments[0]
    check(abs((x * y).sum() - mean.sum()) < 1e-6, "Cox score at fitted coefficient")
    information = (moments[2] / moments[0] - mean**2).sum()
    interval = np.exp(beta + np.array([-1, 1]) * 1.959963984540054 / np.sqrt(information))
    np.testing.assert_allclose(interval, fit["ci95"], rtol=1e-7)


def cohort_audit(df, name, audit):
    a = audit[name]
    check(len(df) == a["n"], "Audit N")
    check(df.country_name.notna().all() and df.country_name.nunique() == a["country_count"]
          == (28 if name == "SHARE" else 1), "Audit countries")
    check(df.mau_pheno4.value_counts().to_dict() == a["phenotypes"], "Audit phenotypes")
    if name in LONG:
        events = [f"event_{e}" for e in ENDPOINTS]
        check(df.t0_year.isin(BASELINES[name]).all(), "Baseline year")
        check(df[[f"time_{e}" for e in ENDPOINTS]].notna().all().all(), "Missing survival time")
        check(df[events].notna().all().all(), "Missing event")
        if name not in ("ELSA", "UKHLS"):
            check(df.competing_cmm_status.isin([0, 1, 2]).all() and df.time_cmm_comp.notna().all(),
                  "Competing risk status/time")
            check(df.competing_cmm_status.eq(1).eq(df.event_cmm).all(), "Competing events")
    else:
        events = ["cmm_prev", "cmd_any_prev", "dm_prev", "cvd_prev"]
        both = df.dropna(subset=["dm_prev", "cvd_prev"])
        check(both.cmm_prev.eq(both.dm_prev * both.cvd_prev).all(), "CMM prevalence")
        check(both.cmd_any_prev.eq((both.dm_prev + both.cvd_prev) > 0).all(), "CMD prevalence")
        if name == "NHANES":
            events.append("event_cvd_mort")
            columns(df, "SVR ALMI HOMA_IR EGDR SII HLS4 PERMTH_INT wtmec4yr SDMVPSU SDMVSTRA".split())
            np.testing.assert_allclose(df.time_mort_yr, df.PERMTH_INT / 12, atol=1e-7)
            status = df.mort_cvd_competing
            check(status.dropna().isin([0, 1, 2]).all(), "Mortality status")
            np.testing.assert_allclose(df.event_cvd_mort, status.map({0: 0, 1: 1, 2: 0}))
            check(df.time_mort_yr.isna().eq(status.isna()).all(), "Mortality availability")
        if name == "KNHANES":
            columns(df, "HOMA_IR eGDR TyG CRP_HDL_C wt_itvex kstrata psu".split())
    for key in events:
        check(df[key].dropna().isin([0, 1]).all() and int(df[key].sum()) == a["events"][key],
              f"{key} values/count")
        check(df[key].count() == a["observed_outcomes"][key], "Outcome denominator")
        for exposure in ("mau_deficit_sd", "rhgs_inv_sd", "mau_severe_vs_ref", "mau_severe_binary"):
            models = a["estimates"][key][exposure]
            sample = df[[key, exposure]].dropna()
            check(len(sample) == models["n"] and int(sample[key].sum()) == models["events"],
                  f"{key} {exposure} model sample")
            check(models["measure"] == ("OR" if key.endswith("_prev") else "HR"), "Measure")
            for model in ("unadjusted", "age_sex_adjusted"):
                value = models[model]["estimate"]
                lo, hi = models[model]["ci95"]
                check(value is not None and 0 < lo and np.less_equal(lo, value) and np.less_equal(value, hi) and np.isfinite(hi),
                      f"{key} {exposure} {model}")
            if models["measure"] == "HR":
                check_cox(df, key, exposure, models["unadjusted"])
            elif exposure.startswith("mau_severe"):
                # Unadjusted binary-exposure odds ratios can be checked directly.
                tab = pd.crosstab(sample[exposure], sample[key]).to_numpy(dtype=float)
                odds_ratio = (tab[0, 0] * tab[1, 1]) / (tab[0, 1] * tab[1, 0])
                np.testing.assert_allclose(odds_ratio, models["unadjusted"]["estimate"])


def panel_check(p, master, audit):
    """Reconstruct each first event from the observed panel, including direct 1→4 jumps."""
    same = p.person_id.eq(p.person_id.shift())
    t, s = p.time_years, p.state_num
    check(s.map(STATES).eq(p.state_label).all(), "State labels")
    check((s[~same] == 1).all() and (t[~same] == 0).all(), "Healthy baseline")
    check(t.diff()[same].gt(0).all() and p.person_id.value_counts().min() > 1, "Panel intervals")
    codes = (s.shift() * 10 + s)[same].astype(int)
    check(codes.isin([11, 12, 13, 14, 22, 24, 33, 34]).all(), "Invalid transition")
    counts = codes.groupby(p.cohort).value_counts()
    for name in p.cohort.unique():
        for i in STATES:
            for j in STATES:
                key = f"{i}→{j}"
                n = counts.get((name, 10*i+j), 0)
                check(n == audit[name]["transitions"][key] == audit[name]["transition_matrix"][i-1][j-1],
                      f"{name} {key}")

    ref = master[master.cohort.isin(p.cohort.unique())].set_index("person_id")
    absent = ref.loc[~ref.index.isin(p.person_id)]
    check(absent.competing_cmm_status.eq(2).all(), "Missing non-death subjects")
    check(set(absent.index) == set(ref.index[ref.death_only_followup.eq(1)]), "Death-only follow-up")
    lookup = ref.index.get_indexer(p.person_id)
    check(np.greater_equal(lookup, 0).all(), "Subjects missing from the pooled table")
    for key in ORDER[:-1] + ["cohort", "age", "rhgs", "mau_deficit_sd", "rhgs_inv_sd", "mau_severe_binary"]:
        check((p[key].to_numpy() == ref[key].to_numpy()[lookup]).all(), f"Panel {key}")
    years = t + ref.t0_year.to_numpy()[lookup]
    for name in p.cohort.unique():
        check(years[same & p.cohort.eq(name)].isin(FOLLOWUP[name]).all(), f"{name} schedule")
    for event, states in ENDPOINTS.items():
        observed = p.loc[s.isin(states)].drop_duplicates("person_id").set_index("person_id")
        expected = ref.loc[ref["event_" + event].eq(1), "time_" + event]
        check(set(observed.index) == set(expected.index), f"{event} cases")
        check((observed.time_years == expected.loc[observed.index]).all(), f"{event} onset times")
    first = p.loc[s.ne(1)].drop_duplicates("person_id").set_index("person_id").state_num
    transition = first.map({2: "1_Diabetes_First", 3: "2_CVD_First", 4: "3_Simultaneous_CMM"})
    check(ref.first_transition_type.eq(transition.reindex(ref.index).fillna("0_Remained_S0")).all(),
          "First transition")


def wide_check(df):
    exposures(df)
    columns(df, """rhgs_t0 bmi_t0 mau_deficit_t0 smoke_t0 htn_t0 state4_t0
                   rhgs_t1 bmi_t1 mau_deficit_t1 smoke_t1 htn_t1 state4_t1
                   incident_cmm_post_t1 time_post_t1 incident_cmd_post_t1 censor_t1 censor_y""".split())
    for a, b in [("rhgs", "rhgs_t0"), ("bmi", "bmi_t0"), ("mau_deficit_sd", "mau_deficit_t0")]:
        np.testing.assert_allclose(df[a], df[b])
    check(df.state4_t0.isin([1, 2, 3]).all() and df.state4_t1.dropna().isin(STATES).all(), "LMTP states")
    check(df.loc[df.cohort.eq("SHARE"), "t0_year"].eq(2011).all(), "SHARE LMTP baseline")
    check(df.rhgs_t1.dropna().between(.1, 3.5).all() and df.bmi_t1.dropna().between(12, 70).all(),
          "T1 measurements")
    check(df.time_post_t1.notna().eq(df.incident_cmm_post_t1.notna()).all(), "Post-T1 availability")
    check((df.t1_year - df.t0_year).eq(4).all(), "Four-year interval")
    check(df.S0_at_T0.eq(df.state4_t0.eq(1)).all(), "T0 landmark")
    np.testing.assert_allclose(df.CMM_free_at_T1, df.state4_t1.map({1: 1, 2: 1, 3: 1, 4: 0}))
    check(df.censor_t1.eq(df.rhgs_t1.isna() | df.state4_t1.isna()).all(), "T1 censoring")
    check(df.censor_y.eq(df.time_post_t1.isna()).all(), "CMM censoring")
    check(df.censor_cmd.eq(df.time_cmd_post_t1.isna()).all(), "CMD censoring")
    check(df.loc[df.incident_cmd_post_t1.notna(), "state4_t1"].eq(1).all(), "CMD risk set")
    check(df.loc[df.incident_cmm_post_t1.notna(), "state4_t1"].isin([1, 2, 3]).all(), "CMM risk set")
    for source, destinations in {2: [2, 4], 3: [3, 4]}.items():
        check(df.loc[df.state4_t0.eq(source), "state4_t1"].dropna().isin(destinations).all(),
              "T1 reversals")
    check(df.mau_deficit_t1.isna().eq(df.rhgs_t1.isna()).all(), "Repeat MAU availability")
    for _, g in df.dropna(subset=["rhgs_t1"]).groupby(["cohort", "sex"]):
        check(g.grip_kg_t1.between(2, 90).all(), "Repeat grip")
        np.testing.assert_allclose(g.grip_kg_t1, g.rhgs_t1 * g.bmi_t1)
        z = g.mau_deficit_t1
        np.testing.assert_allclose([z.mean(), z.std(), z.corr(g.age), z.corr(g.bmi_t1)],
                                   [0, 1, 0, 0], atol=1e-7)
    for key in ["incident_cmd_post_t1", "incident_cmm_post_t1", "censor_t1", "censor_y"]:
        check(df[key].dropna().isin([0, 1]).all(), f"LMTP {key}")


def main():
    manifest = json.loads((ROOT / "results/cleaning_11cohorts_summary.json").read_text("utf-8"))
    audit = manifest["cohorts"]
    check(set(audit) == set(LONG + CROSS), "Expected eleven cohort summaries")
    individual = {name: f"{name}_long_s0.csv" for name in LONG}
    individual.update({name: f"{name}_clean.csv" for name in CROSS})
    pooled, wide = "POOLED_7COHORTS_LONG_S0.csv", "LMTP_5COHORTS_4YR_WIDE.csv"
    all7, core = "MARKOV_PANEL_4STATE_ALL7.csv", "MARKOV_PANEL_4STATE_CORE.csv"
    expected = set(individual.values()) | {pooled, wide, all7, core}
    check({f.name for f in CLEAN.glob("*.csv")} == expected, "Expected exactly the 15 specified CSVs")
    check(set(manifest["files"]) == expected, "Incomplete file audit")
    for name in expected:
        with (CLEAN / name).open("rb") as f:
            check(hashlib.file_digest(f, "sha256").hexdigest() == manifest["files"][name]["sha256"],
                  f"{name} checksum")
    frames = []
    for name, path in individual.items():
        df = load(path, [name])
        exposures(df)
        cohort_audit(df, name, audit)
        if name in LONG:
            frames.append(df)
    master = load(pooled, LONG)
    columns(master, MASTER)
    stack = pd.concat(frames, ignore_index=True).sort_values(ORDER, ignore_index=True)
    pd.testing.assert_frame_equal(master[MASTER], stack[MASTER], check_dtype=False)
    del stack, frames
    wide_check(load(wide, LMTP))
    panel = load(all7, LONG, panel=True)
    panel_check(panel, master, audit)
    subset = load(core, CORE, panel=True)
    panel_check(subset, master, audit)
    pd.testing.assert_frame_equal(subset, panel[panel.cohort.isin(CORE)].reset_index(drop=True),
                                  check_dtype=False)
    print("PASS: all 15 CSVs and eleven cohort summaries agree with the acceptance checks.")


if __name__ == "__main__":
    main()

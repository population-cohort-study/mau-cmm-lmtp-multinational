"""Rebuild the 11-cohort analysis files from the extracted CSVs, without altering inputs.

Run from the project root with Python 3.12 and the packages in python/requirements.txt:
    python python/01_clean_harmonize_11cohorts.py
    python python/02_verify_harmonized_cohorts.py

The wide and S0 analyses have different risk sets. Compute their exposures separately.
Wave relationships use calendar years, including half-years for UKHLS. Death timing
follows the protocol's interval rule and never generates a nonfatal visit.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
RAW, CLEAN, RESULTS = (ROOT / p for p in ("data_raw", "data_clean", "results"))
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd
import scipy
import statsmodels
from statsmodels.discrete.discrete_model import Logit
from statsmodels.duration.hazard_regression import PHReg

from cross_sectional import prepare_cross
from ukhls import prepare_ukhls


# Ordered by interview year. A CHARLS W6 interview is specific to the assessment year.
YEARS = {
    "CHARLS": {"1": 2011, "2": 2013, "3": 2015, "4": 2018, "5": 2020,
               "6_2021": 2021, "6_2022": 2022, "6_2023": 2023},
    "HRS": {"10": 2010, "11": 2012, "12": 2014, "13": 2016, "14": 2018, "16": 2022},
    "ELSA": {"4": 2008, "6": 2012, "8": 2016, "10": 2022},
    "SHARE": {"4": 2011, "6": 2015, "7": 2017, "8": 2019, "9": 2022},
    "KLOSA": {"1": 2006, "3": 2010, "5": 2014, "7": 2018, "8": 2020},
    "MHAS": {"3": 2012, "4": 2015, "5": 2018, "6": 2021},
}
ENTRY = {"CHARLS": ["1"], "HRS": ["10", "11"], "ELSA": ["4"], "SHARE": ["4", "6", "7"],
         "KLOSA": ["1"], "MHAS": ["3"]}
REPEAT = {"CHARLS": {"1": "3"}, "HRS": {"10": "12", "11": "13"},
          "ELSA": {"4": "6"}, "SHARE": {"4": "6"}, "KLOSA": {"1": "3"}}
CORE = ["CHARLS", "HRS", "ELSA", "KLOSA", "MHAS"]
CROSS = ["NHANES", "KNHANES", "LASI", "CRELES"]
DEATH_STATUS = {"HRS": "r16iwstat", "SHARE": "r9iwstat", "KLOSA": "r8iwstat", "MHAS": "r6iwstat"}
COUNTRIES = {
    "CHARLS": ("China", "CHN", "Asia"), "HRS": ("United States", "USA", "North America"),
    "ELSA": ("England", "GBR", "Europe"), "KLOSA": ("South Korea", "KOR", "Asia"),
    "MHAS": ("Mexico", "MEX", "Latin America"), "UKHLS": ("United Kingdom", "GBR", "Europe"),
    "KNHANES": ("South Korea", "KOR", "Asia"), "NHANES": ("United States", "USA", "North America"),
    "CRELES": ("Costa Rica", "CRI", "Latin America"), "LASI": ("India", "IND", "Asia"),
}
SHARE_COUNTRIES = {
    11: ("Austria", "AUT"), 12: ("Germany", "DEU"), 13: ("Sweden", "SWE"),
    14: ("Netherlands", "NLD"), 15: ("Spain", "ESP"), 16: ("Italy", "ITA"),
    17: ("France", "FRA"), 18: ("Denmark", "DNK"), 19: ("Greece", "GRC"),
    20: ("Switzerland", "CHE"), 23: ("Belgium", "BEL"), 25: ("Israel", "ISR"),
    28: ("Czechia", "CZE"), 29: ("Poland", "POL"), 30: ("Ireland", "IRL"),
    31: ("Luxembourg", "LUX"), 32: ("Hungary", "HUN"), 33: ("Portugal", "PRT"),
    34: ("Slovenia", "SVN"), 35: ("Estonia", "EST"), 47: ("Croatia", "HRV"),
    48: ("Lithuania", "LTU"), 51: ("Bulgaria", "BGR"), 53: ("Cyprus", "CYP"),
    55: ("Finland", "FIN"), 57: ("Latvia", "LVA"), 59: ("Malta", "MLT"),
    61: ("Romania", "ROU"), 63: ("Slovakia", "SVK"),
}
LEVELS = np.array(["0_Robust_Normoadipose", "1_Robust_HighAdiposity",
                   "2_Dynapenic_Normoadipose", "3_Dynapenic_HighAdiposity"])
STATES = np.array(["S0_Healthy", "S1a_Diabetes_First", "S1b_CVD_First", "S2_CMM"])
FIRST = np.array(["0_Remained_S0", "1_Diabetes_First", "2_CVD_First", "3_Simultaneous_CMM"])
CATS = ["educ_level", "married", "smoke_now", "hypertension"]
SORT = ["mau_pheno4", "sex", *CATS, "person_id"]
BASE = ["person_id", "cohort", "region", "country_name", "country_iso3", "t0_year", "age",
        "age_group", "sex", *CATS, "bmi", "whtr", "bri", "grip_kg", "rhgs", "rhgs_z",
        "rhgs_inv_sd", "mau_resid_z", "mau_deficit_sd", "mau_whtr_deficit_sd", "low_muscle",
        "low_muscle_clin", "high_adiposity", "mau_pheno4", "mau_pheno4_clin", "mau_pheno4_whtr",
        "mau_severe_binary", "mau_severe_vs_ref", "complete_covar_flag"]
PANEL_COLS = ["person_id", "cohort", "time_years", "state_num", "state_label", "mau_pheno4",
              "mau_deficit_sd", "rhgs_inv_sd", "mau_severe_binary", "age", "sex", *CATS, "rhgs"]
LONG_EVENTS = ["event_cmm", "event_any_cmd", "event_dm", "event_cvd"]
PREVALENCE = ["cmm_prev", "cmd_any_prev", "dm_prev", "cvd_prev"]
Waves = list[tuple[float, pd.Series, pd.Series]]


def counts(series: pd.Series):
    return {str(k): int(v) for k, v in series.value_counts().sort_index().items()}


def read_rand(name: str):
    """Clean normalized ID text before any join. All other extracted columns are numeric."""
    key = "hrs_person_id" if name == "HRS" else "merge_id"
    df = pd.read_csv(RAW / name / "extract.csv", dtype={key: "string"}, low_memory=False)
    ids = df.pop(key).str.strip().str.replace(r"\.0+$", "", regex=True)
    if ids.isna().any() or ids.eq("").any() or not ids.is_unique:
        raise ValueError(f"{name}: missing/duplicate normalized IDs")
    df.columns = df.columns.str.lower()
    screen = df.columns[~df.columns.str.startswith("egdr_")]
    df[screen] = df[screen].mask(df[screen].lt(0))
    df["merge_id"] = ids
    return df


def measurements(df: pd.DataFrame, name: str, w: str):
    """Screen all three quantities together, including for staggered entry and repeat visits."""
    stem = {"HRS": "pmbmi", "KLOSA": "bmi", "SHARE": "bmi"}.get(name, "mbmi")
    bmi, rhgs = df[f"r{w}{stem}"], df[f"rhgs_w{w}"]
    grip = bmi * rhgs
    valid = bmi.between(12, 70) & rhgs.between(.10, 3.50) & grip.between(2, 90)
    return pd.DataFrame(dict(bmi=bmi, rhgs=rhgs, grip_kg=grip)).where(valid)


def components(df: pd.DataFrame, name: str, w: str):
    """Decode sources separately. Positive component evidence survives a missing composite."""
    if name == "MHAS" and w == "3":
        # Both CVD questions must be negative for S0.
        heart = df[["r3hrtatte", "r3stroke"]]
        cvd = (heart == 1).any(axis=1)
        return df.r3diabe, cvd.astype(float).where(cvd | heart.eq(0).all(axis=1))
    s = df[f"cmm_state_w{w}"]
    uses_dm = name in ("KLOSA", "MHAS")
    item = df[f"r{w}diabe" if uses_dm else f"cvd_w{w}"]
    both, neither, single = s.eq(2), s.eq(0), s.eq(1)
    direct = np.select([both | item.eq(1), neither | (single & item.eq(0))], [1., 0.], np.nan)
    other = np.select([both | (single & item.eq(0)), neither | (single & item.eq(1))], [1., 0.], np.nan)
    direct, other = pd.Series(direct, index=df.index), pd.Series(other, index=df.index)
    return (direct, other) if uses_dm else (other, direct)


def prepare_rand(name: str):
    """Assign entry once, before testing age, disease status or follow-up availability."""
    d = read_rand(name)
    audit = {"raw_rows": len(d), "calendar": YEARS[name], "minimum_age": 45}
    if name == "SHARE":
        extra = read_rand("SHARE_w67")
        audit["w67_join"] = {"rows": len(extra), "matched": int(d.merge_id.isin(extra.merge_id).sum())}
        d = d.merge(extra, how="left", on="merge_id", validate="1:1")
        audit["source_countries"] = counts(d.country.map({k: v[0] for k, v in SHARE_COUNTRIES.items()}))
    b = pd.DataFrame({"person_id": name + "_" + d.merge_id})
    if name == "SHARE":
        b["country_name"] = d.country.map({k: v[0] for k, v in SHARE_COUNTRIES.items()})
        b["country_iso3"] = d.country.map({k: v[1] for k, v in SHARE_COUNTRIES.items()})
        b["region"] = np.where(d.country.eq(25), "Asia", "Europe")
    if name == "HRS":
        b["educ_level"] = d.raeduc.map({1: "0_Low", 2: "0_Low", 3: "1_Medium", 4: "2_High", 5: "2_High"})
        sex = d.rasex
    else:
        b["educ_level"] = d.raeducl.map({1: "0_Low", 2: "1_Medium", 3: "2_High"})
        sex = d.ragender
    b["sex"] = sex.map({1: "1_Male", 2: "0_Female"})
    all_waves = {w: components(d, name, w) for w in YEARS[name]}
    audit["unclassified_single_cmd"] = {
        w: int((d[f"cmm_state_w{w}"].eq(1) & dm.isna() & cvd.isna()).sum())
        for w, (dm, cvd) in all_waves.items() if f"cmm_state_w{w}" in d
    }
    # Keep the original indices until every baseline field has been taken from its own wave.
    entries = []
    assigned = pd.Series(False, index=d.index)
    for w in ENTRY[name]:
        exam = measurements(d, name, w)
        take = ~assigned & exam.bmi.notna()
        assigned |= take
        a, x = b.loc[take].join(exam), d.loc[take]
        a["t0_year"] = YEARS[name][w]
        a["age"] = x[f"r{w}agey" + ("_e" if name == "HRS" else "")]
        a["married"] = x[f"r{w}mstat"].map({
            **dict.fromkeys((1, 2, 3), "1_Married_Partnered"),
            **dict.fromkeys((4, 5, 6, 7, 8), "0_Unmarried")})
        a["smoke_now"] = x[f"r{w}smoken"].map({0: "0_NonSmoker", 1: "1_CurrentSmoker"})
        htn = f"hypertension_w{w}" if name in ("CHARLS", "ELSA") else f"r{w}hibpe"
        a["hypertension"] = x[htn].map({0: "0_No", 1: "1_Yes"})
        for field in ("whtr", "egdr", "tyg"):
            a[field] = x.get(f"{field}_w{w}", np.nan)
        dm, cvd = all_waves[w]
        a["state4_t0"] = 1 + dm.loc[take] + 2 * cvd.loc[take]
        if w in REPEAT.get(name, {}):
            t1 = REPEAT[name][w]
            assert YEARS[name][t1] - YEARS[name][w] == 4
            a = a.join(measurements(x, name, t1).add_suffix("_t1"))
            a["smoke_t1"] = x.get(f"r{t1}smoken", np.nan)
            a["htn_t1"] = x.get(f"r{t1}hibpe", x.get(f"hypertension_w{t1}", np.nan))
        entries.append(a)
    b = pd.concat(entries).sort_index()
    audit["valid_exam_by_entry_year"] = counts(b.t0_year)
    age_ok = b.age.ge(45)
    audit["age_eligible"] = int(age_ok.sum())
    b = b.loc[age_ok & b.sex.notna()].copy()
    audit["age_sex_exam_eligible"] = len(b)
    audit["t0_classified"] = int(b.state4_t0.count())
    audit["t0_s0"] = int(b.state4_t0.eq(1).sum())

    # Death linkage is unavailable in ELSA under the specified follow-up rules.
    if name in DEATH_STATUS or name == "CHARLS":
        death_cols = ["radyear", "exb001_1"] if name == "CHARLS" else ["radyear"]
        years = d.loc[b.index, death_cols]
        b["death_year"] = years.where(years.gt(b.t0_year, axis=0)).min(axis=1)
        b["death_flag"] = b.death_year.notna()
        if name in DEATH_STATUS:
            b["death_flag"] |= d.loc[b.index, DEATH_STATUS[name]].isin([5, 6])
    waves = [(YEARS[name][w], dm.loc[b.index].reset_index(drop=True), cvd.loc[b.index].reset_index(drop=True))
             for w, (dm, cvd) in all_waves.items()]
    return b.reset_index(drop=True), waves, audit


def standardize(s: pd.Series):
    return (s - s.mean()) / s.std(ddof=1)


def residual_z(grip: pd.Series, age: pd.Series, size: pd.Series):
    """OLS with intercept, standardized on complete measurements of this stratum only."""
    valid = grip.notna() & age.notna() & size.notna()
    y = grip.loc[valid]
    x = np.column_stack([np.ones(len(y)), age.loc[valid], size.loc[valid]])
    beta = np.linalg.lstsq(x, y.to_numpy(), rcond=None)[0]
    return standardize(y - x @ beta)


def harmonize(b: pd.DataFrame, name: str, audit: dict):
    """Assign reference categories and estimate MAU in one cohort and one analytic sample."""
    b = b.copy()
    b["cohort"] = name
    if name != "SHARE":
        b["country_name"], b["country_iso3"], b["region"] = COUNTRIES[name]
    b["age_group"] = np.where(b.age < 65, "0_Under65", "1_65Plus")
    b["complete_covar_flag"] = b[["age", "sex", *CATS]].notna().all(axis=1).astype("int8")
    audit["covariates"] = {}
    for key in CATS:
        missing = int(b[key].isna().sum())
        b[f"{key}_raw"] = b[key].fillna("9_Unavailable" if missing == len(b) else "9_Unknown")
        if missing == 0:
            fill = None
        elif name == "UKHLS" and key == "hypertension":
            fill = "0_No"
        elif missing == len(b):
            fill = "9_Unavailable"
        else:
            fill = b[key].mode().iloc[0]
        if fill is not None:
            b[key] = b[key].fillna(fill)
        audit["covariates"][key] = {"missing_before": missing, "fill": fill, "levels": counts(b[key])}
    audit["complete_covariates"] = int(b.complete_covar_flag.sum())
    b["whtr"] = b.whtr.where(b.whtr.between(.25, 1.05))
    b["bri"] = 364.2 - 365.5 * np.sqrt(np.clip(1.0 - (b.whtr / np.pi)**2, 0., 1.))
    b["mau_whtr_deficit_sd"] = np.nan
    audit["sex_strata"] = {}
    for sex, sub in b.groupby("sex"):
        i = sub.index
        b.loc[i, "rhgs_z"] = standardize(sub.rhgs)
        b.loc[i, "mau_resid_z"] = residual_z(sub.grip_kg, sub.age, sub.bmi)
        if sub.whtr.notna().any():
            b.loc[i, "mau_whtr_deficit_sd"] = -residual_z(sub.grip_kg, sub.age, sub.whtr)
        # For the primary phenotype, remove the marginal age slope only.
        slope = sub.age.cov(sub.grip_kg) / sub.age.var()
        adjusted = sub.grip_kg - slope * (sub.age - sub.age.mean())
        cut = adjusted.quantile(1 / 3)
        b.loc[i, "low_muscle"] = adjusted.le(cut).astype("int8")
        audit["sex_strata"][sex] = {
            "n": len(sub), "whtr_n": int(sub.whtr.count()),
            "age_mean": sub.age.mean(), "age_slope": slope, "adjusted_grip_tertile": cut,
            "rhgs_mean": sub.rhgs.mean(), "rhgs_sd": sub.rhgs.std(),
        }
    b["rhgs_inv_sd"] = -b.rhgs_z
    b["mau_deficit_sd"] = -b.mau_resid_z
    b["low_muscle"] = b.low_muscle.astype("int8")
    asian = name in ("CHARLS", "KLOSA", "KNHANES", "LASI")
    clinical = np.where(b.sex.eq("1_Male"), 28 if asian else 27, 18 if asian else 16)
    b["low_muscle_clin"] = b.grip_kg.lt(clinical).astype("int8")
    threshold = 24 if name == "CHARLS" else (23 if asian else 25)
    b["high_adiposity"] = b.bmi.ge(threshold).astype("int8")
    b["mau_pheno4"] = LEVELS[2 * b.low_muscle + b.high_adiposity]
    b["mau_pheno4_clin"] = LEVELS[2 * b.low_muscle_clin + b.high_adiposity]
    b["mau_pheno4_whtr"] = LEVELS[2 * b.low_muscle + b.whtr.ge(.55)]
    b.loc[b.whtr.isna(), "mau_pheno4_whtr"] = np.nan
    b["mau_severe_binary"] = b.mau_pheno4.eq(LEVELS[3]).astype("int8")
    b["mau_severe_vs_ref"] = b.mau_pheno4.map({LEVELS[0]: 0, LEVELS[3]: 1})
    audit["bmi_threshold"] = threshold
    audit["phenotypes"] = counts(b.mau_pheno4)
    audit["clinical_phenotypes"] = counts(b.mau_pheno4_clin)
    audit["whtr_phenotypes"] = counts(b.mau_pheno4_whtr)
    front = [k for k in BASE if k in b]
    return b[front + [k for k in b if k not in front]]


def follow_up(b: pd.DataFrame, waves: Waves):
    """Observed times and cumulative states, with NaN time and state 0 for unobserved visits.

    The two bits of (state - 1) represent ever DM and ever CVD. Logical OR prevents
    remission, retains partial positive evidence and permits simultaneous onset.
    """
    t0 = b.t0_year.to_numpy()
    status = b.state4_t0.to_numpy(dtype=np.int8) - 1
    times = np.full((len(b), len(waves)), np.nan)
    states = np.zeros_like(times, dtype=np.int8)
    for j, (year, dm, cvd) in enumerate(waves):
        d, c = dm.loc[b.index].to_numpy(dtype=float), cvd.loc[b.index].to_numpy(dtype=float)
        observed = (year > t0) & (np.isfinite(d) | np.isfinite(c))
        status |= np.where(observed, (d == 1) + 2 * (c == 1), 0).astype(np.int8)
        times[observed, j] = year - t0[observed]
        states[observed, j] = status[observed] + 1
    return times, states


def first_time(times: np.ndarray, event: np.ndarray):
    """First event from the eligible calendar. Missing if none was observed."""
    return np.fmin.reduce(np.where(event, times, np.nan), axis=1)


def transition_counts(panel: pd.DataFrame):
    same = panel.person_id.eq(panel.person_id.shift())
    code = (10 * panel.state_num.shift() + panel.state_num)[same].astype(int)
    if not code.isin([11, 12, 13, 14, 22, 24, 33, 34]).all():
        raise ValueError("Invalid chronic disease transition")
    if not panel.time_years.diff()[same].gt(0).all() or panel.person_id.value_counts().min() < 2:
        raise ValueError("Invalid observation times or singleton panel subject")
    freq = code.value_counts()
    return {f"{i}→{j}": int(freq.get(i * 10 + j, 0)) for i in range(1, 5) for j in range(1, 5)}


def transition_matrix(count: dict[str, int]):
    """Rows are origin states 1-4 and columns are destination states 1-4."""
    return [[count[f"{i}→{j}"] for j in range(1, 5)] for i in range(1, 5)]


def make_panel(b: pd.DataFrame, times: np.ndarray, states: np.ndarray):
    """Include visit zero only for subjects with a real post-baseline assessment."""
    observed = (states > 0) & (np.less_equal(times, b.time_cmm.to_numpy()[:, None]))
    include = np.column_stack([observed.any(axis=1), observed])
    subject, visit = np.nonzero(include)
    columns = [k for k in PANEL_COLS if k in b]
    panel = b[columns].iloc[subject].reset_index(drop=True)
    panel["time_years"] = np.where(visit == 0, 0., times[subject, visit - 1])
    panel["state_num"] = np.where(visit == 0, 1, states[subject, visit - 1])
    panel["state_label"] = STATES[panel.state_num - 1]
    return panel[PANEL_COLS]


def incident(name: str, b: pd.DataFrame, waves: Waves, audit: dict):
    """Construct the incident S0 cohort and its observed, nonfatal state panel."""
    if name == "UKHLS":
        # No prevalent positive record under the specified nurse exclusion algorithm.
        b = b.assign(state4_t0=1, egdr=np.nan, tyg=np.nan)
    b = b.loc[b.state4_t0.eq(1)].copy()
    b = b.drop(columns=b.filter(regex="_t1$").columns)
    times, states = follow_up(b, waves)
    last = np.fmax.reduce(times, axis=1, initial=0)
    linked = "death_flag" in b
    died = b.death_flag.to_numpy() if linked else np.zeros(len(b), dtype=bool)
    elapsed = (b.death_year - b.t0_year).to_numpy() if linked else np.full(len(b), np.nan)
    # If the year is absent or tied with/earlier than a visit, death follows it by 0.5 y.
    death_time = np.where(elapsed > last, np.maximum(.5, elapsed), last + .5)
    censor = np.where(died, death_time, last)
    keep = censor > 0
    audit["followup"] = {
        "entry_s0": len(b), "no_followup": int((~keep).sum()),
        "death_only": int((died & (last == 0)).sum()), "death_linkage": linked,
        "death_timing_fallback": int((died & ~(elapsed > last)).sum()),
        "post_baseline_assessments": {str(y): int((states[:, j] > 0).sum())
                                      for j, (y, _, _) in enumerate(waves)},
    }
    if name == "CHARLS":
        audit["followup"]["multiple_wave6_years"] = int(((states[:, -3:] > 0).sum(axis=1) > 1).sum())
    times, states, censor, died = times[keep], states[keep], censor[keep], died[keep]
    b = harmonize(b.loc[keep].reset_index(drop=True), name, audit)
    outcomes = {"cmm": states == 4, "any_cmd": states > 1,
                "dm": (states == 2) | (states == 4), "cvd": np.greater_equal(states, 3)}
    for key, positive in outcomes.items():
        first = first_time(times, positive)
        b[f"event_{key}"] = np.isfinite(first).astype("int8")
        b[f"time_{key}"] = np.where(np.isfinite(first), first, censor)
    first_state = states[np.arange(len(b)), (states > 1).argmax(axis=1)]
    b["first_transition_type"] = FIRST[np.where(b.event_any_cmd == 1, first_state - 1, 0)]
    b["death_linkage"] = int(linked)
    b["competing_cmm_status"] = np.where(b.event_cmm.eq(1), 1, np.where(died, 2, 0))
    b["time_cmm_comp"] = b.time_cmm
    b["death_only_followup"] = (last[keep] == 0).astype("int8")
    b["state4_t0"] = b.state4_t0.astype("int8")
    if linked:
        b["death_flag"] = b.death_flag.astype("int8")
    panel = make_panel(b, times, states)
    audit["t0_years"] = counts(b.t0_year)
    audit["first_transition_type"] = counts(b.first_transition_type)
    audit["competing_cmm_status"] = counts(b.competing_cmm_status)
    audit["transitions"] = transition_counts(panel)
    audit["transition_matrix"] = transition_matrix(audit["transitions"])
    audit["panel_n"] = panel.person_id.nunique()
    audit["panel_rows"] = len(panel)
    return b, panel


def lmtp(name: str, b: pd.DataFrame, waves: Waves, audit: dict):
    """Retain all CMM-free T0 participants, including those lost before the +4 y visit.

    Event risk sets depend on observed disease history. A missing repeat examination
    can censor the exposure process even when a landmark outcome can be observed.
    """
    eligible_years = [YEARS[name][w] for w in REPEAT[name]]
    b = b.loc[b.t0_year.isin(eligible_years) & b.state4_t0.isin([1, 2, 3])].copy()
    times, states = follow_up(b, waves)
    b = harmonize(b.reset_index(drop=True), name, audit)
    b["state4_t0"] = b.state4_t0.astype("int8")
    b["S0_at_T0"] = b.state4_t0.eq(1).astype("int8")
    b["t1_year"] = b.t0_year + 4
    b["rhgs_t0"], b["bmi_t0"], b["mau_deficit_t0"] = b.rhgs, b.bmi, b.mau_deficit_sd
    b["smoke_t0"] = b.smoke_now.map({"0_NonSmoker": 0, "1_CurrentSmoker": 1})
    b["htn_t0"] = b.hypertension.map({"0_No": 0, "1_Yes": 1})
    b["mau_deficit_t1"] = np.nan
    for _, sub in b.groupby("sex"):
        b.loc[sub.index, "mau_deficit_t1"] = -residual_z(sub.grip_kg_t1, sub.age + 4, sub.bmi_t1)
    for key in ("htn_t1", "smoke_t1"):
        b[key] = b[key].where(b[key].isin([0, 1]))

    s1 = np.where(times == 4, states, 0).max(axis=1)
    b["state4_t1"] = pd.Series(s1).replace(0, np.nan)
    at_risk = (s1 > 0) & (s1 < 4)
    b["CMM_free_at_T1"] = np.where(s1 > 0, at_risk.astype(int), np.nan)
    b["censor_t1"] = ((s1 == 0) | b.rhgs_t1.isna()).astype("int8")
    post = times > 4
    if name == "HRS":
        # For both W10 and W11 entrants the scheduled outcome waves are W14 and W16.
        post &= np.greater_equal(times + b.t0_year.to_numpy()[:, None], YEARS[name]["14"])
    post_times = np.where(post, times - 4., np.nan)
    last = np.fmax.reduce(post_times, axis=1)
    for outcome, risk, event, time_key, censor_key in [
        ("cmm", at_risk, states == 4, "time_post_t1", "censor_y"),
        ("cmd", s1 == 1, states > 1, "time_cmd_post_t1", "censor_cmd"),
    ]:
        observed = risk & np.isfinite(last)
        onset = first_time(post_times, event)
        b[censor_key] = (~observed).astype("int8")
        b[f"incident_{outcome}_post_t1"] = np.where(observed, np.isfinite(onset).astype(int), np.nan)
        b[time_key] = np.where(observed, np.fmin(onset, last), np.nan)
    audit.update(
        n=len(b), t0_years=counts(b.t0_year), t0_states=counts(b.state4_t0), t1_states=counts(b.state4_t1),
        missing_t1={key: int(b[key].isna().sum()) for key in
                    ("state4_t1", "rhgs_t1", "bmi_t1", "mau_deficit_t1", "smoke_t1", "htn_t1")},
        censor_t1=int(b.censor_t1.sum()), censor_y=int(b.censor_y.sum()),
        cmm_at_risk_t1=int(at_risk.sum()), cmd_at_risk_t1=int((s1 == 1).sum()),
        cmm_observed=int(b.incident_cmm_post_t1.count()), cmd_observed=int(b.incident_cmd_post_t1.count()),
        cmm_events=int(b.incident_cmm_post_t1.sum()), cmd_events=int(b.incident_cmd_post_t1.sum()),
    )
    return b.drop(columns=["death_year", "death_flag"], errors="ignore")


def effects(df: pd.DataFrame, outcome: str):
    """Unweighted screening estimates. Prevalent events have no survival time."""
    if outcome == "event_cvd_mort":
        time = "time_mort_yr"
    elif outcome in LONG_EVENTS:
        time = outcome.replace("event_", "time_")
    else:
        time = None
    results = {}
    for exposure in ("mau_deficit_sd", "rhgs_inv_sd", "mau_severe_vs_ref", "mau_severe_binary"):
        sample = df[[outcome, exposure, "age", "sex"] + ([time] if time else [])].dropna()
        y = sample[outcome].to_numpy(dtype=float)
        x = sample[exposure].to_numpy(dtype=float)
        results[exposure] = {
            "n": len(y), "events": int(y.sum()), "measure": "HR" if time else "OR",
            "model": "Cox PH (Efron)" if time else "logistic",
        }
        for adjustment in ("unadjusted", "age_sex_adjusted"):
            design = x[:, None]
            if adjustment == "age_sex_adjusted":
                design = np.column_stack([design, (sample.age - sample.age.mean()) / 10, sample.sex.eq("1_Male")])
            if time:
                fit = PHReg(sample[time].to_numpy(), design, status=y, ties="efron").fit(disp=False)
            else:
                fit = Logit(y, np.column_stack([design, np.ones(len(y))])).fit(disp=False)
                if not fit.mle_retvals["converged"]:
                    raise RuntimeError(f"Logistic fit failed for {outcome}, {exposure}")
            values = np.exp([fit.params[0], *fit.conf_int()[0]])
            if not np.isfinite(values).all() or np.less_equal(values, 0).any():
                raise ValueError(f"Nonfinite estimate for {outcome}, {exposure}")
            results[exposure][adjustment] = {"estimate": values[0], "ci95": values[1:].tolist()}
    return results


def audit_sample(b: pd.DataFrame, audit: dict, endpoints: list[str]):
    audit.update(
        n=len(b), country_count=int(b.country_name.nunique()), countries=counts(b.country_name),
        sex_counts=counts(b.sex), age_range=[float(b.age.min()), float(b.age.max())],
        events={key: int(b[key].sum()) for key in endpoints},
        observed_outcomes={key: int(b[key].count()) for key in endpoints},
        estimates={key: effects(b, key) for key in endpoints},
    )
    if "mort_cvd_competing" in b:
        audit["mort_cvd_competing"] = counts(b.mort_cvd_competing.dropna().astype(int))


def checksum(path: Path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def export(df: pd.DataFrame, filename: str, files: dict):
    """The ONLY CSV writer. Subject-level keys precede elapsed time for panel files."""
    panel = "time_years" in df
    order = SORT + (["time_years"] if panel else [])
    df = df.sort_values(order, kind="stable", ignore_index=True)
    required = order + ["age", "rhgs", "mau_deficit_sd", "cohort"]
    if df.empty or df.mau_pheno4.iat[0] != LEVELS[0] or df[required].isna().any().any():
        raise ValueError(f"{filename}: missing primary fields or missing first reference")
    ids = df.person_id
    if ids.str.contains(r"\.0+$|\s").any() or not ids.str.split("_", n=1).str[0].eq(df.cohort).all():
        raise ValueError(f"{filename}: invalid ID")
    if not panel and not ids.is_unique:
        raise ValueError(f"{filename}: duplicate person")
    times = df.filter(regex="^time_").drop(columns=["time_years"], errors="ignore")
    if times.le(0).any().any() or ("event_cmm" in df and times.isna().any().any()):
        raise ValueError(f"{filename}: invalid survival time")
    info = {
        "rows": len(df), "subjects": ids.nunique(), "first_phenotype": df.mau_pheno4.iat[0],
        "cohort_rows": counts(df.cohort), "missing": {k: int(v) for k, v in df.isna().sum().items()},
        "minimum_observed_times": {k: float(times[k].min()) for k in times},
        "nonpositive_survival_times": int(times.le(0).sum().sum()),
        "missing_primary_exposures": int(df[["rhgs", "mau_deficit_sd", "mau_pheno4"]].isna().sum().sum()),
        "missing_core_covariates": int(df[["age", "sex", *CATS]].isna().sum().sum()),
    }
    if panel:
        info["transitions"] = transition_counts(df)
        info["transition_matrix"] = transition_matrix(info["transitions"])
        info["invalid_transitions"] = sum(info["transitions"][pair] for pair in
                                          ("2→1", "2→3", "3→1", "3→2", "4→1", "4→2", "4→3", "4→4"))
        info["subject_phenotypes"] = counts(df.loc[df.time_years.eq(0), "mau_pheno4"])
    else:
        info["phenotypes"] = counts(df.mau_pheno4)
        info["country_count"] = df.country_name.nunique()
    path = CLEAN / filename
    df.to_csv(path, index=False, encoding="utf-8", lineterminator="\n")
    info["sha256"] = checksum(path)
    files[filename] = info
    print(f"  {filename}: {len(df):,} rows | {info['subjects']:,} subjects", flush=True)
    return df


def main():
    CLEAN.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)
    sources = sorted([*RAW.glob("*/extract.csv"), *RAW.glob("UKHLS*/SN*.csv")])
    manifest = {
        "pipeline": "Multinational 11-cohort muscle-adiposity uncoupling and CMM harmonization pipeline",
        "software": {"python": sys.version.split()[0], "pandas": pd.__version__, "numpy": np.__version__,
                     "scipy": scipy.__version__, "statsmodels": statsmodels.__version__},
        "inputs_sha256": {p.relative_to(ROOT).as_posix(): checksum(p) for p in sources},
        "rules": {
            "ids": "Trimmed string, trailing decimal zeros removed, cohort prefix. Leading zeros preserved.",
            "sort": SORT, "panel_sort": SORT + ["time_years"],
            "physiologic_ranges": {"bmi": [12, 70], "rhgs": [.10, 3.50], "grip_kg": [2, 90], "whtr": [.25, 1.05]},
            "exposures": "Separate analytic sample x cohort x sex, sample SD (ddof=1), OLS with intercept. "
                         "Low muscle uses the lower third of grip adjusted for the marginal age slope.",
            "covariates": "Complete-case flag recorded before filling; raw pre-imputation codes retained in *_raw columns (9_Unknown for sporadic missing responses, 9_Unavailable for uncollected survey items). Primary categorical covariates filled with cohort-specific mode (UKHLS unrecorded nurse hypertension coded 0_No), paired with complete-case and explicit Unknown-category sensitivity models in R.",
            "states": {str(j): label for j, label in enumerate(STATES, 1)},
            "observations": "Post-baseline component evidence is accumulated independently. An explicit positive "
                            "takes precedence over a negative composite or a missing second component. "
                            "A single condition of unknown type cannot determine a four-state visit.",
            "death": "Only CHARLS, HRS, SHARE, KLOSA and MHAS have death linkage. Censor at last assessment "
                     "or death. If death year is unavailable or not later than the last observation, use the "
                     "last observation + 0.5 years. Unlinked cohorts have event/censor codes only.",
            "panels": "Time zero is baseline. Death-only follow-up does not supply a second disease visit. "
                      "Truncated at first CMM. Matrix rows are origins 1-4 and columns are destinations 1-4, "
                      "including self-transitions and simultaneous 1→4.",
            "estimates": "Preliminary unweighted, endpoint-specific complete observations. Cox PH with Efron ties "
                         "for incidence and cause-specific NHANES CVD mortality. Logistic odds ratios for prevalence. "
                         "Wald 95% intervals. Adjustment uses continuous age and sex. No causal interpretation.",
            "countries": "Country labels distinguish ELSA (England) and UKHLS (United Kingdom), both GBR. "
                         "SHARE code 30 (Ireland) has no entry-wave grip measurement.",
        },
        "cohorts": {}, "files": {},
        "lmtp": {
            "cohorts": {},
            "definition": "T0 includes all eligible participants in states 1-3. T1 is +4 years. "
                          "State at T1 requires a disease assessment and carries prior positive diagnoses. "
                          "T1 MAU uses valid repeat exams and baseline age + 4. Smoking and hypertension are 0/1. "
                          "HRS has neither T1 item. Missing repeat responses are never copied from baseline. "
                          "HRS outcomes are assessed at W14/W16, including cumulative diagnoses.",
            "censoring": "censor_t1=1 means unavailable repeat exposure or disease assessment. censor_y=1 means "
                         "a post-T1 CMM endpoint is unavailable, including those outside the CMM-free T1 risk set. "
                         "censor_cmd is analogous for state 1 at T1. Time is years from T1 to first event or last "
                         "post-T1 disease assessment. Unobservable outcomes and their times are left missing.",
        },
    }
    files = manifest["files"]
    longitudinal, panels, wide = [], [], []
    countries = {}
    for name in [*YEARS, "UKHLS", *CROSS]:
        print(f"Processing {name}", flush=True)
        if name in CROSS:
            b, audit = prepare_cross(name, RAW)
            df = harmonize(b, name, audit)
            endpoints = PREVALENCE + (["event_cvd_mort"] if name == "NHANES" else [])
            filename = f"{name}_clean.csv"
        else:
            b, waves, audit = prepare_ukhls(RAW) if name == "UKHLS" else prepare_rand(name)
            if name in REPEAT:
                landmark = {}
                wide.append(lmtp(name, b, waves, landmark))
                manifest["lmtp"]["cohorts"][name] = landmark
            df, panel = incident(name, b, waves, audit)
            panels.append(panel)
            longitudinal.append(df)
            endpoints = LONG_EVENTS
            filename = f"{name}_long_s0.csv"
        audit_sample(df, audit, endpoints)
        manifest["cohorts"][name] = audit
        countries.update(dict(df[["country_name", "country_iso3"]].drop_duplicates().values))
        export(df, filename, files)

    pooled = export(pd.concat(longitudinal, ignore_index=True), "POOLED_7COHORTS_LONG_S0.csv", files)
    export(pd.concat(wide, ignore_index=True), "LMTP_5COHORTS_4YR_WIDE.csv", files)
    all7 = export(pd.concat(panels, ignore_index=True), "MARKOV_PANEL_4STATE_ALL7.csv", files)
    core = export(all7.loc[all7.cohort.isin(CORE)], "MARKOV_PANEL_4STATE_CORE.csv", files)
    if len(files) != 15 or manifest["cohorts"]["SHARE"]["country_count"] != 28:
        raise ValueError("Unexpected export or SHARE country count")
    manifest["totals"] = {
        "country_labels": countries, "country_label_count": len(countries),
        "unique_iso3_count": len(set(countries.values())),
        "longitudinal_n": len(pooled), "cross_sectional_n": sum(manifest["cohorts"][c]["n"] for c in CROSS),
        "pooled_events": {key: int(pooled[key].sum()) for key in LONG_EVENTS},
        "lmtp_n": sum(map(len, wide)), "all7_panel_n": all7.person_id.nunique(),
        "core_panel_n": core.person_id.nunique(),
    }
    path = RESULTS / "cleaning_11cohorts_summary.json"
    path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8", newline="\n")
    print(f"Saved {path.relative_to(ROOT)}", flush=True)


if __name__ == "__main__":
    main()

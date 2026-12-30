"""Prepare the four cross-sectional extracts before within-sample standardization."""

from pathlib import Path

import numpy as np
import pandas as pd


def _cross_ids(ids: pd.Series):
    """Use source text to preserve leading zeros and all digits of LASI IDs."""
    clean = ids.str.strip().str.replace(r"\.0+$", "", regex=True)
    if clean.isna().any() or clean.eq("").any() or not clean.is_unique:
        raise ValueError(f"Missing or nonunique {ids.name} after ID normalization")
    return clean


def _known_any(items: pd.DataFrame):
    """A positive resolves the composite. A negative needs all components."""
    yes = items.eq(1).any(axis=1)
    return yes.astype(float).where(yes | items.eq(0).all(axis=1))


def _cross_nhanes(d: pd.DataFrame, out: pd.DataFrame, audit: dict):
    """Keep the entire eligible MEC sample, with separate outcome denominators."""
    out["cycle"] = d["NHANES__CYCLE"]
    out["educ_level"] = d["DMDEDUC2"].map({
        1: "0_Low", 2: "0_Low", 3: "1_Medium", 4: "2_High", 5: "2_High",
    })
    out["bmi"] = d["BMXBMI"]
    out["rhgs"] = d["RELATIVE_HANDGRIP_STRENGTH"]
    out["grip_kg"] = out.rhgs * out.bmi
    out["whtr"] = d["WHTR"]
    out["dm_prev"] = d["T2DM_STRICT"].where(d["T2DM_STRICT"].isin([0, 1]))
    items = d[[f"MCQ160{x}" for x in "BCDEF"]]
    valid = items.isin([1, 2]).sum(axis=1)
    yes = items.eq(1).any(axis=1)
    out["cvd_prev"] = yes.astype(float).where(yes | valid.ge(3))
    for field in ("SVR", "ALMI", "HOMA_IR", "EGDR", "SII", "HLS4", "RIDRETH1"):
        out[field] = d[field]
    for field in ("SDMVPSU", "SDMVSTRA"):
        out[field] = d[field].astype("Int64")
    out["wtmec4yr"] = d["WTMEC2YR"] / 2.0
    out["PERMTH_INT"] = d["PERMTH_INT"].where(d["PERMTH_INT"].gt(0))
    out["time_mort_yr"] = out["PERMTH_INT"] / 12.0
    status = d["MORTALITY_COMPETING_CVD"]
    out["mort_cvd_competing"] = status.where(status.isin([0, 1, 2]))
    out["event_cvd_mort"] = status.map({0: 0, 1: 1, 2: 0})
    audit.update(
        t2dm_strict_known_after_seqn=int(out.dm_prev.count()),
        cycles_after_seqn=out.cycle.value_counts().to_dict(),
        grip_source="RELATIVE_HANDGRIP_STRENGTH multiplied by BMXBMI",
        cvd_rule="Any MCQ160B-F yes indicates CVD. A negative needs at least three valid responses.",
        mortality_coding={"0": "censored", "1": "CVD death", "2": "other death"},
        mortality_missing="Keep unlinked adults for nonmortality analyses only.",
    )


def _cross_knhanes(d: pd.DataFrame, out: pd.DataFrame):
    """Select the maximum valid grip trial across both hands."""
    out["year"] = d["year"]
    out["educ_level"] = d["educ"].map({
        1: "0_Low", 2: "0_Low", 3: "0_Low", 4: "1_Medium", 5: "1_Medium",
        6: "2_High", 7: "2_High", 8: "2_High",
    })
    out["smoke_now"] = d["BS3_1"].map({
        1: "1_CurrentSmoker", 2: "1_CurrentSmoker", 3: "0_NonSmoker", 8: "0_NonSmoker",
    })
    out["hypertension"] = d["DI1_dg"].map({0: "0_No", 1: "1_Yes"})
    out["bmi"] = d["HE_BMI"]
    trials = d[[f"GS_mea_{hand}_{i}" for hand in "rl" for i in (1, 2, 3)]]
    out["grip_kg"] = trials.where(trials.ge(2) & trials.le(90)).max(axis=1)
    out["rhgs"] = out.grip_kg / out.bmi.where(out.bmi.gt(0))
    out["whtr"] = d["WHtR"]
    out["dm_prev"] = d["DE1_dg"].where(d["DE1_dg"].isin([0, 1]))
    out["cvd_prev"] = _known_any(d[["DI5_dg", "DI6_dg", "DI3_dg"]])
    for field in ("HOMA_IR", "eGDR", "TyG", "CRP_HDL_C", "wt_itvex"):
        out[field] = d[field]
    out["kstrata"] = d.kstrata.astype("Int64")
    out["psu"] = d.psu.str.strip().str.replace(r"\.0+$", "", regex=True)


def _cross_harmonized(cohort: str, d: pd.DataFrame, out: pd.DataFrame):
    """Use only the specified LASI wave 1 and CRELES pre-1945 wave 3 items."""
    w = "r1" if cohort == "LASI" else "r3"
    out["educ_level"] = d["raeducl"].map({1: "0_Low", 2: "1_Medium", 3: "2_High"})
    out["married"] = d[w + "mstat"].map({
        **dict.fromkeys((1, 2, 3), "1_Married_Partnered"),
        **dict.fromkeys((4, 5, 6, 7, 8), "0_Unmarried"),
    })
    out["smoke_now"] = d[w + "smoken"].map({0: "0_NonSmoker", 1: "1_CurrentSmoker"})
    out["hypertension"] = d[w + "hibpe"].map({0: "0_No", 1: "1_Yes"})
    out["dm_prev"] = d[w + "diabe"].where(d[w + "diabe"].isin([0, 1]))
    out["cvd_prev"] = _known_any(d[[w + "hearte", w + "stroke"]])
    if cohort == "LASI":
        out["bmi"] = d.r1mbmi
        out["rhgs"] = d.RHGS_w1
        out["grip_kg"] = out.rhgs * out.bmi
        out["whtr"] = d.WHtR_w1
    else:
        trials = d[["k13", "k14"]]
        # Applying the universal trial range also excludes CRELES codes ≥95.
        out["grip_kg"] = trials.where(trials.ge(2) & trials.le(90)).max(axis=1)
        out["bmi"] = d.r3bmi
        out["rhgs"] = out.grip_kg / out.bmi.where(out.bmi.gt(0))
        waist_m = d.k6.where(d.k6.between(40, 200)) / 100.0
        out["whtr"] = waist_m / d.r3height.where(d.r3height.between(1.10, 2.20))


def prepare_cross(cohort: str, raw: Path):
    """Return the eligible sample with unimputed covariates and an audit of selection."""
    key, age, sex, minimum_age = {
        "NHANES": ("SEQN", "RIDAGEYR", "RIAGENDR", 20),
        "KNHANES": ("ID", "age", "sex", 19),
        "LASI": ("merge_id", "r1agey", "ragender", 45),
        "CRELES": ("merge_id", "r3agey", "ragender", 60),
    }[cohort]
    d = pd.read_csv(raw / cohort / "extract.csv", dtype={key: "string"}, low_memory=False)
    audit = dict(raw_rows=len(d), minimum_age=minimum_age)
    if cohort == "NHANES":
        d = d.loc[d.SEQN.notna()].copy()
        if len(d) != 19931 or set(d.NHANES__CYCLE) != {"2011-2012", "2013-2014"}:
            raise ValueError("Unexpected NHANES cycles or SEQN count")
    if cohort == "KNHANES" and (len(d) != 7380 or not d.year.eq(2015).all()):
        raise ValueError("Unexpected KNHANES year or row count")
    d[key] = _cross_ids(d[key])
    audit["unique_source_ids"] = len(d)
    if cohort == "LASI":
        smoking = pd.read_csv(raw / "LASI_smoken" / "extract.csv",
                              usecols=[key, "r1smoken"], dtype={key: "string"})
        smoking[key] = _cross_ids(smoking[key])
        audit["smoking_join"] = dict(rows=len(smoking), matched=int(d[key].isin(smoking[key]).sum()))
        d = d.merge(smoking, on=key, how="left", validate="one_to_one")
    numeric = d.select_dtypes(include="number").columns.difference(["EGDR", "eGDR"])
    d[numeric] = d[numeric].mask(d[numeric].lt(0))
    out = pd.DataFrame({
        "person_id": cohort + "_" + d[key],
        "age": d[age],
        "sex": d[sex].map({1: "1_Male", 2: "0_Female"}),
    })
    unavailable = {
        "NHANES": ["married", "smoke_now", "hypertension"], "KNHANES": ["married"],
    }.get(cohort, [])
    audit["unavailable_covariates"] = unavailable
    for col in unavailable:
        out[col] = pd.Series(index=d.index, dtype="string")
    audit["cvd_rule"] = "Any positive diagnosis, or all components negative. Otherwise missing."
    if cohort == "NHANES":
        _cross_nhanes(d, out, audit)
    elif cohort == "KNHANES":
        _cross_knhanes(d, out)
    else:
        _cross_harmonized(cohort, d, out)
    out["whtr"] = out.whtr.where(out.whtr.between(0.25, 1.05))
    age_ok = out.age.ge(minimum_age)
    sex_ok = age_ok & out.sex.notna()
    bmi_ok = sex_ok & out.bmi.between(12, 70)
    grip_ok = bmi_ok & out.grip_kg.between(2, 90)
    eligible = grip_ok & out.rhgs.between(0.10, 3.50)
    out = out.loc[eligible].reset_index(drop=True)
    audit["selection_remaining"] = {
        "age": int(age_ok.sum()), "sex": int(sex_ok.sum()), "bmi": int(bmi_ok.sum()),
        "grip_kg": int(grip_ok.sum()), "rhgs": len(out),
    }
    audit["composites"] = ("CMM requires both statuses observed. Any CMD requires a positive "
                           "diagnosis or both statuses negative.")
    out["cmm_prev"] = out.dm_prev * out.cvd_prev
    out["cmd_any_prev"] = _known_any(out[["dm_prev", "cvd_prev"]])
    if cohort == "NHANES":
        out["cmm_binary"] = out.cmm_prev
        audit.update(
            mortality_linked=int((out.time_mort_yr.notna() & out.mort_cvd_competing.notna()).sum()),
            mortality_time_missing=int(out.time_mort_yr.isna().sum()),
            t2dm_strict_known_eligible=int(out.dm_prev.count()),
            cycles_eligible=out.cycle.value_counts().to_dict(),
        )
    return out, audit

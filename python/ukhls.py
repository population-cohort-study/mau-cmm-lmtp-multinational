"""Build the UKHLS nurse baseline and annual disease observations."""

from pathlib import Path

import pandas as pd


def prepare_ukhls(raw: Path):
    """Left-link the 18 SN7251/SN6614 extracts using validated integer pidp.

    Return eligible nurse baselines before the follow-up restriction, a list
    of (year, diabetes, CVD) series aligned to those baselines, and counts.
    """
    uk, annual = raw / "UKHLS", raw / "UKHLS_long"
    nurse = uk / "SN7251_01_xindresp_ns.csv"
    sources = [
        uk / "SN7251_02_xlabblood_ns.csv",
        uk / "SN6614_03_b_indresp.csv",
        uk / "SN6614_04_a_indresp.csv",
        uk / "SN6614_05_n_indresp.csv",
        *(annual / f"SN6614_{i:02d}_{w}_indresp.csv"
          for i, w in enumerate("bcdefghijklmn", 1)),
    ]
    fields = {
        "pidp", "mmgsdval", "bmival", "wstval", "htval", "confage", "nsex",
        "hyper1", "hba1c", "hscrp", "b_qfhigh_dv", "c_qfhigh_dv",
        "b_smnow", "b_marstat_dv",
    }

    def read_survey(path):
        frame = pd.read_csv(
            path, dtype={"pidp": "string"},
            usecols=lambda c: c in fields or "_hcond" in c or (path == nurse and c == "wave"),
        )
        key = frame.pidp.str.strip().str.replace(r"\.0+$", "", regex=True)
        if not key.str.match(r"[0-9]+$").all() or key.isna().any():
            raise ValueError(f"Missing or non-integer pidp in {path.name}")
        frame["pidp"] = key.astype("int64")
        if not frame.pidp.is_unique:
            raise ValueError(f"Duplicate pidp in {path.name}")
        return frame.set_index("pidp")

    d = read_survey(nurse)
    audit = {"nurse_n": len(d), "joins": {}}
    for path in sources:
        right = read_survey(path)
        matched = int(d.index.isin(right.index).sum())
        audit["joins"][path.name] = {"input": len(right), "matched": matched}
        d = d.join(right, how="left", validate="one_to_one")
    d = d.copy().reset_index()

    # Save skip information only to quantify the effect of counting an
    # inapplicable item as a visit. It cannot establish absence of disease.
    skip = d.filter(regex=r"_hcond(n|ncode)(14|34)$").eq(-8)
    d["b_smnow"] = d.b_smnow.replace(-8, 2)  # specific never-smoker exception
    d = d.mask(d.lt(0))
    valid = d.wave.isin([2, 3]) & d.confage.ge(16) & d.nsex.isin([1, 2])
    audit["age_sex_wave_eligible"] = int(valid.sum())
    rhgs = d.mmgsdval / d.bmival.where(d.bmival.between(12, 70))
    valid &= d.mmgsdval.between(2, 90) & rhgs.between(0.10, 3.50)
    audit["anthropometry_eligible"] = int(valid.sum())

    def disease(frame, prefix, dm_code=14):
        """Map observed responses only. All missing CVD items yield NaN."""
        dm = frame[f"{prefix}{dm_code}"]
        cvd = frame[[f"{prefix}{i}" for i in range(3, 8)]]
        return dm.where(dm.isin([0, 1])), cvd.where(cvd.isin([0, 1])).max(axis=1)

    adm, acvd = disease(d, "a_hcond")
    bdm, bcvd = disease(d, "b_hcondn")
    cdm, ccvd = disease(d, "c_hcond")
    # Apply the specified *positive exclusion* rule. The listed questions
    # are not observed for every entrant, especially at the W3 nurse visit.
    dm0 = pd.concat([adm, bdm.where(d.wave.eq(2)), cdm.where(d.wave.eq(3))], axis=1).max(axis=1)
    cvd0 = pd.concat([acvd, bcvd.where(d.wave.eq(2)), ccvd.where(d.wave.eq(3))], axis=1).max(axis=1)
    diabetic = dm0.eq(1) | d.hba1c.ge(48)
    cardiac = cvd0.eq(1)
    keep = valid & ~(diabetic | cardiac)
    audit["baseline_excluded"] = {
        "diabetes_including_hba1c": int((valid & diabetic).sum()),
        "cvd": int((valid & cardiac).sum()),
        "both": int((valid & diabetic & cardiac).sum()),
        "either": int((valid & ~keep).sum()),
    }
    audit["eligible_before_followup"] = int(keep.sum())
    audit["baseline_method"] = (
        "Excluded observed positives on a_hcond, nurse-wave-specific b_hcondn or "
        "c_hcond, or HbA1c ≥ 48. A missing history does not confirm absence of disease."
    )
    no_history = dm0.isna() & cvd0.isna()
    audit["baseline_without_observed_dm_or_cvd_questionnaire_by_nurse_wave"] = {
        str(w): int((keep & d.wave.eq(w) & no_history).sum()) for w in [2, 3]
    }
    audit["baseline_without_any_questionnaire_or_hba1c"] = int((keep & no_history & d.hba1c.isna()).sum())
    no_history = no_history.loc[keep].reset_index(drop=True)
    d = d.loc[keep].reset_index(drop=True)
    skip = skip.loc[keep].reset_index(drop=True)
    education = d.b_qfhigh_dv.fillna(d.c_qfhigh_dv)
    waist = d.wstval.where(d.wstval.between(40, 200))
    height = d.htval.where(d.htval.between(120, 220))
    whtr = waist / height
    labels = {
        1: "1_normotensive untreated", 2: "2_normotensive treated",
        3: "3_hypertensive treated", 4: "4_hypertensive untreated",
    }
    audit["hyper1_dictionary"] = {str(k): v for k, v in labels.items()}
    audit["hypertension_note"] = (
        "UKHLS nurse hypertension coding: 1 (normotensive untreated) → 0_No; "
        "2 (normotensive treated), 3 (hypertensive treated), 4 (hypertensive untreated) → 1_Yes."
    )
    educ_map = {
        **dict.fromkeys((1, 2, 3, 4, 5, 6), "2_High"),
        **dict.fromkeys((7, 8, 9, 10, 11, 12), "1_Medium"),
        **dict.fromkeys((13, 14, 15, 16, 96), "0_Low"),
    }
    baseline = pd.DataFrame({
        "person_id": "UKHLS_" + d.pidp.astype(str),
        "t0_year": 2008.5 + d.wave,
        "age": d.confage,
        "sex": d.nsex.map({1: "1_Male", 2: "0_Female"}),
        "educ_level": education.map(educ_map),
        "married": d.b_marstat_dv.clip(upper=3).map({
            1: "1_Married_Partnered", 2: "1_Married_Partnered", 3: "0_Unmarried",
        }),
        "smoke_now": d.b_smnow.map({1: "1_CurrentSmoker", 2: "0_NonSmoker"}),
        "hypertension": d.hyper1.map({1: "0_No", 2: "1_Yes", 3: "1_Yes", 4: "1_Yes"}),
        "hyper1": d.hyper1.where(d.hyper1.isin(labels)).astype("Int64"),
        "hypertension_dictionary": d.hyper1.map(labels),
        "baseline_questionnaire_observed": (~no_history).astype("int8"),
        "grip_kg": d.mmgsdval,
        "bmi": d.bmival,
        "rhgs": d.mmgsdval / d.bmival,
        "whtr": whtr.where(whtr.between(0.25, 1.05)),
        "hba1c": d.hba1c,
        "hscrp": d.hscrp,
    })

    audit["followup_method"] = (
        "Observed 0/1 responses only. c-i use hcondn14 (diabetes), j-n use "
        "hcondncode34 (type 2 diabetes). Items 3-7 measure CVD. Complementary "
        "history batteries c_hcond and n_hcondcode fill missing new-condition "
        "batteries. No nurse-wave or earlier reports count as follow-up."
    )
    audit["waves"] = {}
    observed = pd.Series(False, index=d.index)
    inapplicable = observed.copy()
    waves = []
    for k, w in enumerate("cdefghijklmn", 3):
        prefix, code = (f"{w}_hcondn", 14) if k < 10 else (f"{w}_hcondncode", 34)
        dm, cvd = disease(d, prefix, code)
        post = d.wave.lt(k)
        primary = dm.notna() & cvd.notna()
        if w in ("c", "n"):
            extra_dm, extra_cvd = disease(d, "c_hcond" if w == "c" else "n_hcondcode", code)
            dm, cvd = dm.fillna(extra_dm), cvd.fillna(extra_cvd)
        dm, cvd = dm.where(post), cvd.where(post)
        assessed = dm.notna() & cvd.notna()
        skipped = post & ~assessed & skip[f"{prefix}{code}"]
        audit["waves"][w] = {
            "year": 2008.5 + k, "assessed": int(assessed.sum()),
            "history_supplement": int((assessed & ~primary).sum()),
            "inapplicable_excluded": int(skipped.sum()),
        }
        observed |= assessed
        inapplicable |= skipped
        waves.append((2008.5 + k, dm, cvd))
    audit["observed_followup_n"] = int(observed.sum())
    audit["with_followup_but_no_baseline_questionnaire"] = int((observed & no_history).sum())
    audit["with_followup_but_no_baseline_questionnaire_or_hba1c"] = int(
        (observed & no_history & d.hba1c.isna()).sum()
    )
    audit["additional_people_if_minus8_counted_as_assessment"] = int((inapplicable & ~observed).sum())
    return baseline, waves, audit

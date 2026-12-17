import numpy as np
import pandas as pd
import pytest

from demeval.coreg import estimate_shift
from demeval.screening import decisions, flag, screened_stats


def _terrain(r, c):
    return 300 + 40 * np.sin(c / 37.0) * np.cos(r / 53.0) + 0.3 * r + 25 * np.sin((r + c) / 91.0)


@pytest.mark.parametrize("east_m,north_m", [(4.5, -2.0), (0.0, 0.0), (-1.2, 3.3)])
def test_recovers_planted_displacement(east_m, north_m):
    res = 15.0
    n = 400
    r, c = np.mgrid[0:n, 0:n].astype(float)
    ref = _terrain(r, c)
    # GEM-15 features displaced by (east, north): GEM(p) = REF(p - d)
    d_col, d_row = east_m / res, -north_m / res
    gem = _terrain(r - d_row, c - d_col) + 0.25 + np.random.default_rng(3).normal(0, 0.3, ref.shape)
    gem[::37, ::41] += 15  # a few blunders
    out = estimate_shift(ref, gem, np.ones_like(ref, bool), res)
    assert out["ok"]
    assert out["shift_east_m"] == pytest.approx(east_m, abs=0.15)
    assert out["shift_north_m"] == pytest.approx(north_m, abs=0.15)
    assert out["bias_m"] == pytest.approx(0.25, abs=0.05)
    assert out["meaningful"] == (np.hypot(east_m, north_m) > 1.5)


def _cps():
    rng = np.random.default_rng(0)
    e = np.r_[rng.normal(-0.2, 0.4, 150), rng.normal(0, 0.8, 150)]
    e[[3, 10, 20]] = [6.0, -5.5, 4.8]  # three "construction" sites in NVA
    return pd.DataFrame({"cp_id": [f"P{i}" for i in range(300)],
                         "cover": ["NVA"] * 150 + ["VVA"] * 150, "err_dtm_m": e})


def test_flags_and_screened_stats(tmp_path):
    cps = flag(_cps(), "dtm", 3.0)
    assert set(cps.loc[cps.flag_dtm, "cp_id"]) >= {"P3", "P10", "P20"}
    excl, basis = decisions(cps, "dtm", tmp_path / "none.csv")
    assert "automatic" in basis
    st = screened_stats({"stats": {"bootstrap": 0}}, cps, "dtm", excl).set_index(["cover", "set"])
    assert st.loc[("NVA", "excluding flagged"), "rmse_m"] < st.loc[("NVA", "all checkpoints"), "rmse_m"]
    assert st.loc[("NVA", "all checkpoints"), "n"] == 150


def test_review_decisions_override(tmp_path):
    cps = flag(_cps(), "dtm", 3.0)
    rv = tmp_path / "checkpoints_review.csv"
    pd.DataFrame({"cp_id": ["P3", "P10", "P20"], "decision": ["exclude", "keep", "exclude"],
                  "note": ["new pond", "real GEM error", "fill"]}).to_csv(rv, index=False)
    excl, basis = decisions(cps, "dtm", rv)
    assert excl[cps.cp_id == "P3"].all() and not excl[cps.cp_id == "P10"].any()
    assert "2 excluded, 1 kept" in basis


def test_uniform_tilt_is_reported_not_crashed():
    r, c = np.mgrid[0:200, 0:200].astype(float)
    ref = 300 + 0.15 * c * 15
    out = estimate_shift(ref, ref + 0.2, np.ones_like(ref, bool), 15.0)
    assert out["ok"] is False and "directions" in out["reason"]


def test_decisions_read_from_newer_review_workbook(tmp_path):
    import os
    import time
    from demeval.screening import write_review_file
    cps = flag(_cps(), "dtm", 3.0)
    cps = cps.assign(lon=-94.17, lat=36.1, slope_deg=2.0, worldcover=50, ref_3dep_m=400.0,
                     gem15_dtm_m=400.0)
    write_review_file(cps, "dtm", tmp_path)                    # creates the CSV, no decisions
    time.sleep(0.05)
    pd.DataFrame({"cp_id": ["P3", "P10"], "decision": ["exclude", "keep"],
                  "note": ["pit", "ok"], "extra": [1, 2]}).to_excel(
        tmp_path / "Fayetteville_checkpoint_review.xlsx", sheet_name="Review", index=False)
    os.utime(tmp_path / "Fayetteville_checkpoint_review.xlsx")
    path = write_review_file(cps, "dtm", tmp_path)             # picks up the workbook
    excl, basis = decisions(cps, "dtm", path)
    assert excl[cps.cp_id == "P3"].all() and not excl[cps.cp_id == "P10"].any()
    assert "1 excluded, 1 kept" in basis

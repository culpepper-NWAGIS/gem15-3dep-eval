"""Error statistics.

RMSE is reported separately for open (non-vegetated) and vegetated ground.
Mean error (bias), standard deviation, NMAD and percentiles are added because
they make the error *distribution* readable and match the metrics in the
GEM-15 paper (Bias, RMSE, NMAD).

Full-raster statistics stream through 1 cm histograms, so memory does not grow
with the AOI.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

NMAD_K = 1.4826


class ErrorAccumulator:
    """Streaming n / sum / sum of squares / min / max plus a fine histogram."""

    def __init__(self, half_range: float = 60.0, bin_m: float = 0.01):
        self.bin = bin_m
        self.edges = np.arange(-half_range, half_range + bin_m / 2, bin_m)
        self.hist = np.zeros(len(self.edges) - 1, "int64")
        self.n = 0
        self.s = 0.0
        self.ss = 0.0
        self.sabs = 0.0
        self.lo = np.inf
        self.hi = -np.inf
        self.below = 0
        self.above = 0

    def add(self, e: np.ndarray) -> None:
        e = np.asarray(e, "float64").ravel()
        e = e[np.isfinite(e)]
        if e.size == 0:
            return
        self.n += e.size
        self.s += e.sum()
        self.ss += np.square(e).sum()
        self.sabs += np.abs(e).sum()
        self.lo = min(self.lo, e.min())
        self.hi = max(self.hi, e.max())
        self.below += int((e < self.edges[0]).sum())
        self.above += int((e >= self.edges[-1]).sum())
        self.hist += np.histogram(e, self.edges)[0]

    def _quantile(self, q: float) -> float:
        cum = np.cumsum(self.hist)
        tot = cum[-1] + self.below + self.above
        target = q * tot - self.below
        if target <= 0:
            return float(self.edges[0])
        if target >= cum[-1]:
            return float(self.edges[-1])
        i = int(np.searchsorted(cum, target))
        prev = cum[i - 1] if i else 0
        frac = (target - prev) / max(self.hist[i], 1)
        return float(self.edges[i] + frac * self.bin)

    def _abs_dev_quantile(self, center: float, q: float) -> float:
        mids = (self.edges[:-1] + self.edges[1:]) / 2
        dev = np.abs(mids - center)
        order = np.argsort(dev)
        cum = np.cumsum(self.hist[order])
        i = int(np.searchsorted(cum, q * cum[-1]))
        return float(dev[order][min(i, len(order) - 1)])

    def summary(self) -> dict:
        if self.n == 0:
            return {"n": 0}
        mean = self.s / self.n
        med = self._quantile(0.5)
        return {
            "n": self.n,
            "mean_m": mean,
            "std_m": float(np.sqrt(max(self.ss / self.n - mean ** 2, 0)) * np.sqrt(self.n / max(self.n - 1, 1))),
            "rmse_m": float(np.sqrt(self.ss / self.n)),
            "mae_m": self.sabs / self.n,
            "median_m": med,
            "nmad_m": NMAD_K * self._abs_dev_quantile(med, 0.5),
            "le90_m": self._abs_dev_quantile(0.0, 0.9),
            "p05_m": self._quantile(0.05),
            "p95_m": self._quantile(0.95),
            "min_m": float(self.lo),
            "max_m": float(self.hi),
            "outside_hist": self.below + self.above,
        }


def exact_summary(e: np.ndarray, bootstrap: int = 0, seed: int = 0) -> dict:
    """Exact statistics for a checkpoint sample, with bootstrap 95% CI on RMSE."""
    e = np.asarray(e, float)
    e = e[np.isfinite(e)]
    n = e.size
    if n == 0:
        return {"n": 0}
    med = float(np.median(e))
    out = {
        "n": n,
        "mean_m": float(e.mean()),
        "std_m": float(e.std(ddof=1)) if n > 1 else np.nan,
        "rmse_m": float(np.sqrt(np.mean(e ** 2))),
        "mae_m": float(np.abs(e).mean()),
        "median_m": med,
        "nmad_m": float(NMAD_K * np.median(np.abs(e - med))),
        "le90_m": float(np.quantile(np.abs(e), 0.9)),
        "p05_m": float(np.quantile(e, 0.05)),
        "p95_m": float(np.quantile(e, 0.95)),
        "min_m": float(e.min()),
        "max_m": float(e.max()),
        "n_at_least_30": n >= 30,
    }
    if bootstrap and n > 1:
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, n, (bootstrap, n))
        r = np.sqrt(np.mean(e[idx] ** 2, axis=1))
        out["rmse_ci95_lo_m"], out["rmse_ci95_hi_m"] = map(float, np.quantile(r, [0.025, 0.975]))
    return out


def table(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    num = df.select_dtypes("number").columns.difference(["n", "outside_hist"])
    df[num] = df[num].round(3)
    return df

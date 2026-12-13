"""One-page diagnostic plot per source, for human/AI review.

Panels: G/BP/RP light curve, zoom on the most extreme epochs, colour vs G,
Lomb-Scargle periodogram (scanning-law periods marked), phase fold, info box.

Usage: python src/diagnose.py [N]   -> top-N from data/ranked_xm.csv into data/review/
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.timeseries import LombScargle  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import lightcurves  # noqa: E402

ROOT = Path(__file__).parent.parent
# Gaia scanning-law periods (days): 6 h spin + harmonics, 63 d precession, ~ 1 d alias
SPURIOUS = [0.25, 0.125, 0.0833, 63.0, 31.5, 1.0, 0.5]
GAIA_T0 = 2455197.5  # obs_time is BJD - 2455197.5 (TCB)


def clean_epochs(g: pd.DataFrame) -> pd.DataFrame:
    g = g[np.isfinite(g.g_mag) & np.isfinite(g.g_obs_time)].copy()
    med = np.median(g.g_mag)
    mad = 1.4826 * np.median(np.abs(g.g_mag - med)) or 1e-3
    g["z"] = (g.g_mag - med) / mad
    # transit_proc_flags is non-zero for practically every epoch, so it is NOT a
    # reject flag. Rejected epochs live in vari_epoch_flags (158 GB bulk) – TODO.
    g["flagged"] = False
    return g


def metrics(g: pd.DataFrame) -> dict:
    """Simple numbers that separate single bad epochs from real events."""
    z = g.z.values
    faint = z > 5
    bright = z < -5
    # an "event" supported by >1 epoch within 2 days is more credible than a lone point
    t = g.g_obs_time.values

    def supported(mask):
        idx = np.where(mask)[0]
        return int(sum(np.any((np.abs(t[idx] - t[i]) < 2) & (idx != i)) for i in idx))

    # BP/RP agreement on extreme G epochs (real astrophysical change shows in all bands)
    ext = np.abs(z) > 5
    bp_ok = rp_ok = np.nan
    if ext.any():
        dbp = g.bp_mag.values[ext] - np.nanmedian(g.bp_mag)
        drp = g.rp_mag.values[ext] - np.nanmedian(g.rp_mag)
        dg = g.g_mag.values[ext] - np.median(g.g_mag)
        with np.errstate(invalid="ignore"):
            bp_ok = float(np.nanmean(np.sign(dbp) == np.sign(dg)))
            rp_ok = float(np.nanmean(np.sign(drp) == np.sign(dg)))
    return {
        "n": len(g), "n_faint5": int(faint.sum()), "n_bright5": int(bright.sum()),
        "faint_supported": supported(faint), "bright_supported": supported(bright),
        "frac_flagged": float(g.flagged.mean()), "bp_agree": bp_ok, "rp_agree": rp_ok,
        "span_d": float(t.max() - t.min()),
    }


def periodogram(g: pd.DataFrame):
    t, y, e = g.g_obs_time.values, g.g_mag.values, g.g_flux_error.values / g.g_flux.values * 1.0857
    fmin, fmax = 1 / 1000, 1 / 0.05
    ls = LombScargle(t, y, np.where(np.isfinite(e) & (e > 0), e, np.nanmedian(e)))
    f, p = ls.autopower(minimum_frequency=fmin, maximum_frequency=fmax, samples_per_peak=10)
    best = 1 / f[np.argmax(p)]
    fap = float(ls.false_alarm_probability(p.max(), method="baluev"))
    return f, p, best, fap


def plot(sid: int, g: pd.DataFrame, info: pd.Series, out: Path) -> dict:
    m = metrics(g)
    f, p, best, fap = periodogram(g)
    m.update(best_period_d=float(best), fap=fap,
             near_spurious=bool(any(abs(best / s - 1) < 0.02 for s in SPURIOUS)))
    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.2, 1, 1])
    ax = fig.add_subplot(gs[0, :])
    ok = ~g.flagged
    ax.plot(g.g_obs_time[ok], g.g_mag[ok], "k.", ms=4, label="G")
    ax.plot(g.g_obs_time[~ok], g.g_mag[~ok], "x", c="orange", ms=6, label="G flagged")
    off_bp = np.nanmedian(g.g_mag) - np.nanmedian(g.bp_mag)
    off_rp = np.nanmedian(g.g_mag) - np.nanmedian(g.rp_mag)
    ax.plot(g.bp_obs_time, g.bp_mag + off_bp, ".", c="C0", ms=3, alpha=.6, label="BP (shifted)")
    ax.plot(g.rp_obs_time, g.rp_mag + off_rp, ".", c="C3", ms=3, alpha=.6, label="RP (shifted)")
    ax.invert_yaxis(); ax.legend(loc="best", fontsize=8); ax.set(xlabel="BJD-2455197.5", ylabel="mag")
    ax.set_title(f"Gaia DR4 {sid}", fontsize=13)

    ax = fig.add_subplot(gs[1, 0])  # zoom on most extreme epoch
    i = int(np.argmax(np.abs(g.z.values)))
    t0 = g.g_obs_time.values[i]
    w = np.abs(g.g_obs_time - t0) < 30
    ax.plot(g.g_obs_time[w] - t0, g.g_mag[w], "k.-", ms=5, lw=.5)
    ax.invert_yaxis(); ax.set(xlabel=f"days from {t0:.1f}", ylabel="G", title="±30 d around most extreme epoch")

    ax = fig.add_subplot(gs[1, 1])  # colour vs mag
    col = g.bp_mag - g.rp_mag
    ax.scatter(col, g.g_mag, s=8, c=g.g_obs_time, cmap="viridis")
    ax.invert_yaxis(); ax.set(xlabel="BP-RP (epoch)", ylabel="G", title="colour–magnitude (colour = time)")

    ax = fig.add_subplot(gs[1, 2])
    ax.semilogx(1 / f, p, "k-", lw=.6)
    for s in SPURIOUS:
        ax.axvline(s, c="r", ls=":", lw=.8)
    ax.set(xlabel="period [d]", ylabel="LS power", title=f"best P={best:.4g} d, FAP={fap:.1e} (red: scan law)")

    ax = fig.add_subplot(gs[2, 0])
    ph = (g.g_obs_time / best) % 1
    ax.plot(ph, g.g_mag, "k.", ms=4); ax.plot(ph + 1, g.g_mag, ".", c="0.6", ms=4)
    ax.invert_yaxis(); ax.set(xlabel="phase", ylabel="G", title=f"folded at {best:.5g} d")

    ax = fig.add_subplot(gs[2, 1])
    ax.hist(g.z, bins=40, color="0.4"); ax.set(xlabel="(G - median)/MAD", title="epoch distribution", yscale="log")

    ax = fig.add_subplot(gs[2, 2]); ax.axis("off")
    keys = ["anomaly", "phot_g_mean_mag", "bp_rp", "abs_g", "ruwe", "teff", "logg", "skewness_mag_g_fov",
            "abbe_mag_g_fov", "trimmed_range_mag_g_fov", "ovr_best", "ovr_max_prob", "vsx_Name", "vsx_Type", "ra", "dec"]
    lines = [f"{k}: {info[k]:.4g}" if isinstance(info.get(k), (float, np.floating)) else f"{k}: {info.get(k)}" for k in keys if k in info]
    lines += ["", *(f"{k}: {v:.3g}" if isinstance(v, float) else f"{k}: {v}" for k, v in m.items())]
    ax.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=8)
    fig.tight_layout()
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{sid}.png", dpi=80)
    plt.close(fig)
    return m


def main(n: int = 20, ranked: Path = ROOT / "data" / "ranked_xm.csv", out: Path = ROOT / "data" / "review",
         only_unknown: bool = True, max_ruwe: float | None = 1.4) -> pd.DataFrame:
    df = pd.read_csv(ranked)
    if only_unknown:
        df = df[~df.known_classified]
    if max_ruwe is not None:
        # Round-1 lesson: high-RUWE (unresolved double) stars show quantised G-only
        # drops when the companion leaves the window at some scan angles (BP/RP flat).
        df = df[df.ruwe < max_ruwe]
    sel = df.head(n)
    lcs = lightcurves.fetch(sel.source_id, out_dir=ROOT / "data" / "lc")
    rows = []
    for _, info in sel.iterrows():
        sid = int(info.source_id)
        if sid not in lcs:
            print("no light curve:", sid)
            continue
        m = plot(sid, clean_epochs(lcs[sid]), info, out)
        rows.append({"source_id": sid, **m})
    res = pd.DataFrame(rows)
    res.to_csv(out / "metrics.csv", index=False)
    return res


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    print(main(n).to_string())

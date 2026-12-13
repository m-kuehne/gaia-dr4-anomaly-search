"""Step 2: clean the unclassified bright-variable sample, cross-match with known
variable-star catalogues, and rank sources by how anomalous their summary
statistics are. CPU only.

Inputs : data/unclassified_bright.parquet
Outputs: data/clean.parquet, data/ranked.csv, data/plots/*.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.cluster import HDBSCAN  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402
from sklearn.ensemble import IsolationForest  # noqa: E402
from sklearn.preprocessing import RobustScaler  # noqa: E402

DATA = Path(__file__).parent.parent / "data"
PLOTS = DATA / "plots"

FEATURES = [
    "skewness_mag_g_fov", "kurtosis_mag_g_fov", "abbe_mag_g_fov",
    "log_trimmed_range", "log_snr_var", "iqr_over_std", "outlier_median_g_fov",
    "pearson_mag_g_bp", "pearson_mag_g_rp", "colour_amp_ratio", "bp_rp",
]


def clean(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    log = {"input": len(df)}
    df = df.drop_duplicates("source_id")
    log["unique"] = len(df)
    def num(c):  # flags arrive as nullable Int16 or object bools
        return pd.to_numeric(df[c].astype("object").replace({True: 1, False: 0, None: np.nan}), errors="coerce")

    cuts = {
        "not_in_gaia_source": df["ra"].isna(),
        "blended": num("blended").fillna(0) > 0,
        "unreliable_g_phot": num("unreliable_g_photometry").fillna(0) > 0,
        "multi_peak_double": num("ipd_frac_multi_peak").fillna(0) > 10,  # likely resolved double
        "odd_window": num("ipd_frac_odd_win").fillna(0) > 10,  # truncated / odd windows
    }
    bad = pd.Series(False, index=df.index)
    for name, m in cuts.items():
        log[f"cut_{name}"] = int((m & ~bad).sum())  # sequential: counts only newly removed
        bad |= m
    df = df[~bad].copy()
    log["after_quality_cuts"] = len(df)
    return df, log


def add_features(df: pd.DataFrame) -> pd.DataFrame:
    df["log_trimmed_range"] = np.log10(df["trimmed_range_mag_g_fov"])
    df["log_snr_var"] = np.log10(df["std_dev_over_rms_err_mag_g_fov"])
    df["iqr_over_std"] = df["iqr_mag_g_fov"] / df["std_dev_mag_g_fov"]
    # chromatic behaviour: how much bigger the BP amplitude is than RP
    df["colour_amp_ratio"] = np.log10(df["trimmed_range_mag_bp"] / df["trimmed_range_mag_rp"])
    ovr = [c for c in df.columns if c.startswith("ovr_prob_")]
    P = df[ovr].astype(float)
    has = P.notna().any(axis=1)
    df["ovr_max_prob"] = P.max(axis=1)
    df["ovr_best"] = ""
    df.loc[has, "ovr_best"] = P[has].idxmax(axis=1).str.replace("ovr_prob_", "")
    plx_ok = df["parallax_over_error"] > 5
    df["abs_g"] = np.where(plx_ok, df["phot_g_mean_mag"] + 5 * np.log10(df["parallax"] / 100), np.nan)
    return df


def score(df: pd.DataFrame) -> pd.DataFrame:
    X = df[FEATURES].replace([np.inf, -np.inf], np.nan)
    X = X.fillna(X.median())
    Xs = RobustScaler().fit_transform(X)
    Xs = np.clip(Xs, -20, 20)
    iso = IsolationForest(n_estimators=400, random_state=0, n_jobs=-1).fit(Xs)
    df["anomaly"] = -iso.score_samples(Xs)  # higher = stranger
    p = PCA(n_components=5, random_state=0).fit_transform(Xs)
    df[["pc1", "pc2"]] = p[:, :2]
    df["cluster"] = HDBSCAN(min_cluster_size=200, min_samples=20).fit_predict(p)
    return df


def plots(df: pd.DataFrame) -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)
    top = df.nlargest(200, "anomaly")
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.5))
    ax[0].scatter(df.bp_rp, df.abs_g, s=1, c="0.7", rasterized=True)
    ax[0].scatter(top.bp_rp, top.abs_g, s=6, c="C3")
    ax[0].invert_yaxis(); ax[0].set(xlabel="BP-RP", ylabel="M_G", title="CMD (red = top 200 anomalies)")
    ax[1].scatter(df.l.where(df.l < 180, df.l - 360), df.b, s=1, c="0.7", rasterized=True)
    ax[1].scatter(top.l.where(top.l < 180, top.l - 360), top.b, s=6, c="C3")
    ax[1].set(xlabel="l", ylabel="b", title="Sky (galactic)"); ax[1].invert_xaxis()
    ax[2].scatter(df.pc1, df.pc2, s=1, c=df.cluster, cmap="tab20", rasterized=True)
    ax[2].scatter(top.pc1, top.pc2, s=6, c="C3")
    ax[2].set(xlabel="PC1", ylabel="PC2", title="Feature space (colour = cluster)")
    fig.tight_layout(); fig.savefig(PLOTS / "overview.png", dpi=110); plt.close(fig)

    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    for a, (x, y) in zip(ax.flat, [
        ("skewness_mag_g_fov", "log_trimmed_range"), ("abbe_mag_g_fov", "log_trimmed_range"),
        ("skewness_mag_g_fov", "kurtosis_mag_g_fov"), ("colour_amp_ratio", "pearson_mag_g_bp"),
        ("iqr_over_std", "skewness_mag_g_fov"), ("ovr_max_prob", "anomaly"),
    ]):
        a.scatter(df[x], df[y], s=1, c="0.7", rasterized=True)
        a.scatter(top[x], top[y], s=6, c="C3")
        a.set(xlabel=x, ylabel=y)
    fig.tight_layout(); fig.savefig(PLOTS / "features.png", dpi=110); plt.close(fig)


def main() -> None:
    df = pd.read_parquet(DATA / "unclassified_bright.parquet")
    df, log = clean(df)
    df = add_features(df)
    df = score(df)
    df.to_parquet(DATA / "clean.parquet")
    cols = ["source_id", "anomaly", "cluster", "ra", "dec", "l", "b", "phot_g_mean_mag", "bp_rp", "abs_g",
            "parallax_over_error", "ruwe", "num_selected_g_fov", "trimmed_range_mag_g_fov",
            "skewness_mag_g_fov", "kurtosis_mag_g_fov", "abbe_mag_g_fov", "colour_amp_ratio",
            "pearson_mag_g_bp", "ovr_best", "ovr_max_prob", "mc_class", "mc_prob",
            "phot_variable_best_class", "teff", "logg"]
    df.sort_values("anomaly", ascending=False)[cols].to_csv(DATA / "ranked.csv", index=False)
    plots(df)
    log["clusters"] = int(df.cluster.max() + 1)
    log["noise_points"] = int((df.cluster == -1).sum())
    print(log)
    print(df.ovr_best.value_counts().head(15).to_string())
    print("ovr_max_prob quantiles:", df.ovr_max_prob.quantile([.1, .25, .5, .75, .9]).round(3).to_dict())


if __name__ == "__main__":
    main()

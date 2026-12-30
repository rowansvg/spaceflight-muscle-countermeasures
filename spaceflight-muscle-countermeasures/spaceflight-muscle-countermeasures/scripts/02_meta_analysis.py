#!/usr/bin/env python3
"""
Random-effects meta-analysis (DerSimonian-Laird) across the three missions,
plus the two validation tests that decide how the result may be read.

Usage:
    python 02_meta_analysis.py rr1.csv rr23.csv rr4.csv --out consensus.csv

Each input is the output of 01_differential_expression.R: a DESeq2 results
table indexed by Ensembl gene ID with log2FoldChange and lfcSE columns.

Data are courtesy of the NASA Open Science Data Repository (OSDR).
"""
import argparse
import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(p):
    """Benjamini-Hochberg FDR, NaN-safe."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    q = p[ok]
    n = q.size
    order = np.argsort(q)
    ranked = q[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.clip(ranked, 0, 1)
    out[ok] = adj
    return out


def dersimonian_laird(Y, V):
    """
    Y: (genes x studies) effect sizes (log2 fold changes)
    V: (genes x studies) variances (lfcSE ** 2)
    Returns combined effect, its SE, two-sided p, I^2 and tau^2.
    """
    k = Y.shape[1]
    w = 1.0 / V                                   # fixed-effect weights
    yf = (w * Y).sum(1) / w.sum(1)                # fixed-effect estimate
    Q = (w * (Y - yf[:, None]) ** 2).sum(1)       # heterogeneity statistic
    C = w.sum(1) - (w ** 2).sum(1) / w.sum(1)
    tau2 = np.clip((Q - (k - 1)) / C, 0, None)    # between-study variance
    ws = 1.0 / (V + tau2[:, None])                # random-effects weights
    theta = (ws * Y).sum(1) / ws.sum(1)
    se = np.sqrt(1.0 / ws.sum(1))
    p = 2 * stats.norm.sf(np.abs(theta / se))
    I2 = np.clip((Q - (k - 1)) / Q, 0, 1) * 100
    return theta, se, p, I2, tau2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs=3, help="three DESeq2 result CSVs")
    ap.add_argument("--labels", nargs=3, default=["rr1", "rr23", "rr4"])
    ap.add_argument("--out", default="consensus_three_missions.csv")
    a = ap.parse_args()

    tabs = []
    for path, lab in zip(a.inputs, a.labels):
        t = pd.read_csv(path, index_col=0)[["baseMean", "log2FoldChange", "lfcSE", "padj"]]
        t.columns = [f"bm_{lab}", f"lfc_{lab}", f"se_{lab}", f"padj_{lab}"]
        tabs.append(t)

    # inner join: only genes measured in all three missions
    df = tabs[0].join(tabs[1], how="inner").join(tabs[2], how="inner").dropna(
        subset=[f"lfc_{l}" for l in a.labels] + [f"se_{l}" for l in a.labels]
    )
    print(f"genes measured in all three missions: {len(df)}")

    Y = df[[f"lfc_{l}" for l in a.labels]].to_numpy()
    V = df[[f"se_{l}" for l in a.labels]].to_numpy() ** 2

    theta, se, p, I2, tau2 = dersimonian_laird(Y, V)
    df["meta_lfc"], df["meta_se"], df["meta_p"] = theta, se, p
    df["meta_fdr"] = bh_fdr(p)
    df["I2"], df["tau2"] = I2, tau2

    sign = np.sign(Y)
    df["n_same_dir"] = (sign == sign[:, [0]]).sum(1)
    df["all_same_dir"] = df["n_same_dir"] == 3

    # --- the control that stops the circular conclusion ----------------------
    # "All three missions agree on direction" sounds like evidence. With three
    # studies and no real effect it happens 2/8 = 25% of the time by chance, so
    # on its own it is not. The comparison below is the check.
    obs = df["all_same_dir"].mean() * 100
    print(f"all three same direction: {obs:.1f}%   (chance = 25.0%)")

    big = df[(df.meta_fdr < 0.05) & (df.meta_lfc.abs() > 0.5)]
    frac = big["all_same_dir"].mean() * 100
    print(f"among FDR<0.05 and |meta lfc|>0.5 (n={len(big)}): "
          f"{frac:.1f}% all-same-direction  ({frac/25:.2f}x chance)")

    core = big[big.all_same_dir]
    print(f"reproducible core: {len(core)} genes "
          f"({(core.meta_lfc > 0).sum()} up, {(core.meta_lfc < 0).sum()} down)")

    df.to_csv(a.out)
    core.to_csv(a.out.replace(".csv", "_core.csv"))
    print(f"written: {a.out}")


if __name__ == "__main__":
    main()

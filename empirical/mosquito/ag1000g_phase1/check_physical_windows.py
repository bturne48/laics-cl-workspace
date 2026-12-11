#!/usr/bin/env python
"""Comparison check: 2La pi/dXY in fixed 100 kb physical windows, gaps left visible.

Same data, groups and estimator as ag1k_phase1_2la_empirical_stats.py; only the windows differ.
Windows with < MIN_ACC accessible bases are NaN so lines break instead of bridging them.
"""
import h5py
import matplotlib
import numpy as np
import pandas as pd
import allel

matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = "/share/guerrerolab/baturne5/ag1000g_phase1_ar3"
H5 = f"{DATA}/ag1000g.phase1.ar3.haplotypes.2L.h5"
FASTA = f"{DATA}/AgamP3.accessible.fa"
OUT = "/share/guerrerolab/baturne5/mosqLaics/empirical_2la_phase1"
START, STOP = 20524058, 42165532
FLANK = 5_000_000
WIN = 100_000
MIN_ACC = 10_000
CHUNK = 200_000
A, D = "2La_ancestral", "2Lplusa_derived"
LABEL = {A: "2La (ancestral)", D: "2L+a (derived)"}
DEMES = ["uganda", "cameroon_savanna"]


def read_accessible_2L(path):
    seq = []
    keep = False
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if keep:
                    break
                keep = line[1:].split()[0] == "2L"
            elif keep:
                seq.append(line.strip())
    return np.frombuffer("".join(seq).encode(), dtype="S1") != b"N"


def windows(a, b, size, backward=False):
    """Fixed windows covering [a, b]; backward=True anchors them at b."""
    if backward:
        stops = np.arange(b, a - 1, -size)
        return np.array([[max(s - size + 1, a), s] for s in stops[::-1]])
    starts = np.arange(a, b + 1, size)
    return np.array([[s, min(s + size - 1, b)] for s in starts])


def main():
    acc = read_accessible_2L(FASTA)
    s = pd.read_csv(f"{OUT}/cohort_samples.tsv", sep="\t")
    groups = {}
    for _, r in s[s.used_stage1].iterrows():
        groups.setdefault((r.deme, r.arrangement), []).extend([2 * r.h5_index, 2 * r.h5_index + 1])

    lo_pos, hi_pos = START - FLANK, STOP + FLANK
    with h5py.File(H5, "r") as h:
        pos_all = h["2L/variants/POS"][:]
        lo, hi = np.searchsorted(pos_all, [lo_pos, hi_pos + 1])
        pos = pos_all[lo:hi]
        gt = h["2L/calldata/genotype"]
        ac = {g: np.zeros((hi - lo, 2), dtype=np.int32) for g in groups}
        n_missing = 0
        for a in range(lo, hi, CHUNK):
            b = min(a + CHUNK, hi)
            hap = gt[a:b].reshape(b - a, -1)
            for g, cols in groups.items():
                x = hap[:, cols]
                n_missing += int((x < 0).sum())
                ac[g][a - lo:b - lo] = allel.HaplotypeArray(x).count_alleles(max_allele=1)
    keep = acc[pos - 1]
    pos = pos[keep]
    ac = {g: v[keep] for g, v in ac.items()}
    print(f"variants {hi - lo}, inaccessible dropped {(~keep).sum()}, missing calls {n_missing}")

    wl = windows(lo_pos, START - 1, WIN, backward=True)
    wi = windows(START, STOP, WIN)
    wr = windows(STOP + 1, hi_pos, WIN)
    win = np.vstack([wl, wi, wr])
    df = pd.DataFrame(dict(region=["left_flank"] * len(wl) + ["inversion"] * len(wi) + ["right_flank"] * len(wr),
                           window_start=win[:, 0], window_stop=win[:, 1]))
    for deme in DEMES:
        for arr in (A, D):
            p, _, nb, _ = allel.windowed_diversity(pos, ac[(deme, arr)], windows=win, is_accessible=acc)
            df[f"{deme}_pi_{arr}"] = p
        d, _, _, _ = allel.windowed_divergence(pos, ac[(deme, A)], ac[(deme, D)], windows=win, is_accessible=acc)
        df[f"{deme}_dxy_2La_vs_2Lplusa"] = d
    df.insert(3, "n_accessible", nb)
    df.insert(4, "frac_accessible", nb / (win[:, 1] - win[:, 0] + 1))
    df.insert(5, "below_min_acc", nb < MIN_ACC)
    df.to_csv(f"{OUT}/check_physical_100kb_windows.csv", index=False)

    # sanity: accessible-weighted mean over inversion windows = whole-inversion value
    inv = df.region == "inversion"
    for deme in DEMES:
        for c in (f"{deme}_pi_{A}", f"{deme}_pi_{D}", f"{deme}_dxy_2La_vs_2Lplusa"):
            v = df[c][inv].fillna(0)
            print(f"{c}: weighted mean over inversion windows {np.sum(v * df.n_accessible[inv]) / df.n_accessible[inv].sum():.6f}")
    print(f"windows: {len(df)} total, {int(df.below_min_acc.sum())} below {MIN_ACC} accessible bases "
          f"({int(df.below_min_acc[inv].sum())} inside inversion)")

    # figure
    mid = (df.window_start + df.window_stop) / 2e6
    bad = df.below_min_acc.values
    fig, axes = plt.subplots(3, 2, figsize=(12, 9), sharex=True, sharey="row",
                             gridspec_kw=dict(height_ratios=[3, 3, 1.2]))
    sty = dict(marker="o", ms=2.5, lw=0.7)
    for j, deme in enumerate(DEMES):
        n = {arr: len(groups[(deme, arr)]) for arr in (A, D)}
        for arr, col in ((A, "#1f77b4"), (D, "#d62728")):
            axes[0, j].plot(mid, np.where(bad, np.nan, df[f"{deme}_pi_{arr}"]), color=col,
                            label=f"{LABEL[arr]}, n={n[arr]}", **sty)
        axes[1, j].plot(mid, np.where(bad, np.nan, df[f"{deme}_dxy_2La_vs_2Lplusa"]), color="0.25",
                        label="2La (ancestral) vs 2L+a (derived)", **sty)
        axes[2, j].bar(mid, df.frac_accessible, width=WIN / 1e6, color=np.where(bad, "#d62728", "0.6"), lw=0)
        axes[2, j].axhline(MIN_ACC / WIN, color="k", lw=0.7, ls=":")
        axes[0, j].set_title(deme.replace("_", " ").capitalize(), fontsize=11)
        for ax in axes[:, j]:
            for x in (START, STOP):
                ax.axvline(x / 1e6, color="0.6", lw=0.8, ls="--")
        axes[0, j].legend(fontsize=8, frameon=False)
        axes[1, j].legend(fontsize=8, frameon=False)
        axes[2, j].set_xlabel("2L position (Mb, AgamP3)")
    axes[0, 0].set_ylabel("π (per accessible base)")
    axes[1, 0].set_ylabel("dXY (per accessible base)")
    axes[2, 0].set_ylabel("fraction\naccessible")
    axes[2, 0].set_ylim(0, 1)
    fig.suptitle(f"CHECK: fixed {WIN // 1000} kb physical windows; lines break where < {MIN_ACC:,} accessible "
                 f"bases (red bars)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{OUT}/check_physical_100kb_pi_dxy.png", dpi=200)


if __name__ == "__main__":
    main()

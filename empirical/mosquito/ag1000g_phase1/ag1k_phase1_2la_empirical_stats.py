#!/usr/bin/env python
"""Arrangement-specific pi and dXY for An. gambiae 2La, Ag1000G Phase 1 AR3.

Stage 1: homokaryotypes only. kt_2la 0 -> two 2L+a (derived) chromosomes,
kt_2la 2 -> two 2La (ancestral) chromosomes. Heterokaryotypes are not used yet.
"""
import argparse
import json
import os
import sys
import time

import allel
import h5py
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = "/share/guerrerolab/baturne5/ag1000g_phase1_ar3"
H5 = f"{DATA}/ag1000g.phase1.ar3.haplotypes.2L.h5"
META = f"{DATA}/samples.meta.txt"
KT = f"{DATA}/samples.karyotype.txt"
FASTA = f"{DATA}/AgamP3.accessible.fa"

# Sharakhov et al. 2006 PNAS, AgamP3: proximal breakpoint region
# 20,524,058-20,528,089, distal 42,165,182-42,165,532. 1-based, inclusive.
INTERVALS = {
    "main_outer": (20524058, 42165532),
    "trimmed_inner": (20528089, 42165182),
}
BREAKPOINTS = [(20524058, 20528089), (42165182, 42165532)]
WINDOW_ACC = 50_000  # accessible bases per window
FLANK = 5_000_000  # collinear flank shown on each side of the inversion
CHUNK = 200_000

DEMES = {
    "cameroon_savanna": lambda d: (d.population == "CMS") & d.region.isin(["Gado-Badzere", "Zembe-Borongo"]),
    "uganda": lambda d: d.population == "UGS",
}
ARR = {0: "2Lplusa_derived", 2: "2La_ancestral"}
LABEL = {"2Lplusa_derived": "2L+a (derived)", "2La_ancestral": "2La (ancestral)"}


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
    seq = "".join(seq).encode()
    return np.frombuffer(seq, dtype="S1") != b"N"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="/share/guerrerolab/baturne5/mosqLaics/empirical_2la_phase1")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    t0 = time.time()

    meta = pd.read_csv(META, sep="\t")
    kt = pd.read_csv(KT, sep="\t")
    df = meta.merge(kt, on="ox_code", how="inner", validate="1:1")

    with h5py.File(H5, "r") as h:
        h5_samples = [s.decode() for s in h["2L/samples"][:]]
        pos_all = h["2L/variants/POS"][:]
    h5_index = {s: i for i, s in enumerate(h5_samples)}

    # cohort table and haplotype columns per group
    rows = []
    groups = {}
    for deme, sel in DEMES.items():
        d = df[sel(df)].copy()
        for _, r in d.iterrows():
            k = int(r.kt_2la)
            arr = ARR.get(k, "heterokaryotype_not_used")
            rows.append(dict(deme=deme, ox_code=r.ox_code, population=r.population, region=r.region,
                             kt_2la=k, h5_index=h5_index[r.ox_code], arrangement=arr,
                             used_stage1=k in ARR))
            if k in ARR:
                i = h5_index[r.ox_code]
                groups.setdefault((deme, ARR[k]), []).extend([2 * i, 2 * i + 1])
    samples = pd.DataFrame(rows)
    samples.to_csv(f"{args.outdir}/cohort_samples.tsv", sep="\t", index=False)

    counts = []
    for deme in DEMES:
        s = samples[samples.deme == deme]
        n0, n1, n2 = (int((s.kt_2la == k).sum()) for k in (0, 1, 2))
        f2la = (2 * n2 + n1) / (2 * len(s))
        counts.append(dict(deme=deme, individuals=len(s), kt0_2Lplusa_homo=n0, kt1_het=n1, kt2_2La_homo=n2,
                           freq_2La_ancestral=f2la, freq_2Lplusa_derived=1 - f2la,
                           stage1_chrom_2Lplusa_derived=2 * n0, stage1_chrom_2La_ancestral=2 * n2))
    counts = pd.DataFrame(counts)
    counts.to_csv(f"{args.outdir}/chromosome_counts.tsv", sep="\t", index=False)
    print(counts.to_string(index=False), flush=True)

    # variants in the outer interval, accessible only
    acc = read_accessible_2L(FASTA)
    start, stop = INTERVALS["main_outer"]
    lo, hi = 0, len(pos_all)  # whole 2L; interval statistics restrict by position below
    pos = pos_all[lo:hi]
    is_acc_site = acc[pos - 1]
    in_int = (pos >= start) & (pos <= stop)
    print(f"variants on 2L {hi - lo}, in interval {in_int.sum()}, at inaccessible positions "
          f"{(~is_acc_site).sum()} (in interval {(~is_acc_site & in_int).sum()})", flush=True)

    # allele counts per group, read in chunks of variants
    gkeys = list(groups)
    ac = {g: np.zeros((hi - lo, 2), dtype=np.int32) for g in gkeys}
    n_missing = 0
    max_allele = 0
    with h5py.File(H5, "r") as h:
        gt = h["2L/calldata/genotype"]
        for a in range(lo, hi, CHUNK):
            b = min(a + CHUNK, hi)
            hap = gt[a:b].reshape(b - a, -1)
            for g in gkeys:
                x = hap[:, groups[g]]
                n_missing += int((x < 0).sum())
                max_allele = max(max_allele, int(x.max()))
                ac[g][a - lo:b - lo] = allel.HaplotypeArray(x).count_alleles(max_allele=1)
            print(f"  read {b - lo}/{hi - lo} variants  {time.time() - t0:.0f}s", flush=True)
    if max_allele > 1:
        sys.exit(f"non-biallelic haplotype calls found (max allele {max_allele})")

    pos = pos[is_acc_site]
    ac = {g: v[is_acc_site] for g, v in ac.items()}

    # whole-interval summaries
    def pi(g, a, b):
        return allel.sequence_diversity(pos, ac[g], start=a, stop=b, is_accessible=acc)

    def dxy(g1, g2, a, b):
        return allel.sequence_divergence(pos, ac[g1], ac[g2], start=a, stop=b, is_accessible=acc)

    def nseg(g, a, b):
        m = (pos >= a) & (pos <= b)
        return int(allel.AlleleCountsArray(ac[g][m]).count_segregating())

    D, A = "2Lplusa_derived", "2La_ancestral"
    summ = []
    for iname, (a, b) in INTERVALS.items():
        n_acc = int(acc[a - 1:b].sum())
        for deme in DEMES:
            for arr in (A, D):
                g = (deme, arr)
                summ.append(dict(interval=iname, start=a, stop=b, n_accessible=n_acc, deme=deme,
                                 statistic="pi", group1=LABEL[arr], group2="", n_chrom1=len(groups[g]),
                                 n_chrom2="", n_seg=nseg(g, a, b), value=pi(g, a, b)))
            summ.append(dict(interval=iname, start=a, stop=b, n_accessible=n_acc, deme=deme,
                             statistic="dxy", group1=LABEL[A], group2=LABEL[D],
                             n_chrom1=len(groups[(deme, A)]), n_chrom2=len(groups[(deme, D)]),
                             n_seg="", value=dxy((deme, A), (deme, D), a, b)))
        for arr in (A, D):
            g1, g2 = ("cameroon_savanna", arr), ("uganda", arr)
            summ.append(dict(interval=iname, start=a, stop=b, n_accessible=n_acc, deme="between_demes",
                             statistic="dxy", group1=f"cameroon_savanna {LABEL[arr]}",
                             group2=f"uganda {LABEL[arr]}", n_chrom1=len(groups[g1]),
                             n_chrom2=len(groups[g2]), n_seg="", value=dxy(g1, g2, a, b)))
    # whole 2L arm, accessible bases: per arrangement and pooled homokaryotype chromosomes
    n_acc_2L = int(acc.sum())
    for deme in DEMES:
        pooled = ac[(deme, A)] + ac[(deme, D)]
        for name, a_c, n in [(LABEL[A], ac[(deme, A)], len(groups[(deme, A)])),
                             (LABEL[D], ac[(deme, D)], len(groups[(deme, D)])),
                             ("pooled homokaryotypes", pooled, len(groups[(deme, A)]) + len(groups[(deme, D)]))]:
            v = allel.sequence_diversity(pos, a_c, start=1, stop=len(acc), is_accessible=acc)
            summ.append(dict(interval="whole_2L", start=1, stop=len(acc), n_accessible=n_acc_2L, deme=deme,
                             statistic="pi", group1=name, group2="", n_chrom1=n, n_chrom2="",
                             n_seg=int(allel.AlleleCountsArray(a_c).count_segregating()), value=v))
        # 2L outside the inversion: collinear reference, pooling arrangements is harmless here
        out = (pos < start) | (pos > stop)
        acc_out = acc.copy()
        acc_out[start - 1:stop] = False
        for name, a_c, n in [(LABEL[A], ac[(deme, A)], len(groups[(deme, A)])),
                             (LABEL[D], ac[(deme, D)], len(groups[(deme, D)])),
                             ("pooled homokaryotypes", pooled, len(groups[(deme, A)]) + len(groups[(deme, D)]))]:
            v = allel.sequence_diversity(pos[out], a_c[out], start=1, stop=len(acc), is_accessible=acc_out)
            summ.append(dict(interval="2L_outside_inversion", start=1, stop=len(acc),
                             n_accessible=int(acc_out.sum()), deme=deme, statistic="pi", group1=name, group2="",
                             n_chrom1=n, n_chrom2="",
                             n_seg=int(allel.AlleleCountsArray(a_c[out]).count_segregating()), value=v))
    summ = pd.DataFrame(summ)
    summ.to_csv(f"{args.outdir}/whole_inversion_summary_homokaryotypes.csv", index=False)
    print(summ[["interval", "deme", "statistic", "group1", "group2", "value"]].to_string(index=False), flush=True)

    # windowed: each window holds WINDOW_ACC accessible bases
    # inversion windows unchanged; flank windows built separately so none straddle a breakpoint
    win_inv = allel.equally_accessible_windows(acc, WINDOW_ACC, start=start, stop=stop)
    n_acc_main = int(acc[start - 1:stop].sum())
    leftover = n_acc_main - len(win_inv) * WINDOW_ACC
    win_l = allel.equally_accessible_windows(acc, WINDOW_ACC, start=start - FLANK, stop=start - 1)
    win_r = allel.equally_accessible_windows(acc, WINDOW_ACC, start=stop + 1, stop=stop + FLANK)
    win = np.vstack([win_l, win_inv, win_r])
    region = ["left_flank"] * len(win_l) + ["inversion"] * len(win_inv) + ["right_flank"] * len(win_r)
    cols = {}
    for deme in DEMES:
        for arr in (A, D):
            p, _, nb, _ = allel.windowed_diversity(pos, ac[(deme, arr)], windows=win, is_accessible=acc)
            cols[f"{deme}_pi_{arr}"] = p
        d, _, _, _ = allel.windowed_divergence(pos, ac[(deme, A)], ac[(deme, D)], windows=win,
                                               is_accessible=acc)
        cols[f"{deme}_dxy_2La_vs_2Lplusa"] = d
    wdf = pd.DataFrame(dict(region=region, window_start=win[:, 0], window_stop=win[:, 1],
                            width_bp=win[:, 1] - win[:, 0] + 1, n_accessible=nb))
    for k, v in cols.items():
        wdf[k] = v
    wdf.to_csv(f"{args.outdir}/windowed_50kbacc_homokaryotypes.csv", index=False)

    # figure: columns Uganda | Cameroon savanna; rows pi | dXY
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), sharex=True, sharey="row")
    mid = (wdf.window_start + wdf.window_stop) / 2e6
    sty = dict(marker="o", ms=2.5, lw=0.7)
    for j, deme in enumerate(["uganda", "cameroon_savanna"]):
        s = counts.set_index("deme").loc[deme]
        ax_pi, ax_d = axes[0, j], axes[1, j]
        ax_pi.plot(mid, wdf[f"{deme}_pi_{A}"], color="#1f77b4",
                   label=f"{LABEL[A]}, n={int(s.stage1_chrom_2La_ancestral)}", **sty)
        ax_pi.plot(mid, wdf[f"{deme}_pi_{D}"], color="#d62728",
                   label=f"{LABEL[D]}, n={int(s.stage1_chrom_2Lplusa_derived)}", **sty)
        ax_d.plot(mid, wdf[f"{deme}_dxy_2La_vs_2Lplusa"], color="0.25",
                  label="2La (ancestral) vs 2L+a (derived)", **sty)
        ax_pi.set_title(deme.replace("_", " ").capitalize(), fontsize=11)
        for ax in (ax_pi, ax_d):
            for a, b in BREAKPOINTS:
                ax.axvspan(a / 1e6, b / 1e6, color="0.8", lw=0)
                ax.axvline((a + b) / 2e6, color="0.6", lw=0.8, ls="--")
            ax.legend(fontsize=8, frameon=False)
        ax_d.set_xlabel("2L position (Mb, AgamP3)")
    axes[0, 0].set_ylabel("π (per accessible base)")
    axes[1, 0].set_ylabel("dXY (per accessible base)")
    fig.suptitle(f"2La interval ± 5 Mb, homokaryotype chromosomes; windows of {WINDOW_ACC:,} accessible bases",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{args.outdir}/windowed_50kbacc_pi_dxy_homokaryotypes.png", dpi=200)
    fig.savefig(f"{args.outdir}/windowed_50kbacc_pi_dxy_homokaryotypes.svg")

    prov = dict(
        stage="homokaryotypes only (kt_2la 0 and 2); heterokaryotypes excluded",
        inputs=dict(h5=H5, meta=META, karyotype=KT, accessibility=FASTA),
        reference="AgamP3 (PEST). PEST carries 2L+a, the derived arrangement, so REF/ALT is not ancestral/derived.",
        polarity="2La ancestral, 2L+a derived (Sharakhov et al. 2006, doi 10.1073/pnas.0509683103). "
                 "LAICS 'inverted' (collapses at origin) = 2L+a.",
        intervals={k: dict(start=a, stop=b, convention="2L, 1-based, inclusive", length_bp=b - a + 1,
                           n_accessible=int(acc[a - 1:b].sum())) for k, (a, b) in INTERVALS.items()},
        interval_source="Sharakhov et al. 2006 PNAS figure caption: proximal breakpoint 20524058-20528089, "
                        "distal 42165182-42165532 (AgamP3). main_outer includes both breakpoint regions.",
        mask="AgamP3.accessible.fa; non-N = accessible. Variants at inaccessible positions dropped; "
             "denominators are accessible bases.",
        estimator="scikit-allel sequence_diversity / sequence_divergence and windowed_* with is_accessible: "
                  "sum over accessible sites of mean pairwise differences / accessible bases. With no missing "
                  "haplotype calls this equals the aggregate pairwise-complete estimator of the fly pipeline.",
        caveat="Phased haplotypes contain only biallelic SNPs that passed Phase 1 filters and phasing; "
               "accessible sites with other variation count as invariant, so pi and dXY may be slightly low.",
        flank_windows=f"{len(win_l)} left and {len(win_r)} right flank windows over {FLANK} bp outside "
                      "main_outer, built separately (column 'region' in windowed CSV)",
        windows=f"allel.equally_accessible_windows over main_outer: {len(win_inv)} non-overlapping windows of "
                f"{WINDOW_ACC} accessible bases; each spans first to last accessible base it contains. "
                f"{leftover} accessible bases at the interval end fill no window and are left out. "
                "No windows excluded; figure shows raw per-window estimates (no smoothing).",
        n_variants_2L=int(hi - lo),
        n_variants_in_interval=int(in_int.sum()),
        n_variants_inaccessible_dropped=int((~is_acc_site).sum()),
        reference_pi="No reference line in figure; 5 Mb flanks serve as the collinear comparison. Summary CSV "
                     "has whole_2L and 2L_outside_inversion pi rows per arrangement and pooled.",
        n_missing_haplotype_calls=n_missing,
        chromosome_counts=counts.to_dict(orient="records"),
        filtering="No relatedness or phasing filters applied.",
        scikit_allel=allel.__version__,
        runtime_s=round(time.time() - t0),
    )
    with open(f"{args.outdir}/provenance_homokaryotypes.json", "w") as f:
        json.dump(prov, f, indent=2, default=int)
    print(f"done in {time.time() - t0:.0f}s; missing calls {n_missing}", flush=True)


if __name__ == "__main__":
    main()

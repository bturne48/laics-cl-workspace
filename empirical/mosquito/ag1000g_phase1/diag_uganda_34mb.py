#!/usr/bin/env python
"""Diagnose the low-pi window near 2L:34 Mb in Uganda 2La (ancestral) homokaryotypes.

Sweep: many unrelated chromosomes share one haplotype in the dip, sharing decays away from it.
Relatedness: the chromosomes sharing the dip haplotype are also close across the whole inversion.
Read-only; no samples are removed.
"""
import h5py
import numpy as np
import pandas as pd
import allel

OUT = "/share/guerrerolab/baturne5/mosqLaics/empirical_2la_phase1"
H5 = "/share/guerrerolab/baturne5/ag1000g_phase1_ar3/ag1000g.phase1.ar3.haplotypes.2L.h5"
INV = (20524058, 42165532)
DIP = (33900000, 34400000)
STEP = 250_000  # sharing profile resolution
SHARE_MAX = 0.0005  # per-SNP mismatch counted as "same haplotype"
THRESH = [0.0005, 0.002, 0.005, 0.01]


def load(cols):
    with h5py.File(H5, "r") as h:
        pos = h["2L/variants/POS"][:]
        lo, hi = np.searchsorted(pos, [INV[0], INV[1] + 1])
        gt = h["2L/calldata/genotype"]
        hap = np.vstack([gt[a:min(a + 200_000, hi)].reshape(-1, gt.shape[1] * 2)[:, cols]
                         for a in range(lo, hi, 200_000)])
    return pos[lo:hi], hap


def pdist(h):
    """Pairwise proportion of differing segregating sites, haplotypes in columns."""
    x = h.astype(np.float32)
    n = x.sum(0)
    return (n[:, None] + n[None, :] - 2 * x.T @ x) / max(len(h), 1)


def main():
    s = pd.read_csv(f"{OUT}/cohort_samples.tsv", sep="\t")
    res = []
    for deme in ["uganda", "cameroon_savanna"]:
        d = s[(s.deme == deme) & (s.kt_2la == 2)].reset_index(drop=True)
        cols = np.ravel([[2 * i, 2 * i + 1] for i in d.h5_index])
        ind = np.repeat(d.ox_code.values, 2)
        pos, hap = load(cols)

        m = (pos >= DIP[0]) & (pos <= DIP[1])
        dd = pdist(hap[m])
        # dominant haplotype cluster in the dip: haplotype with most near-identical partners
        close = dd <= SHARE_MAX
        core = np.argmax(close.sum(1))
        members = np.nonzero(close[core])[0]
        iu0 = np.triu_indices(len(cols), 1)
        for t in THRESH:
            core_t = np.argmax((dd <= t).sum(1))
            print(f"dip: threshold {t}: largest group within {t} of one haplotype = {(dd[core_t] <= t).sum()} chromosomes "
                  f"from {len(set(ind[dd[core_t] <= t]))} individuals; pairs <= {t}: {(dd[iu0] <= t).mean():.3f}")

        # whole-inversion distance among cluster members vs all pairs, excluding the dip
        far = ~((pos >= DIP[0] - 2_000_000) & (pos <= DIP[1] + 2_000_000))
        dw = pdist(hap[far])
        iu = np.triu_indices(len(cols), 1)
        same_ind = ind[iu[0]] == ind[iu[1]]
        mem_pairs = np.isin(iu[0], members) & np.isin(iu[1], members)
        print(f"\n== {deme} 2La (ancestral): {len(cols)} chromosomes from {len(d)} homokaryotypes")
        print(f"dip {DIP}: strict cluster = {len(members)} chromosomes "
              f"from {len(set(ind[members]))} individuals")
        print(f"outside dip±2Mb, per-SNP distance: all pairs median {np.median(dw[iu]):.4f} "
              f"min {dw[iu].min():.4f}; cluster pairs median "
              f"{np.median(dw[iu][mem_pairs]) if mem_pairs.any() else float('nan'):.4f}; "
              f"within-individual median {np.median(dw[iu][same_ind]):.4f}")

        # how far the dominant haplotype extends: fraction of cluster pairs still near-identical
        for a in range(DIP[0] - 3_000_000, DIP[1] + 3_000_000, STEP):
            w = (pos >= a) & (pos < a + STEP)
            dsub = pdist(hap[w][:, members]) if len(members) > 1 else np.zeros((1, 1))
            ju = np.triu_indices(len(members), 1)
            frac = float((dsub[ju] <= SHARE_MAX).mean()) if len(members) > 1 else np.nan
            ac = allel.HaplotypeArray(hap[w]).count_alleles(max_allele=1)
            dw_w = pdist(hap[w])
            res.append(dict(deme=deme, window_start=a, window_stop=a + STEP - 1,
                            n_snps=int(w.sum()),
                            **{f"frac_pairs_le_{t}": float((dw_w[iu] <= t).mean()) for t in THRESH},
                            mpd_per_snp=float(allel.mean_pairwise_difference(ac).sum() / max(w.sum(), 1)),
                            frac_cluster_pairs_identical=frac))
        top = pd.Series(ind[members]).value_counts()
        print("individuals contributing chromosomes to the cluster (2 = both copies):")
        print(top.value_counts().sort_index().to_string())

    df = pd.DataFrame(res)
    df.to_csv(f"{OUT}/diag_uganda_34mb_profile.tsv", sep="\t", index=False)
    print("\n", df.to_string(index=False))


if __name__ == "__main__":
    main()

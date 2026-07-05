"""
Generate a small, synthetic single-cell RNA-seq dataset with realistic PBMC
marker-gene structure. Used as an offline / CI fallback so the pipeline runs
without downloading data. The real analysis targets 10x PBMC3k; this synthetic
set reproduces the same *shape* of problem (raw UMI counts, canonical markers,
mitochondrial genes, low-quality cells and doublets) so QC, clustering and
annotation behave meaningfully.

Not intended to be biologically exact, only structurally faithful.
"""
from __future__ import annotations
import numpy as np
import scanpy as sc
import anndata as ad

# Canonical PBMC marker genes per cell type (used to build structure and,
# later, to annotate clusters in the pipeline).
MARKERS = {
    "CD4 T":        ["IL7R", "CD3D", "CD3E", "CCR7"],
    "CD8 T":        ["CD8A", "CD3D", "GZMK", "CCL5"],
    "B":            ["MS4A1", "CD79A", "CD79B", "CD74"],
    "NK":           ["NKG7", "GNLY", "KLRD1", "NCAM1"],
    "CD14 Mono":    ["CD14", "LYZ", "S100A8", "S100A9"],
    "FCGR3A Mono":  ["FCGR3A", "MS4A7", "CST3"],
    "DC":           ["FCER1A", "CLEC10A", "CST3"],
    "Platelet":     ["PPBP", "PF4", "GP9"],
}

PROPORTIONS = {
    "CD4 T": 0.27, "CD8 T": 0.12, "B": 0.13, "NK": 0.07,
    "CD14 Mono": 0.22, "FCGR3A Mono": 0.07, "DC": 0.03, "Platelet": 0.02,
}


def generate(n_cells: int = 2700, n_genes: int = 2000, seed: int = 0) -> ad.AnnData:
    rng = np.random.default_rng(seed)

    marker_genes = sorted({g for gs in MARKERS.values() for g in gs})
    n_mt = 13
    mt_genes = [f"MT-{i}" for i in range(n_mt)]
    n_filler = n_genes - len(marker_genes) - n_mt
    filler_genes = [f"GENE{i:04d}" for i in range(n_filler)]
    genes = marker_genes + filler_genes + mt_genes
    gidx = {g: i for i, g in enumerate(genes)}

    # Assign cell types
    types = list(PROPORTIONS)
    probs = np.array([PROPORTIONS[t] for t in types])
    probs = probs / probs.sum()
    n_good = int(n_cells * 0.94)
    labels = rng.choice(types, size=n_good, p=probs)

    # Baseline expression: low for all genes, per-cell library-size factor
    base = 0.15
    lib = rng.gamma(shape=3.0, scale=1.0, size=n_good)  # size heterogeneity

    X = np.zeros((n_good, n_genes), dtype=np.float32)
    for c in range(n_good):
        lam = np.full(n_genes, base)
        # housekeeping spread on filler genes
        lam[len(marker_genes):len(marker_genes) + n_filler] += rng.gamma(1.0, 0.4, n_filler)
        # upregulate this cell's markers
        for g in MARKERS[labels[c]]:
            lam[gidx[g]] += rng.uniform(8, 26)
        # mild mito baseline
        lam[-n_mt:] += rng.uniform(0.2, 0.8, n_mt)
        rate = rng.gamma(shape=1.5, scale=lam / 1.5) * (lib[c] / lib.mean())
        X[c] = rng.poisson(rate)

    # Low-quality cells: high mito fraction, few genes
    n_lowq = n_cells - n_good
    Xlq = np.zeros((n_lowq, n_genes), dtype=np.float32)
    for c in range(n_lowq):
        lam = np.full(n_genes, base * 0.5)
        lam[-n_mt:] += rng.uniform(3, 9, n_mt)  # dying cells leak mito
        Xlq[c] = rng.poisson(rng.gamma(1.5, lam / 1.5))
    lq_labels = np.array(["low_quality"] * n_lowq)

    # A few doublets: sum of two random good cells
    n_dbl = int(n_good * 0.03)
    dbl_idx = rng.choice(n_good, size=(n_dbl, 2))
    Xdbl = (X[dbl_idx[:, 0]] + X[dbl_idx[:, 1]]).astype(np.float32)
    dbl_labels = np.array(["doublet"] * n_dbl)

    Xall = np.vstack([X, Xlq, Xdbl])
    truth = np.concatenate([labels, lq_labels, dbl_labels])

    obs_names = [f"CELL{i:05d}" for i in range(Xall.shape[0])]
    adata = ad.AnnData(
        X=Xall,
        obs={"true_label": truth},
    )
    adata.obs_names = obs_names
    adata.var_names = genes
    # shuffle cell order so structure is not trivially ordered
    perm = rng.permutation(adata.n_obs)
    adata = adata[perm].copy()
    return adata


if __name__ == "__main__":
    import argparse, os
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="data/pbmc_synthetic.h5ad")
    p.add_argument("--cells", type=int, default=2700)
    p.add_argument("--genes", type=int, default=2000)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    adata = generate(a.cells, a.genes, a.seed)
    adata.write(a.out)
    print(f"Wrote {a.out}  shape={adata.shape}")

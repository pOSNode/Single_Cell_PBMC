"""
Single-cell RNA-seq analysis pipeline (scanpy).

Standard scverse workflow applied to 10x PBMC data:
  load -> QC (MAD-based outlier filtering) -> normalise -> HVG ->
  PCA -> neighbours -> UMAP -> Leiden clustering -> marker genes ->
  cell-type annotation -> figures.

Data source:
  Tries the real 10x PBMC3k dataset via scanpy. If that host is unreachable
  (offline / restricted network / CI), it falls back to a synthetic
  PBMC-structured dataset with the same marker structure so the pipeline still
  runs end-to-end. The workflow itself is identical either way.

Usage:
  python -m src.pipeline --figdir figures
  python -m src.pipeline --synthetic     # force offline synthetic data
"""
from __future__ import annotations
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

from .make_synthetic import MARKERS, generate

sc.settings.verbosity = 1
sc.settings.autoshow = False


def _save(figdir: str, name: str):
    """Save the current matplotlib figure to an explicit, deterministic path."""
    path = os.path.join(figdir, name)
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close("all")
    print(f"[fig] {path}")


# ----------------------------------------------------------------------------- data
def load_data(force_synthetic: bool = False):
    if not force_synthetic:
        try:
            adata = sc.datasets.pbmc3k()
            adata.var_names_make_unique()
            return adata, "pbmc3k"
        except Exception as e:
            print(f"[data] Could not fetch real PBMC3k ({type(e).__name__}); "
                  f"using synthetic fallback.")
    return generate(), "synthetic"


# ------------------------------------------------------------------------------- QC
def mad_outlier(adata, metric: str, n_mads: float = 5.0):
    x = adata.obs[metric].values
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    if mad == 0:
        return np.zeros(len(x), dtype=bool)
    return (x < med - n_mads * mad) | (x > med + n_mads * mad)


def run_qc(adata, mt_prefix: str = "MT-", figdir: str | None = None):
    adata.var["mt"] = adata.var_names.str.startswith(mt_prefix)
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )

    metrics = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
    if figdir:
        sc.pl.violin(adata, metrics, jitter=0.4, multi_panel=True, show=False)
        _save(figdir, "qc_violins_before.png")

    out = (
        mad_outlier(adata, "total_counts", 5)
        | mad_outlier(adata, "n_genes_by_counts", 5)
        | mad_outlier(adata, "pct_counts_mt", 5)
        | (adata.obs["pct_counts_mt"] > 15)
    )
    n_before = adata.n_obs
    adata = adata[~out].copy()
    sc.pp.filter_genes(adata, min_cells=3)
    print(f"[qc] cells {n_before} -> {adata.n_obs} "
          f"(removed {n_before - adata.n_obs}); genes: {adata.n_vars}")

    if figdir:
        sc.pl.violin(adata, metrics, jitter=0.4, multi_panel=True, show=False)
        _save(figdir, "qc_violins_after.png")
    return adata


# ------------------------------------------------------------------ normalise / embed
def normalise_and_embed(adata, figdir: str | None = None, seed: int = 0):
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata

    sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
    if figdir:
        sc.pl.highly_variable_genes(adata, show=False)
        _save(figdir, "highly_variable_genes.png")

    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=seed)
    sc.tl.umap(adata, random_state=seed)
    sc.tl.leiden(adata, resolution=1.0, flavor="igraph",
                 n_iterations=2, directed=False, random_state=seed)
    print(f"[cluster] {adata.obs['leiden'].nunique()} Leiden clusters")
    return adata


# -------------------------------------------------------------------- markers / label
def annotate(adata):
    for ctype, genes in MARKERS.items():
        present = [g for g in genes if g in adata.raw.var_names]
        if present:
            sc.tl.score_genes(adata, present, score_name=f"score_{ctype}",
                              use_raw=True)
    score_cols = [f"score_{c}" for c in MARKERS if f"score_{c}" in adata.obs]
    mapping = {}
    for cl in adata.obs["leiden"].cat.categories:
        m = adata.obs.loc[adata.obs["leiden"] == cl, score_cols].mean()
        mapping[cl] = m.idxmax().replace("score_", "")
    adata.obs["cell_type"] = adata.obs["leiden"].map(mapping).astype("category")
    print("[annotate] cluster -> cell type:", mapping)
    return adata


def marker_analysis(adata, figdir: str | None = None):
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", use_raw=True)
    if figdir:
        sc.pl.rank_genes_groups(adata, n_genes=15, sharey=False, show=False)
        _save(figdir, "rank_genes.png")

        marker_flat = []
        for genes in MARKERS.values():
            for g in genes:
                if g in adata.raw.var_names and g not in marker_flat:
                    marker_flat.append(g)
        sc.pl.dotplot(adata, marker_flat, groupby="cell_type", use_raw=True,
                      show=False)
        _save(figdir, "marker_dotplot.png")
    return adata


# ------------------------------------------------------------------------------ plots
def embedding_plots(adata, figdir: str):
    color = ["leiden", "cell_type"]
    if "true_label" in adata.obs:
        color.append("true_label")
    sc.pl.umap(adata, color=color, wspace=0.4, show=False)
    _save(figdir, "umap_clusters.png")


# ------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--figdir", default="figures")
    ap.add_argument("--synthetic", action="store_true",
                    help="force offline synthetic data")
    ap.add_argument("--out", default=None, help="optional .h5ad output path")
    args = ap.parse_args()

    os.makedirs(args.figdir, exist_ok=True)
    if args.out:
        os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)

    adata, source = load_data(force_synthetic=args.synthetic)
    print(f"[data] source={source}  shape={adata.shape}")

    adata = run_qc(adata, figdir=args.figdir)
    adata = normalise_and_embed(adata, figdir=args.figdir)
    adata = annotate(adata)
    adata = marker_analysis(adata, figdir=args.figdir)
    embedding_plots(adata, args.figdir)

    if args.out:
        adata.write(args.out)
        print(f"[out] wrote {args.out}")
    print("[done] figures in", args.figdir)
    return adata


if __name__ == "__main__":
    main()

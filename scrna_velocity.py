# Project RNA velocity for DP1 passages 6 through 21 onto the Seurat UMAP.
from pathlib import Path

# Anchor relative paths before switching to the output directory.
ROOT = Path.cwd()
UMAP_CSV = ROOT / "scrna_passage_clusters/seurat_umap.csv"
CLUSTER_CSV = ROOT / "scrna_passage_clusters/seurat_clusters.csv"
LOOM_DIR = ROOT / "scrna_create_loom"
OUT = ROOT / "scrna_velocity"

# Keep temporary files and caches in the output directory.
import os
import sys

OUT.mkdir(parents=True, exist_ok=True)
os.chdir(OUT)
sys.dont_write_bytecode = True
os.environ["TMPDIR"] = str(OUT / "tmp")
(OUT / "tmp").mkdir(exist_ok=True)
os.environ["XDG_CACHE_HOME"] = str(OUT / "cache")
os.environ["XDG_CONFIG_HOME"] = str(OUT / "cache/config")
os.environ["MPLCONFIGDIR"] = str(OUT / "cache/matplotlib")
os.environ["NUMBA_CACHE_DIR"] = str(OUT / "cache/numba")
os.environ["MPLBACKEND"] = "Agg"
for setting in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"]:
    os.environ[setting] = "4"

import anndata as ad
import loompy
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv

# Use cell barcodes in the first column of each Seurat export as the index.
umap = pd.read_csv(UMAP_CSV, index_col=0, float_precision="round_trip")[["umap_1", "umap_2"]]
clusters = pd.read_csv(CLUSTER_CSV, index_col=0)["seurat_clusters"]
if not umap.index.is_unique or not clusters.index.is_unique or set(umap.index) != set(clusters.index):
    raise ValueError("UMAPとクラスタのCSVで細胞IDが重複、または不一致です。")
if not np.isfinite(umap.to_numpy()).all() or clusters.isna().any():
    raise ValueError("UMAP座標またはクラスタに欠損があります。")

# Match loom barcodes to Seurat suffixes -1 through -16 for passages 6 through 21.
samples = []
matches = []
reference_genes = None
for passage in range(6, 22):
    sample = f"DP1_P{passage}"
    suffix = f"-{passage - 5}"
    wanted = umap.index[umap.index.str.endswith(suffix)]
    with loompy.connect(str(LOOM_DIR / f"{sample}.loom"), mode="r", validate=False) as loom:
        cell_ids = []
        for cell in loom.ca["CellID"]:
            prefix, barcode = cell.split(":")
            if prefix != sample:
                raise ValueError(f"{sample}のloomに別のサンプルの細胞があります。")
            barcode = barcode.removesuffix("x").removesuffix("-1")
            cell_ids.append(barcode + suffix)
        cell_ids = pd.Index(cell_ids)
        if not cell_ids.is_unique or len(wanted) == 0:
            raise ValueError(f"{sample}のバーコードまたは継代番号を確認してください。")
        positions = cell_ids.get_indexer(wanted)
        if (positions < 0).any():
            raise ValueError(f"{sample}のSeurat細胞がloomに{sum(positions < 0)}個見つかりません。")

        genes = pd.DataFrame({"Gene": loom.ra["Gene"]}, index=pd.Index(loom.ra["Accession"], name="Accession"))
        if reference_genes is None:
            reference_genes = genes
        if not genes.index.is_unique or not genes.equals(reference_genes):
            raise ValueError(f"{sample}の遺伝子IDまたは遺伝子順が一致しません。")
        spliced = loom.layers["spliced"].sparse().T.tocsr()[positions].astype("float32")
        unspliced = loom.layers["unspliced"].sparse().T.tocsr()[positions].astype("float32")

    cells = pd.DataFrame({"passage": passage}, index=wanted)
    part = ad.AnnData(X=spliced, obs=cells, var=genes)
    part.layers["spliced"] = spliced
    part.layers["unspliced"] = unspliced
    samples.append(part)
    matches.append({"sample": sample, "loom_cells": len(cell_ids), "seurat_cells_matched": len(wanted)})
    print(f"{sample}: {len(wanted):,} cells", flush=True)

# Keep passage suffixes so identical barcodes from different passages remain distinct.
adata = ad.concat(samples, axis=0, merge="same")
del samples, part, spliced, unspliced
if not adata.obs_names.is_unique or set(adata.obs_names) != set(umap.index):
    raise ValueError("結合後の細胞IDがSeuratの細胞IDと一致しません。")
adata.obsm["X_umap"] = umap.loc[adata.obs_names].to_numpy(copy=True)
adata.obs["seurat_clusters"] = pd.Categorical(clusters.loc[adata.obs_names])
pd.DataFrame(matches).to_csv(OUT / "barcode_matches.csv", index=False)

# Fit one stochastic velocity model across all passages and reuse the Seurat embedding.
np.random.seed(1234)
scv.pp.filter_and_normalize(adata, min_shared_counts=20)
sc.pp.log1p(adata)  # Log-transform X only. Keep both count layers on the linear scale.
sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=2000, subset=True)
sc.pp.pca(adata, n_comps=30, random_state=1234)
sc.pp.neighbors(adata, n_neighbors=30, n_pcs=30, random_state=1234)
scv.pp.moments(adata, n_neighbors=30, n_pcs=30)
scv.tl.velocity(adata, mode="stochastic")
scv.tl.velocity_graph(adata, n_jobs=4, backend="threading", show_progress_bar=False)
scv.tl.velocity_embedding(adata, basis="umap")

# Validate the projected vectors and export per-cell coordinates and velocities.
vectors = adata.obsm["velocity_umap"]
if not np.isfinite(vectors).all() or not np.any(vectors != 0):
    raise ValueError("有限のvelocityベクトルを推定できませんでした。")
np.testing.assert_array_equal(adata.obsm["X_umap"], umap.loc[adata.obs_names].to_numpy())
result = adata.obs[["passage", "seurat_clusters"]].copy()
result[["umap_1", "umap_2"]] = adata.obsm["X_umap"]
result[["velocity_1", "velocity_2"]] = vectors
result.to_csv(OUT / "cell_velocity_umap.csv.gz", index_label="cell")

# Match the cluster order and colors in the Seurat plots.
cluster_order = [f"C{i}" for i in range(11)]
colors = ["#B43339", "#AD7210", "#92965A", "#4F8728", "#008776", "#37424F", "#379BCC", "#284E9B", "#9C56A3", "#A67588", "#786E8A"]
adata.obs["seurat_clusters"] = adata.obs["seurat_clusters"].cat.reorder_categories(cluster_order)
fig, ax = plt.subplots(figsize=(7.5, 5.5))
scv.pl.velocity_embedding_stream(adata, basis="umap", color="seurat_clusters", palette=colors, legend_loc="right margin", size=3, alpha=0.9, density=1.25, arrow_color="#222222", title="", ax=ax, show=False)
ax.set_aspect("equal")
for collection in ax.collections:
    collection.set_rasterized(True)
fig.savefig(OUT / "DP1_velocity_UMAP.png", dpi=600, bbox_inches="tight")
fig.savefig(OUT / "DP1_velocity_UMAP.pdf", dpi=600, bbox_inches="tight")
plt.close(fig)
adata.write_h5ad(OUT / "DP1_velocity.h5ad", compression="lzf")
print(f"Saved {adata.n_obs:,} cells and {int(adata.var['velocity_genes'].sum())} velocity genes to {OUT}", flush=True)

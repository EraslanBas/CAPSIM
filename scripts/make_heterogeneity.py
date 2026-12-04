"""Figures for docs/source/heterogeneity.md: five contexts with different control-cell heterogeneity.

    python scripts/make_heterogeneity.py

Needs scanpy (with umap-learn) and matplotlib, which CAPSIM itself does not. The contexts differ in
``activity_sd`` (0.1 to 1.5); everything else is the default, except fewer cells (3,000 controls and
about 20 cells per perturbation per context) to keep the UMAPs readable and the run short.
Writes docs/source/img/heterogeneity_*.png and prints the numbers quoted on the page.
"""
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import scanpy as sc

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from capsim import Simulator  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "docs" / "source" / "img"
SDS = [0.1, 0.3, 0.5, 1.0, 1.5]
NAMES = [f"sd {s:g}" for s in SDS]
KIND_COLORS = {"control": "#bdbdbd", "member": "#1f77b4", "regulator": "#ff7f0e", "null": "#2ca02c"}

sim = Simulator(activity_sd=SDS, context_names=NAMES, n_control_cells=3000,
                cells_median=20, cells_sdlog=0.3, cells_range=(10, 40))
t = sim.truth()
c = sim.cfg
on = t["activity_mean"] > (c.on + c.off) / 2                      # [contexts, programs]
everywhere = int(np.flatnonzero(on.all(0))[0])                   # the program on in every context
kind_of = dict(zip(t["perturbations"], t["perturbation_kind"]))

adatas = []
for ci, name in enumerate(NAMES):
    counts, labels, _, _ = sim.context(ci)
    a = ad.AnnData(counts.astype(np.float32))
    a.var_names = t["genes"]
    a.obs["context"] = name
    a.obs["kind"] = ["control" if g == "non-targeting" else kind_of[g] for g in labels]
    adatas.append(a)
adata = ad.concat(adatas, index_unique="-")
adata.obs["context"] = adata.obs["context"].astype("category").cat.reorder_categories(NAMES)
sc.pp.normalize_total(adata, target_sum=c.target_sum)
sc.pp.log1p(adata)

# scores on the program on everywhere: its positively loaded genes, as scanpy scores a gene set
genes = t["genes"][t["W"][:, everywhere] > 0]
sc.tl.score_genes(adata, genes, score_name="score")


def embed(a):
    sc.pp.pca(a, n_comps=30)
    sc.pp.neighbors(a, n_neighbors=15, random_state=0)
    sc.tl.umap(a, random_state=0)
    return a


# control-cell heterogeneity per context, in a PCA of all controls: mean distance to the context's
# centroid, and the s.d. of the controls' score on the program on everywhere
ctrl = embed(adata[adata.obs["kind"] == "control"].copy())
spread, score_sd = [], []
for name in NAMES:
    m = (ctrl.obs["context"] == name).to_numpy()
    p = ctrl.obsm["X_pca"][m]
    spread.append(float(np.linalg.norm(p - p.mean(0), axis=1).mean()))
    score_sd.append(float(ctrl.obs["score"].to_numpy()[m].std()))
print("spread (mean distance to centroid, 30 PCs):", dict(zip(NAMES, np.round(spread, 2))))
print("s.d. of the controls' score:", dict(zip(NAMES, np.round(score_sd, 3))))
print("programs on per context:", on.sum(1), "program on everywhere:", everywhere)

ccol = plt.get_cmap("viridis")(np.linspace(0, 0.9, len(NAMES)))

# Figure 1: the controls of all contexts in one embedding, and their spread
fig, axes = plt.subplots(1, 3, figsize=(13, 3.9), gridspec_kw=dict(width_ratios=[1, 1.15, 1.1]))
u = ctrl.obsm["X_umap"]
ax = axes[0]
for name, col in zip(NAMES, ccol):
    m = (ctrl.obs["context"] == name).to_numpy()
    ax.scatter(u[m, 0], u[m, 1], s=1, color=col, label=name, rasterized=True)
    ax.annotate(name, u[m].mean(0), fontsize=8, ha="center", va="center", weight="bold",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
ax.set_title("controls, by context", fontsize=9)
ax = axes[1]
o = np.argsort(ctrl.obs["score"].to_numpy())
sc_ = ax.scatter(u[o, 0], u[o, 1], s=1, c=ctrl.obs["score"].to_numpy()[o], cmap="magma", rasterized=True)
fig.colorbar(sc_, ax=ax, shrink=0.8)
ax.set_title(f"controls, score on program {everywhere} (on everywhere)", fontsize=9)
for ax in axes[:2]:
    ax.set_xticks([]); ax.set_yticks([])
ax = axes[2]
x = np.arange(len(NAMES))
ax.bar(x, spread, 0.6, color=ccol, label="spread in 30 PCs")
ax.set_ylabel("mean distance to the centroid (30 PCs)", fontsize=8)
ax2 = ax.twinx()
ax2.plot(x, score_sd, "o-", color="black", label=f"s.d. of the score on program {everywhere}")
ax2.set_ylabel(f"s.d. of the score on program {everywhere}", fontsize=8)
ax2.set_ylim(0, None)
ax.set_xticks(x, NAMES, fontsize=8)
ax.set_title("control-cell heterogeneity", fontsize=9)
ax2.legend(fontsize=7, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(OUT / "heterogeneity_controls.png", dpi=130)
plt.close(fig)

# Figure 2: each context on its own, controls and perturbed cells
fig, axes = plt.subplots(2, len(NAMES), figsize=(3.1 * len(NAMES), 6.4))
for j, name in enumerate(NAMES):
    a = embed(adata[adata.obs["context"] == name].copy())
    u = a.obsm["X_umap"]
    kind = a.obs["kind"].to_numpy()
    ax = axes[0, j]
    for k in ["control", "null", "member", "regulator"]:
        m = kind == k
        ax.scatter(u[m, 0], u[m, 1], s=1.5, color=KIND_COLORS[k], label=k, rasterized=True)
    ax.set_title(name, fontsize=9)
    if j == 0:
        ax.legend(markerscale=5, fontsize=7, frameon=False, loc="best")
    ax = axes[1, j]
    sc_ = ax.scatter(u[:, 0], u[:, 1], s=1.5, c=a.obs["score"], cmap="magma", rasterized=True)
    fig.colorbar(sc_, ax=ax, shrink=0.7)
    ax.set_title(f"score, program {everywhere}", fontsize=9)
for ax in axes.ravel():
    ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout()
fig.savefig(OUT / "heterogeneity_contexts.png", dpi=130)
plt.close(fig)
print("written", OUT / "heterogeneity_controls.png", OUT / "heterogeneity_contexts.png")

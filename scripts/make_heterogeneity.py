"""Figure for docs/source/heterogeneity.md: the controls of five contexts at five levels of heterogeneity.

    python scripts/make_heterogeneity.py

Needs scanpy (with umap-learn) and matplotlib, which CAPSIM itself does not. One simulation per
``activity_sd`` value, all with the default seed, so the network and the contexts are the same and
only the controls' heterogeneity changes. Only control cells are used (2,000 per context).
Writes docs/source/img/heterogeneity_umaps.png.
"""
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import scanpy as sc

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from capsim import Simulator  # noqa: E402
from capsim.simulator import CONTROL  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "docs" / "source" / "img"
SDS = [0.1, 0.5, 1.0, 2.0, 3.0]
COLORS = plt.get_cmap("tab10").colors

fig, axes = plt.subplots(1, len(SDS), figsize=(3.4 * len(SDS), 3.6))
for ax, sd in zip(axes, SDS):
    # few perturbed cells: only the controls are kept
    sim = Simulator(activity_sd=sd, n_control_cells=2000, cells_median=10, cells_sdlog=0.0,
                    cells_range=(10, 10))
    parts = []
    for ci, name in enumerate(sim.contexts):
        counts, labels, _, _ = sim.context(ci)
        a = ad.AnnData(counts[labels == CONTROL].astype(np.float32))
        a.obs["context"] = name
        parts.append(a)
    adata = ad.concat(parts, index_unique="-")
    sc.pp.normalize_total(adata, target_sum=sim.cfg.target_sum)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30)
    sc.pp.neighbors(adata, n_neighbors=15, random_state=0)
    sc.tl.umap(adata, random_state=0)
    u = adata.obsm["X_umap"]
    for name, col in zip(sim.contexts, COLORS):
        m = (adata.obs["context"] == name).to_numpy()
        ax.scatter(u[m, 0], u[m, 1], s=1, color=col, label=name, rasterized=True)
    ax.set_title(f"activity_sd = {sd:g}", fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
    print("done", sd, flush=True)
axes[0].legend(markerscale=6, fontsize=7, frameon=False, loc="best")
fig.tight_layout()
fig.savefig(OUT / "heterogeneity_umaps.png", dpi=130)
print("written", OUT / "heterogeneity_umaps.png")

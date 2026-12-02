"""Write a simulation to disk: one h5ad per context, the ground truth and the config.

Layout under ``out_dir``::

    <ctx>/<ctx>.h5ad      X = log1p(counts normalised to target_sum), layers['counts'],
                          obs['target_gene'] ('non-targeting' for controls), obs['context'],
                          var['program_<k>'] (gene in program k)
    truth.npz             the network, the contexts and the program shifts (Simulator.truth())
    truth_<ctx>.npz       per pair: the true logFC [perts, genes] and z [perts, programs]
    config.json           the SimConfig used

Needs ``anndata`` and ``pandas`` (``pip install capsim[io]``).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from .simulator import CONTROL, Simulator


def context_anndata(sim: Simulator, ci: int):
    """The cells of context ``ci`` as an AnnData, plus the true ``lfc`` and ``z`` of its pairs."""
    import anndata as ad
    import pandas as pd

    cfg, name = sim.cfg, sim.contexts[ci]
    counts, labels, lfc, z = sim.context(ci)
    norm = sp.diags(cfg.target_sum / np.maximum(counts.sum(1).A1, 1)) @ counts.astype(np.float32)
    norm.data = np.log1p(norm.data)
    obs = pd.DataFrame({"target_gene": labels, "context": name},
                       index=[f"{name}_cell{i}" for i in range(len(labels))])
    var = pd.DataFrame(index=pd.Index(sim.genes, name="gene"))
    for k in range(cfg.n_programs):
        var[f"program_{k}"] = sim.W[:, k] != 0
    a = ad.AnnData(X=norm.astype(np.float32).tocsr(), obs=obs, var=var)
    a.layers["counts"] = counts
    return a, lfc, z


def write_dataset(sim: Simulator, out_dir, contexts=None, verbose: bool = True) -> Path:
    """Simulate the cells of every context (or of ``contexts``, names or indices) and write them."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    np.savez_compressed(out / "truth.npz", **sim.truth())
    (out / "config.json").write_text(json.dumps(sim.cfg.to_dict(), indent=2))
    if verbose:
        print(f"ground truth: {len(sim.perts)} perturbations, {sim.cfg.n_programs} programs, "
              f"contexts {sim.contexts}", flush=True)
    which = range(len(sim.contexts)) if contexts is None else [
        sim.contexts.index(c) if isinstance(c, str) else int(c) for c in contexts]
    for ci in which:
        name = sim.contexts[ci]
        a, lfc, z = context_anndata(sim, ci)
        (out / name).mkdir(exist_ok=True)
        a.write_h5ad(out / name / f"{name}.h5ad", compression="lzf")
        np.savez_compressed(out / f"truth_{name}.npz", lfc=lfc, z=z,
                            perturbations=sim.genes[sim.perts], genes=sim.genes)
        if verbose:
            n_ctrl = int((a.obs["target_gene"] == CONTROL).sum())
            print(f"{name}: {a.n_obs:,} cells ({n_ctrl:,} controls), median UMI "
                  f"{np.median(a.layers['counts'].sum(1).A1):.0f}, {time.time() - t0:.0f}s", flush=True)
    return out


def load_config(path) -> dict:
    """The settings stored in a config.json (or any JSON file of settings)."""
    return json.loads(Path(path).read_text())

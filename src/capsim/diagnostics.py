"""Measure the properties of a simulation from its ground truth, before or after simulating cells.

``describe(sim)`` returns a nested dict of the properties the documentation's recipes are about:
how many programs a gene is in and how similar the programs are; how many programs are on per
context; how much the effects change between contexts; and how many genes each pair moves.
Everything is computed from the truth (no cells), in a few seconds for the default size.

Thresholds: a program "moves" when |z| > 0.05 (z: the true program change, on the softplus
scale); a gene "moves" when |true logFC| > ln 1.2 (1.2-fold), the target gene itself excluded.
"""

from __future__ import annotations

import itertools

import numpy as np

from .simulator import Simulator

Z_MOVES = 0.05
LFC_MOVES = float(np.log(1.2))


def program_similarity(W: np.ndarray):
    """|cos| of the loading vectors and Jaccard similarity of the gene sets, [P, P] each.

    For true loadings |cos| over all genes equals |cos| over the union of the two programs'
    genes, because a gene outside a program has a loading of exactly 0.
    """
    norm = np.linalg.norm(W, axis=0)
    U = W / np.where(norm > 0, norm, 1)
    cos = np.abs(U.T @ U)
    mem = (W != 0).astype(int)
    inter = mem.T @ mem
    size = mem.sum(0)
    union = size[:, None] + size[None, :] - inter
    jac = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    return cos, jac


def _pairs(P):
    return [(a, b) for a in range(P) for b in range(a + 1, P)]


def network(sim: Simulator) -> dict:
    W, P = sim.W, sim.cfg.n_programs
    mem = W != 0
    k = mem.sum(1)
    cos, jac = program_similarity(W)
    pairs = _pairs(P)
    c = np.array([cos[a, b] for a, b in pairs])
    j = np.array([jac[a, b] for a, b in pairs])
    top = sorted(pairs, key=lambda ab: -cos[ab])[:8]
    shared = np.array([(k[mem[:, q]] >= 2).mean() for q in range(P)])
    return {
        "genes_in_a_program": int((k > 0).sum()),
        "genes_per_membership_count": {int(m): int((k == m).sum()) for m in range(1, int(k.max()) + 1)},
        "program_size": {"min": int(mem.sum(0).min()), "median": float(np.median(mem.sum(0))),
                         "max": int(mem.sum(0).max())},
        "shared_share_per_program": {"min": float(shared.min()), "median": float(np.median(shared)),
                                     "max": float(shared.max())},
        "max_abs_cos": float(c.max()), "min_angle_deg": float(np.degrees(np.arccos(min(c.max(), 1.0)))),
        "pairs_abs_cos_above_0.5": int((c > 0.5).sum()), "max_jaccard": float(j.max()),
        "most_similar_pairs": [{"programs": [int(a), int(b)], "abs_cos": round(float(cos[a, b]), 3),
                                "jaccard": round(float(jac[a, b]), 3)} for a, b in top],
        "loadings_positive": float((W[mem] > 0).mean()),
        "program_w_scale": {"min": float(sim.program_w_scale.min()), "max": float(sim.program_w_scale.max())},
        "program_v_scale": {"min": float(sim.program_v_scale.min()), "max": float(sim.program_v_scale.max())},
    }


def perturbations(sim: Simulator) -> dict:
    kind, V = sim.pert_kind, sim.V
    reg = sim.perts[kind == "regulator"]
    mem = sim.perts[kind == "member"]
    nreg = (V[:, reg] != 0).sum(0)
    return {
        "members": int((kind == "member").sum()), "regulators": int((kind == "regulator").sum()),
        "nulls": int((kind == "null").sum()),
        "members_with_an_edge": int(((V[:, mem] != 0).any(0)).sum()),
        "programs_per_regulator": {"mean": float(nreg.mean()) if len(nreg) else 0.0,
                                   "max": int(nreg.max()) if len(nreg) else 0},
        "edges": int((V != 0).sum()), "edges_negative": float((V[V != 0] < 0).mean()) if (V != 0).any() else 0.0,
        "cells_per_pair": {"mean": float(sim.n_cells.mean()), "median": float(np.median(sim.n_cells)),
                           "min": int(sim.n_cells.min()), "max": int(sim.n_cells.max())},
    }


def contexts(sim: Simulator) -> dict:
    on = sim.gate > 0.5
    nz = sim.V != 0
    F = sim.edge_factor[:, nz]
    E = sim.edge_contexts[:, nz]
    return {
        "programs_on_per_context": [int(x) for x in on.sum(1)],
        "programs_on_everywhere": int(on.all(0).sum()),
        "contexts_on_per_program": [int(x) for x in on.sum(0)],
        "gate_on_median": float(np.median(sim.gate[on])) if on.any() else None,
        "gate_off_median": float(np.median(sim.gate[~on])) if (~on).any() else None,
        "edges_in_some_contexts_only": float((~E.all(0)).mean()) if nz.any() else 0.0,
        "edge_factor_abs": {"median": float(np.median(np.abs(F))), "p5": float(np.percentile(np.abs(F), 5)),
                            "p95": float(np.percentile(np.abs(F), 95))} if nz.any() else None,
        "edge_context_reversed": float((F < 0).mean()) if nz.any() else 0.0,
        "activity_sd_per_context": [float(x) for x in sim.activity_sd],
        "genes_with_context_baseline": int((sim.baseline_offset != 0).any(0).sum()),
        "context_baseline_offset_sd": float(sim.baseline_offset[:, (sim.baseline_offset != 0).any(0)].std())
                                      if (sim.baseline_offset != 0).any() else 0.0,
    }


def effects(sim: Simulator, n_reference: int = 300) -> dict:
    """Context dependence (from z) and effect sizes (from the true logFC), per perturbation kind."""
    C = len(sim.contexts)
    try:                          # many small products: more BLAS threads only add overhead
        from threadpoolctl import threadpool_limits
        limit = threadpool_limits(8)
    except ImportError:
        limit = None
    try:
        L, Z = zip(*(sim.true_effects(ci, n_reference) for ci in range(C)))
    finally:
        if limit is not None:
            limit.restore_original_limits()
    L, Z = np.stack(L), np.stack(Z)                                  # [C, perts, genes / programs]
    target = np.zeros(L.shape[1:], bool)
    target[np.arange(len(sim.perts)), sim.perts] = True
    moved = (np.abs(L) > LFC_MOVES) & ~target[None]
    n_moved = moved.sum(2)                                           # [C, perts]
    out = {"pairs_moving_no_gene": float((n_moved == 0).mean()),
           "pairs_moving_at_least_10_genes": float((n_moved >= 10).mean()),
           "pairs_moving_at_least_50_genes": float((n_moved >= 50).mean()),
           "genes_moved_by_some_pair": int(moved.any((0, 1)).sum())}
    for kd in ("member", "regulator"):
        idx = np.flatnonzero(sim.pert_kind == kd)
        if not len(idx):
            continue
        cs, same, still = [], [], []
        for j in idx:
            still += [bool((np.abs(Z[c, j]) <= Z_MOVES).all()) for c in range(C)]
            for a, b in itertools.combinations(range(C), 2):
                x, y = Z[a, j], Z[b, j]
                sx, sy = set(np.flatnonzero(np.abs(x) > Z_MOVES)), set(np.flatnonzero(np.abs(y) > Z_MOVES))
                if sx or sy:
                    same.append(sx == sy)
                if np.linalg.norm(x) >= 0.02 and np.linalg.norm(y) >= 0.02:
                    cs.append(float(x @ y / np.linalg.norm(x) / np.linalg.norm(y)))
        out[kd + "s"] = {
            "pairs_moving_no_program": float(np.mean(still)),
            "context_pairs_same_programs": float(np.mean(same)) if same else None,
            "context_pairs_cos_median": float(np.median(cs)) if cs else None,
            "context_pairs_opposite": float(np.mean(np.array(cs) < 0)) if cs else None,
        }
    return out


def describe(sim: Simulator, with_effects: bool = True, n_reference: int = 300) -> dict:
    """All properties of a simulation (see the module docstring)."""
    d = {"network": network(sim), "perturbations": perturbations(sim), "contexts": contexts(sim)}
    if with_effects:
        d["effects"] = effects(sim, n_reference)
    return d


def summary(d: dict) -> str:
    """A short, readable version of ``describe``'s result."""
    n, p, c = d["network"], d["perturbations"], d["contexts"]
    lines = [
        f"programs: {n['genes_in_a_program']:,} genes in a program; sizes {n['program_size']['min']}-"
        f"{n['program_size']['max']}; genes per number of programs {n['genes_per_membership_count']}",
        f"similarity: max |cos| {n['max_abs_cos']:.2f} ({n['min_angle_deg']:.0f} deg), "
        f"{n['pairs_abs_cos_above_0.5']} pairs with |cos| > 0.5, max Jaccard {n['max_jaccard']:.2f}",
        f"perturbations: {p['members']} members ({p['members_with_an_edge']} with an edge), "
        f"{p['regulators']} regulators ({p['programs_per_regulator']['mean']:.1f} programs each), "
        f"{p['nulls']} nulls; cells per pair mean {p['cells_per_pair']['mean']:.0f}",
        f"contexts: programs on per context {c['programs_on_per_context']}, on everywhere "
        f"{c['programs_on_everywhere']}; edges in some contexts only {c['edges_in_some_contexts_only']:.0%}, "
        f"reversed per context {c['edge_context_reversed']:.0%}",
    ]
    if "effects" in d:
        e = d["effects"]
        lines.append(f"effects: pairs moving no gene {e['pairs_moving_no_gene']:.0%}, >= 10 genes "
                     f"{e['pairs_moving_at_least_10_genes']:.0%}, >= 50 genes {e['pairs_moving_at_least_50_genes']:.0%}")
        for kd in ("members", "regulators"):
            if kd in e:
                k = e[kd]
                same = "n/a" if k["context_pairs_same_programs"] is None else f"{k['context_pairs_same_programs']:.0%}"
                opp = "n/a" if k["context_pairs_opposite"] is None else f"{k['context_pairs_opposite']:.0%}"
                lines.append(f"  {kd}: no program moved in {k['pairs_moving_no_program']:.0%} of (perturbation, "
                             f"context); same programs in two contexts {same}; opposite direction {opp}")
    return "\n".join(lines)

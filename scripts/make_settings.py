"""Write docs/source/settings.md: every SimConfig setting with its meaning and default.

    python scripts/make_settings.py

Fails if a setting of SimConfig is missing here (or listed here but gone from the code), so the
page always covers the code.
"""
import dataclasses
from pathlib import Path

from capsim import SimConfig

DOCS = Path(__file__).resolve().parents[1] / "docs" / "source"

GROUPS = [
    ("Size", "How big the screen is.", [
        ("n_genes", "genes"),
        ("n_programs", "programs"),
        ("n_contexts", "contexts"),
        ("context_names", "context names (empty: `ctx1`, `ctx2`, …)"),
        ("seed", "random seed; the same settings and seed give the same data"),
    ]),
    ("Programs: loadings W", "Which genes each program contains, and with which loadings. The same in every context.", [
        ("program_size", "genes per program, uniform in this range"),
        ("memberships_p", "programs per program gene: geometric, P(k) ∝ p (1 − p)^(k − 1); 1 = disjoint programs"),
        ("memberships_max", "at most this many programs per gene"),
        ("w_positive", "probability that a gene's main sign is positive"),
        ("w_median", "median loading size (log-normal), divided by √k for a gene in k programs"),
        ("w_sdlog", "s.d. of the log loading size"),
        ("w_max", "cap on the loading size"),
        ("shared_sign_agreement", "a gene keeps its main sign in each of its programs with this probability"),
        ("shared_magnitude_sdlog", "a loading copied into a partner program: the original size times LogNormal(0, this)"),
        ("program_w_scale_sdlog", "per-program scale of the loadings: each program's loadings times its own LogNormal(0, this), after the cap (0: all programs on one scale). Scales every effect through the program and its variation in controls"),
    ]),
    ("Correlated program pairs", "Pairs of programs made similar on purpose, to different degrees.", [
        ("partner_pairs", "number of disjoint pairs of correlated programs (0: none; at most n_programs / 2)"),
        ("partner_affinity", "range of the probability that a paired program's gene, if it gets a second program, gets the partner"),
        ("partner_shared", "range of the share f of the smaller program's genes copied into its partner; sets how similar the pair is"),
        ("partner_shared_even", "true: the pairs' f evenly spaced over that range; false: uniform at random"),
        ("partner_by_size", "true: pair programs of similar size, so a large f can make a pair very similar"),
    ]),
    ("Perturbations and edges V", "Which genes are knocked down, and which programs each knockdown moves.", [
        ("n_member_perts", "perturbed program genes (members)"),
        ("p_member_edge", "share of members with an edge into each of their programs (sign opposite to the loading)"),
        ("v_member_median", "median size of a member edge (log-normal)"),
        ("n_regulator_perts", "perturbed genes outside all programs (regulators)"),
        ("regulator_programs", "mean number of programs per regulator: 1 + Poisson(mean − 1)"),
        ("p_regulator_down", "share of regulator edges that lower their program"),
        ("v_regulator_median", "median size of a regulator edge (log-normal)"),
        ("v_sdlog", "s.d. of the log edge size"),
        ("v_max", "cap on the edge size"),
        ("program_v_scale_sdlog", "per-program scale of the edges: the edges into each program times its own LogNormal(0, this), after the cap (0: none). Scales how strongly perturbations move the program; controls unchanged"),
        ("n_null_perts", "perturbed genes with no edge (nulls): only their own transcript changes"),
    ]),
    ("Contexts: program activity", "How active each program is in each context.", [
        ("on", "mean activity of a program that is on (gate σ(on))"),
        ("off", "mean activity of a program that is off (gate σ(off)); lower = an off program responds less"),
        ("p_on", "probability that a program is on in a context"),
        ("n_always_on", "programs on in every context"),
        ("min_contexts_on", "every program is on in at least this many contexts (0: no minimum)"),
        ("context_jitter", "s.d. of the jitter added to each context's mean activities"),
        ("activity_sd", "s.d. of the cell-to-cell activity noise: one value, or a list with one per context (how heterogeneous each context's cells are)"),
        ("activity_corr", "correlation of that noise between programs (from two shared factors)"),
        ("activity_noise", "its shape: `gaussian` or `laplace`"),
    ]),
    ("Contexts: baseline expression", "Whether genes have a different baseline in each context. Off by default; the offsets cancel from every true effect.", [
        ("context_baseline_share", "share of genes whose baseline differs between contexts (0: the same baseline everywhere)"),
        ("context_baseline_sd", "s.d. of those offsets; a gene's offsets are centred over the contexts"),
        ("context_baseline_genes", "which genes can get an offset: `all` or `no_program`"),
    ]),
    ("Contexts: edges", "How each perturbation's edges change between contexts.", [
        ("p_member_context_specific", "share of member edges present in some contexts only (each context with probability 1/2, at least one, not all)"),
        ("p_regulator_context_specific", "the same for regulator edges"),
        ("edge_context_sdlog", "each edge's strength per context is multiplied by LogNormal(0, this)"),
        ("edge_context_flip", "probability that an edge's sign is reversed in a context"),
        ("feedback_gain", "largest gain of the feedback through members with edges (0: no feedback)"),
        ("cascade_steps", "terms of the program shift: the direct edge and the feedback steps after it"),
    ]),
    ("Knockdown", "How strongly each cell is knocked down.", [
        ("efficiency_beta", "Beta(α, β) of each perturbation's mean knockdown efficiency"),
        ("efficiency_concentration", "concentration of the per-cell efficiency around that mean"),
        ("p_escape", "share of cells with no knockdown at all"),
    ]),
    ("Cells and counts", "How many cells, and how counts are drawn.", [
        ("n_control_cells", "control cells per context"),
        ("cells_median", "median cells per (perturbation, context) pair (log-normal)"),
        ("cells_sdlog", "s.d. of the log number of cells per pair"),
        ("cells_range", "cells per pair clipped to this range"),
        ("cells_source", "a `.npy` of cells-per-pair counts to draw from instead (e.g. a real screen's)"),
        ("baseline_mean", "mean of the genes' baseline log expression"),
        ("baseline_sd", "s.d. of the baseline log expression"),
        ("baseline_max", "cap on the baseline log expression"),
        ("size_factor_sdlog", "s.d. of the cells' log size factors"),
        ("nb_size_median", "median negative-binomial size (dispersion) per gene"),
        ("nb_size_sdlog", "s.d. of the log negative-binomial size"),
        ("target_sum", "normalisation total for `X` = log1p(counts / total · target_sum)"),
    ]),
]


def fmt(v):
    if v is None:
        return "none"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(fmt(x) for x in v) + "]"
    if isinstance(v, float):
        return f"{v:g}"
    return str(v)


def main():
    names = {f.name for f in dataclasses.fields(SimConfig)}
    listed = [k for _, _, rows in GROUPS for k, _ in rows]
    assert sorted(listed) == sorted(names), set(names) ^ set(listed)
    d = SimConfig().to_dict()
    out = ["# Settings", "",
           "Every field of `SimConfig`, with its default. Set them in Python "
           "(`Simulator(n_genes=1000)` or `SimConfig(...)`), in a JSON file (`capsim simulate out --config my.json`) "
           "or one by one (`--set n_genes=1000`). `capsim defaults` prints them all as JSON. "
           "Which settings to change for which property is on the [Recipes](recipes.md) page.", ""]
    for title, intro, rows in GROUPS:
        out += [f"## {title}", "", intro, "", "| setting | default | meaning |", "|---|---|---|"]
        out += [f"| `{k}` | `{fmt(d[k])}` | {m} |" for k, m in rows]
        out.append("")
    (DOCS / "settings.md").write_text("\n".join(out))
    print("written", DOCS / "settings.md", len(listed), "settings")


if __name__ == "__main__":
    main()

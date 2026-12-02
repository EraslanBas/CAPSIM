"""Measure every recipe and write docs/source/recipes.md and examples/<recipe>.json.

    python scripts/make_recipes.py

Each recipe is a set of changes to the defaults. Its properties are measured with
capsim.diagnostics.describe on the ground truth (no cells), so the numbers in the documentation
are the ones the code gives.
"""
import json
from pathlib import Path

import numpy as np

from capsim import Simulator
from capsim.diagnostics import describe, summary

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "source"
EXAMPLES = ROOT / "examples"

OFF_CONTEXT = dict(edge_context_sdlog=0.0, edge_context_flip=0.0, p_member_context_specific=0.0,
                   p_regulator_context_specific=0.0)

# (name, title, what it is for, overrides)
RECIPES = [
    ("default", "The defaults",
     "The example data set of the documentation: strongly context-specific effects, overlapping "
     "programs and seven correlated pairs, the closest 34 degrees apart.", {}),
    ("context_invariant", "No context dependence",
     "Every program on everywhere and every edge the same in every context: the contexts differ "
     "only by noise. A baseline for methods that model context.",
     dict(p_on=1.0, **OFF_CONTEXT)),
    ("gating_only", "Gating only",
     "Programs switch on and off between contexts, but the edges are the same everywhere: a "
     "perturbation's effect changes only in size, never in direction or target.",
     dict(**OFF_CONTEXT)),
    ("mild_context", "Mild context dependence",
     "Weaker gating (an off program still responds at about a fifth of full strength), most "
     "programs on, fewer context-specific edges: contexts look alike, with differences in strength.",
     dict(off=-1.5, p_on=0.6, n_always_on=3, min_contexts_on=0, p_member_context_specific=0.0)),
    ("strong_rewiring", "Strong rewiring",
     "Most edges exist in some contexts only and more of them reverse: the same perturbation "
     "reaches different programs, or none, in different contexts.",
     dict(p_member_context_specific=0.8, p_regulator_context_specific=0.8, edge_context_flip=0.2,
          edge_context_sdlog=0.8)),
    ("disjoint_programs", "Disjoint programs",
     "Every gene in at most one program and no correlated pairs: the easiest case for "
     "separating programs. Programs are smaller (60-120 genes), so that 15 disjoint programs "
     "still leave genes outside all programs for the regulators and nulls.",
     dict(memberships_p=1.0, partner_pairs=0, program_size=(60, 120))),
    ("no_pairs", "Overlap but no correlated pairs",
     "Genes still shared between programs at random, but no pair made similar on purpose: all "
     "programs nearly orthogonal.",
     dict(partner_pairs=0)),
    ("very_similar_pairs", "Very similar pairs",
     "Seven pairs that share most of their genes, with the copied loadings kept close (same sign, "
     "little size noise): two pairs end up closer than 30 degrees (|cos| > 0.866), beyond what a "
     "method that keeps programs at least 30 degrees apart can separate.",
     dict(partner_shared=(0.6, 1.0), shared_sign_agreement=1.0, shared_magnitude_sdlog=0.1)),
    ("sparse_effects", "Sparse effects",
     "Few members with an edge, more nulls and regulators on one program each: most "
     "perturbations move nothing, the rest one program.",
     dict(p_member_edge=0.3, n_null_perts=80, regulator_programs=1.0)),
    ("dense_regulators", "Dense regulators",
     "Twice as many regulators, each on about five programs: effects that mix many programs.",
     dict(n_regulator_perts=160, regulator_programs=5.0)),
    ("weak_knockdown", "Weak knockdown",
     "Knockdown efficiency around 0.5 instead of 0.8 and a fifth of the cells escaping: smaller "
     "effects, the same structure.",
     dict(efficiency_beta=(4.0, 4.0), p_escape=0.2)),
    ("large_screen", "A larger screen",
     "5,000 genes, 30 programs and 1,000 perturbations; program sizes and the other settings as "
     "in the defaults.",
     dict(n_genes=5000, n_programs=30, n_member_perts=600, n_regulator_perts=300, n_null_perts=100,
          partner_pairs=12)),
]

COLS = [
    ("max \\|cos\\|", lambda d: f"{d['network']['max_abs_cos']:.2f}"),
    ("pairs \\|cos\\| > 0.5", lambda d: str(d['network']['pairs_abs_cos_above_0.5'])),
    ("genes in a program", lambda d: f"{d['network']['genes_in_a_program']:,}"),
    ("programs on per context", lambda d: f"{np.mean(d['contexts']['programs_on_per_context']):.1f}"),
    ("pairs moving no gene", lambda d: f"{d['effects']['pairs_moving_no_gene']:.0%}"),
    ("pairs moving ≥ 50 genes", lambda d: f"{d['effects']['pairs_moving_at_least_50_genes']:.0%}"),
    ("members: same programs in two contexts", lambda d: _pct(d['effects']['members']['context_pairs_same_programs'])),
    ("members: opposite direction", lambda d: _pct(d['effects']['members']['context_pairs_opposite'])),
    ("regulators: same programs in two contexts", lambda d: _pct(d['effects']['regulators']['context_pairs_same_programs'])),
]


def _pct(x):
    return "–" if x is None else f"{x:.0%}"


def _setarg(k, v):
    v = json.dumps(list(v) if isinstance(v, tuple) else v, separators=(",", ":"))
    return f"{k}={v}" if not any(ch in v for ch in "[]\"") else f"'{k}={v}'"


def main():
    EXAMPLES.mkdir(parents=True, exist_ok=True)
    results = []
    for name, title, why, over in RECIPES:
        d = describe(Simulator(**over))
        results.append((name, title, why, over, d))
        (EXAMPLES / f"{name}.json").write_text(json.dumps(
            {k: list(v) if isinstance(v, tuple) else v for k, v in over.items()}, indent=2) + "\n")
        print(name, "done", flush=True)

    out = [(ROOT / "scripts" / "recipes_intro.md").read_text().rstrip() + "\n"]
    out.append("## All recipes at a glance\n")
    out.append("Measured on the ground truth with `capsim describe` (seed 0); the definitions are on the "
               "[Diagnostics](diagnostics.md) page.\n")
    out.append("| recipe | " + " | ".join(c for c, _ in COLS) + " |")
    out.append("|---|" + "---|" * len(COLS))
    for name, title, _, _, d in results:
        out.append(f"| [{title}](#{name.replace('_', '-')}) | " + " | ".join(f(d) for _, f in COLS) + " |")
    out.append("")
    for name, title, why, over, d in results:
        out.append(f"({name.replace('_', '-')})=\n## {title}\n")
        out.append(why + "\n")
        if over:
            out.append("Changes to the defaults:\n")
            out.append("| setting | default | here |\n|---|---|---|")
            from capsim import SimConfig
            dflt = SimConfig().to_dict()
            for k, v in over.items():
                out.append(f"| `{k}` | `{_fmt(dflt[k])}` | `{_fmt(v)}` |")
            out.append("")
        cmd = "capsim simulate out/" + name + (" --config examples/" + name + ".json" if over else "")
        args = " ".join(_setarg(k, v) for k, v in over.items())
        out.append("```bash\n" + cmd + "\n# or, the same:\n" +
                   ("capsim simulate out/" + name + (" --set " + args if args else "")) + "\n```\n")
        out.append("```text\n" + summary(d) + "\n```\n")
    (DOCS / "recipes.md").write_text("\n".join(out))
    print("written", DOCS / "recipes.md")


def _fmt(v):
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(_fmt(x) for x in v) + "]"
    return f"{v:g}" if isinstance(v, float) else str(v)


if __name__ == "__main__":
    main()

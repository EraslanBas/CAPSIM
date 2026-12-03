# Diagnostics

`capsim describe` (or `capsim.diagnostics.describe(sim)` in Python) measures a configuration's
properties from its ground truth, without simulating cells, in a few seconds for the default size.
Use it to check that a setting gives what you want before running `capsim simulate`.

```bash
capsim describe --set p_member_context_specific=0.8          # readable summary
capsim describe --config my.json --json > properties.json     # every number, as JSON
capsim describe --no-effects                                  # skip the effects (instant)
```

```python
from capsim import Simulator
from capsim.diagnostics import describe, summary, program_similarity

sim = Simulator(partner_pairs=3)
d = describe(sim)                   # nested dict, below
print(summary(d))
cos, jac = program_similarity(sim.W)   # [programs, programs] each
```

Two thresholds are used throughout: a **program moves** when $|z_k| > 0.05$ ($z$ is the true
program change, on the softplus scale), and a **gene moves** when its true $|\text{logFC}| > \ln 1.2$
(a 1.2-fold change), the knocked-down gene itself not counted.

## `network`: the programs

| key | meaning |
|---|---|
| `genes_in_a_program` | genes with a non-zero loading in some program |
| `genes_per_membership_count` | number of genes in exactly 1, 2, 3, … programs |
| `program_size` | min, median and max genes per program |
| `shared_share_per_program` | share of a program's genes that are also in another program (min, median, max) |
| `max_abs_cos`, `min_angle_deg` | the largest $|\cos|$ between two programs' loading vectors, and the angle it means |
| `pairs_abs_cos_above_0.5` | pairs of programs with $|\cos| > 0.5$ (closer than 60°) |
| `max_jaccard` | the largest Jaccard similarity $|A\cap B|/|A\cup B|$ of two programs' gene sets |
| `most_similar_pairs` | the 8 most similar pairs, with $|\cos|$ and Jaccard |
| `loadings_positive` | share of the non-zero loadings that are positive |
| `program_w_scale`, `program_v_scale` | min and max of the programs' scales on their loadings and edges (1 when off) |

$|\cos|$ is uncentred and in absolute value (a program and its negative are the same program). On
true loadings it equals $|\cos|$ over the union of the two programs' genes, because a gene outside a
program has a loading of exactly 0.

## `perturbations`

| key | meaning |
|---|---|
| `members`, `regulators`, `nulls` | number of each kind |
| `members_with_an_edge` | members whose knockdown moves a program (in some context) |
| `programs_per_regulator` | mean and max programs a regulator has an edge into |
| `edges`, `edges_negative` | number of edges, and the share that lower their program |
| `cells_per_pair` | mean, median, min and max cells per (perturbation, context) pair |

## `contexts`

| key | meaning |
|---|---|
| `programs_on_per_context` | programs on in each context |
| `programs_on_everywhere` | programs on in every context |
| `contexts_on_per_program` | in how many contexts each program is on |
| `gate_on_median`, `gate_off_median` | how strongly an on / off program responds (the slope $\sigma(m)$) |
| `edges_in_some_contexts_only` | share of edges that are absent in some context (rewiring) |
| `edge_factor_abs` | median, 5th and 95th percentile of an edge's factor per context, in absolute value |
| `edge_context_reversed` | share of (edge, context) with the edge's sign reversed |
| `activity_sd_per_context` | s.d. of the cell-to-cell activity noise in each context |
| `genes_with_context_baseline` | genes whose baseline differs between contexts |
| `context_baseline_offset_sd` | s.d. of those genes' offsets |

## `effects`: what the perturbations do

From the true logFC and $z$ of every pair, computed on a separate reference sample (so measuring
never changes the simulated cells).

| key | meaning |
|---|---|
| `pairs_moving_no_gene` | share of (perturbation, context) pairs that move no gene |
| `pairs_moving_at_least_10_genes`, `…_50_genes` | share that move at least 10 / 50 genes |
| `genes_moved_by_some_pair` | genes moved by at least one pair |
| `members.pairs_moving_no_program` | share of (member, context) where the knockdown moves no program |
| `members.context_pairs_same_programs` | over every two contexts where the member moves something in at least one: share where it moves exactly the same programs in both. **The main measure of context specificity**: 1 = the same block everywhere |
| `members.context_pairs_cos_median` | median cosine of the member's $z$ between two contexts (where both are non-negligible) |
| `members.context_pairs_opposite` | share of those with a negative cosine: the effect reverses |
| `regulators.…` | the same for regulators |

# Recipes: settings for the properties you want

A simulation is a set of [settings](settings.md); this page is about choosing them. Start from the
defaults, change the few settings that control the property you care about, and check the result
with `capsim describe` **before** simulating any cell: it measures the properties from the ground
truth in a few seconds.

```bash
capsim describe                                   # the defaults
capsim describe --set off=-1.5 p_on=0.8           # a variant
capsim describe --config examples/gating_only.json --json > props.json
```

## Which settings control which property

| property | settings | direction |
|---|---|---|
| **How context-specific the effects are** | `off`, `p_on`, `n_always_on`, `min_contexts_on` | lower `off` and `p_on`: programs switch off in more contexts and respond less there |
| | `p_member_context_specific`, `p_regulator_context_specific` | higher: more edges exist in some contexts only (rewiring) |
| | `edge_context_sdlog`, `edge_context_flip` | higher: an edge's strength varies more between contexts, and reverses more often |
| **How much programs overlap** | `memberships_p`, `memberships_max` | lower `memberships_p`: more genes in two or more programs (1 = disjoint programs) |
| **How similar some programs are** | `partner_pairs`, `partner_shared`, `partner_shared_even` | more pairs, and a higher `partner_shared`, give more and closer correlated programs |
| **How many genes a program moves** | `program_size`, `w_median`, `w_positive` | bigger programs and loadings: each moved program changes more genes, more strongly |
| **How many perturbations have an effect** | `p_member_edge`, `n_null_perts`, `n_regulator_perts` | fewer member edges and more nulls: more perturbations with no effect |
| **How many programs a perturbation moves** | `regulator_programs`, `memberships_p` | more programs per regulator; a member moves each program it is in |
| **How strong the effects are** | `v_member_median`, `v_regulator_median`, `efficiency_beta`, `p_escape` | larger edges and better knockdown: larger program shifts |
| **How much effect sizes differ between programs** | `program_w_scale_sdlog`, `program_v_scale_sdlog` | higher: each program gets its own scale on its loadings (all its effects, and its variation in controls) or on its incoming edges (only the perturbation effects) |
| **How noisy the data are** | `cells_median` / `cells_source`, `n_control_cells`, `nb_size_median`, `size_factor_sdlog` | fewer cells or a lower NB size (more overdispersion): noisier logFC |

The sampling settings in the last row do not change the network or the true effects, so
`capsim describe` reports (nearly) the same properties for them: their effect shows in the
simulated cells and in the logFC you compute from them.

:::{admonition} Changing one property at a time
:class: tip
The ground truth is drawn in a fixed order: the programs first, then the contexts, the
perturbations and their edges, the edge factors, the knockdown and the cells. Changing a setting
that is not about the programs therefore keeps the programs ($W$) exactly, which makes the
variants of one data set directly comparable; it can change the later draws (for example, which
programs a regulator acts on). The sampling settings (`n_control_cells`, `cells_median`, ...)
keep the whole network and the true effects. To compare variants, keep the `seed` and change
as little as possible.
:::

## All recipes at a glance

Measured on the ground truth with `capsim describe` (seed 0); the definitions are on the [Diagnostics](diagnostics.md) page.

| recipe | max \|cos\| | pairs \|cos\| > 0.5 | genes in a program | programs on per context | pairs moving no gene | pairs moving ≥ 50 genes | members: same programs in two contexts | members: opposite direction | regulators: same programs in two contexts |
|---|---|---|---|---|---|---|---|---|---|
| [The defaults](#default) | 0.83 | 4 | 1,445 | 8.0 | 51% | 37% | 22% | 20% | 17% |
| [No context dependence](#context-invariant) | 0.83 | 4 | 1,445 | 15.0 | 19% | 74% | 99% | 0% | 98% |
| [Gating only](#gating-only) | 0.83 | 4 | 1,445 | 8.0 | 41% | 48% | 31% | 0% | 19% |
| [Mild context dependence](#mild-context) | 0.83 | 4 | 1,445 | 10.4 | 28% | 57% | 82% | 17% | 51% |
| [Strong rewiring](#strong-rewiring) | 0.83 | 4 | 1,445 | 8.0 | 58% | 31% | 19% | 36% | 12% |
| [Disjoint programs](#disjoint-programs) | 0.00 | 0 | 1,340 | 9.0 | 58% | 28% | 33% | 15% | 21% |
| [Overlap but no correlated pairs](#no-pairs) | 0.03 | 0 | 1,702 | 7.8 | 55% | 33% | 29% | 22% | 21% |
| [Very similar pairs](#very-similar-pairs) | 0.89 | 7 | 1,267 | 8.4 | 45% | 46% | 23% | 21% | 20% |
| [Sparse effects](#sparse-effects) | 0.83 | 4 | 1,445 | 8.0 | 80% | 14% | 26% | 18% | 41% |
| [Dense regulators](#dense-regulators) | 0.83 | 4 | 1,445 | 8.0 | 38% | 52% | 24% | 19% | 5% |
| [Weak knockdown](#weak-knockdown) | 0.83 | 4 | 1,445 | 8.0 | 61% | 20% | 20% | 19% | 15% |
| [A larger screen](#large-screen) | 0.85 | 6 | 3,112 | 17.0 | 51% | 39% | 28% | 18% | 18% |

(default)=
## The defaults

The example data set of the documentation: strongly context-specific effects, overlapping programs and seven correlated pairs, the closest 34 degrees apart.

```bash
capsim simulate out/default
# or, the same:
capsim simulate out/default
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (203 with an edge), 80 regulators (2.4 programs each), 20 nulls; cells per pair mean 535
contexts: programs on per context [7, 9, 8, 9, 7], on everywhere 1; edges in some contexts only 40%, reversed per context 9%
effects: pairs moving no gene 51%, >= 10 genes 47%, >= 50 genes 37%
  members: no program moved in 50% of (perturbation, context); same programs in two contexts 22%; opposite direction 20%
  regulators: no program moved in 21% of (perturbation, context); same programs in two contexts 17%; opposite direction 14%
```

(context-invariant)=
## No context dependence

Every program on everywhere and every edge the same in every context: the contexts differ only by noise. A baseline for methods that model context.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `p_on` | `0.5` | `1` |
| `edge_context_sdlog` | `0.5` | `0` |
| `edge_context_flip` | `0.1` | `0` |
| `p_member_context_specific` | `0.5` | `0` |
| `p_regulator_context_specific` | `0.3` | `0` |

```bash
capsim simulate out/context_invariant --config examples/context_invariant.json
# or, the same:
capsim simulate out/context_invariant --set p_on=1.0 edge_context_sdlog=0.0 edge_context_flip=0.0 p_member_context_specific=0.0 p_regulator_context_specific=0.0
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (196 with an edge), 80 regulators (2.6 programs each), 20 nulls; cells per pair mean 528
contexts: programs on per context [15, 15, 15, 15, 15], on everywhere 15; edges in some contexts only 0%, reversed per context 0%
effects: pairs moving no gene 19%, >= 10 genes 80%, >= 50 genes 74%
  members: no program moved in 18% of (perturbation, context); same programs in two contexts 99%; opposite direction 0%
  regulators: no program moved in 0% of (perturbation, context); same programs in two contexts 98%; opposite direction 0%
```

(gating-only)=
## Gating only

Programs switch on and off between contexts, but the edges are the same everywhere: a perturbation's effect changes only in size, never in direction or target.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `edge_context_sdlog` | `0.5` | `0` |
| `edge_context_flip` | `0.1` | `0` |
| `p_member_context_specific` | `0.5` | `0` |
| `p_regulator_context_specific` | `0.3` | `0` |

```bash
capsim simulate out/gating_only --config examples/gating_only.json
# or, the same:
capsim simulate out/gating_only --set edge_context_sdlog=0.0 edge_context_flip=0.0 p_member_context_specific=0.0 p_regulator_context_specific=0.0
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (203 with an edge), 80 regulators (2.7 programs each), 20 nulls; cells per pair mean 528
contexts: programs on per context [7, 9, 8, 9, 7], on everywhere 1; edges in some contexts only 0%, reversed per context 0%
effects: pairs moving no gene 41%, >= 10 genes 57%, >= 50 genes 48%
  members: no program moved in 40% of (perturbation, context); same programs in two contexts 31%; opposite direction 0%
  regulators: no program moved in 14% of (perturbation, context); same programs in two contexts 19%; opposite direction 0%
```

(mild-context)=
## Mild context dependence

Weaker gating (an off program still responds at about a fifth of full strength), most programs on, fewer context-specific edges: contexts look alike, with differences in strength.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `off` | `-3` | `-1.5` |
| `p_on` | `0.5` | `0.6` |
| `n_always_on` | `1` | `3` |
| `min_contexts_on` | `2` | `0` |
| `p_member_context_specific` | `0.5` | `0` |

```bash
capsim simulate out/mild_context --config examples/mild_context.json
# or, the same:
capsim simulate out/mild_context --set off=-1.5 p_on=0.6 n_always_on=3 min_contexts_on=0 p_member_context_specific=0.0
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (203 with an edge), 80 regulators (2.4 programs each), 20 nulls; cells per pair mean 530
contexts: programs on per context [11, 10, 11, 10, 10], on everywhere 5; edges in some contexts only 9%, reversed per context 9%
effects: pairs moving no gene 28%, >= 10 genes 68%, >= 50 genes 57%
  members: no program moved in 18% of (perturbation, context); same programs in two contexts 82%; opposite direction 17%
  regulators: no program moved in 3% of (perturbation, context); same programs in two contexts 51%; opposite direction 19%
```

(strong-rewiring)=
## Strong rewiring

Most edges exist in some contexts only and more of them reverse: the same perturbation reaches different programs, or none, in different contexts.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `p_member_context_specific` | `0.5` | `0.8` |
| `p_regulator_context_specific` | `0.3` | `0.8` |
| `edge_context_flip` | `0.1` | `0.2` |
| `edge_context_sdlog` | `0.5` | `0.8` |

```bash
capsim simulate out/strong_rewiring --config examples/strong_rewiring.json
# or, the same:
capsim simulate out/strong_rewiring --set p_member_context_specific=0.8 p_regulator_context_specific=0.8 edge_context_flip=0.2 edge_context_sdlog=0.8
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (203 with an edge), 80 regulators (2.5 programs each), 20 nulls; cells per pair mean 552
contexts: programs on per context [7, 9, 8, 9, 7], on everywhere 1; edges in some contexts only 81%, reversed per context 19%
effects: pairs moving no gene 58%, >= 10 genes 40%, >= 50 genes 31%
  members: no program moved in 56% of (perturbation, context); same programs in two contexts 19%; opposite direction 36%
  regulators: no program moved in 30% of (perturbation, context); same programs in two contexts 12%; opposite direction 35%
```

(disjoint-programs)=
## Disjoint programs

Every gene in at most one program and no correlated pairs: the easiest case for separating programs. Programs are smaller (60-120 genes), so that 15 disjoint programs still leave genes outside all programs for the regulators and nulls.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `memberships_p` | `0.82` | `1` |
| `partner_pairs` | `7` | `0` |
| `program_size` | `[80, 200]` | `[60, 120]` |

```bash
capsim simulate out/disjoint_programs --config examples/disjoint_programs.json
# or, the same:
capsim simulate out/disjoint_programs --set memberships_p=1.0 partner_pairs=0 'program_size=[60,120]'
```

```text
programs: 1,340 genes in a program; sizes 61-119; genes per number of programs {1: 1340}
similarity: max |cos| 0.00 (90 deg), 0 pairs with |cos| > 0.5, max Jaccard 0.00
perturbations: 240 members (184 with an edge), 80 regulators (2.8 programs each), 20 nulls; cells per pair mean 537
contexts: programs on per context [10, 10, 7, 9, 9], on everywhere 2; edges in some contexts only 44%, reversed per context 10%
effects: pairs moving no gene 58%, >= 10 genes 40%, >= 50 genes 28%
  members: no program moved in 63% of (perturbation, context); same programs in two contexts 33%; opposite direction 15%
  regulators: no program moved in 13% of (perturbation, context); same programs in two contexts 21%; opposite direction 18%
```

(no-pairs)=
## Overlap but no correlated pairs

Genes still shared between programs at random, but no pair made similar on purpose: all programs nearly orthogonal.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `partner_pairs` | `7` | `0` |

```bash
capsim simulate out/no_pairs --config examples/no_pairs.json
# or, the same:
capsim simulate out/no_pairs --set partner_pairs=0
```

```text
programs: 1,702 genes in a program; sizes 81-197; genes per number of programs {1: 1394, 2: 254, 3: 39, 4: 14, 5: 1}
similarity: max |cos| 0.03 (88 deg), 0 pairs with |cos| > 0.5, max Jaccard 0.04
perturbations: 240 members (188 with an edge), 80 regulators (2.5 programs each), 20 nulls; cells per pair mean 548
contexts: programs on per context [8, 6, 11, 7, 7], on everywhere 1; edges in some contexts only 37%, reversed per context 10%
effects: pairs moving no gene 55%, >= 10 genes 42%, >= 50 genes 33%
  members: no program moved in 56% of (perturbation, context); same programs in two contexts 29%; opposite direction 22%
  regulators: no program moved in 19% of (perturbation, context); same programs in two contexts 21%; opposite direction 19%
```

(very-similar-pairs)=
## Very similar pairs

Seven pairs that share most of their genes, with the copied loadings kept close (same sign, little size noise): two pairs end up closer than 30 degrees (|cos| > 0.866), beyond what a method that keeps programs at least 30 degrees apart can separate.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `partner_shared` | `[0.05, 0.95]` | `[0.6, 1]` |
| `shared_sign_agreement` | `0.95` | `1` |
| `shared_magnitude_sdlog` | `0.3` | `0.1` |

```bash
capsim simulate out/very_similar_pairs --config examples/very_similar_pairs.json
# or, the same:
capsim simulate out/very_similar_pairs --set 'partner_shared=[0.6,1.0]' shared_sign_agreement=1.0 shared_magnitude_sdlog=0.1
```

```text
programs: 1,267 genes in a program; sizes 81-235; genes per number of programs {1: 429, 2: 764, 3: 31, 4: 37, 5: 4, 6: 1, 7: 1}
similarity: max |cos| 0.89 (27 deg), 7 pairs with |cos| > 0.5, max Jaccard 0.84
perturbations: 240 members (186 with an edge), 80 regulators (2.5 programs each), 20 nulls; cells per pair mean 551
contexts: programs on per context [8, 10, 9, 7, 8], on everywhere 1; edges in some contexts only 38%, reversed per context 9%
effects: pairs moving no gene 45%, >= 10 genes 53%, >= 50 genes 46%
  members: no program moved in 46% of (perturbation, context); same programs in two contexts 23%; opposite direction 21%
  regulators: no program moved in 16% of (perturbation, context); same programs in two contexts 20%; opposite direction 16%
```

(sparse-effects)=
## Sparse effects

Few members with an edge, more nulls and regulators on one program each: most perturbations move nothing, the rest one program.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `p_member_edge` | `0.8` | `0.3` |
| `n_null_perts` | `20` | `80` |
| `regulator_programs` | `2.5` | `1` |

```bash
capsim simulate out/sparse_effects --config examples/sparse_effects.json
# or, the same:
capsim simulate out/sparse_effects --set p_member_edge=0.3 n_null_perts=80 regulator_programs=1.0
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (69 with an edge), 80 regulators (1.0 programs each), 80 nulls; cells per pair mean 540
contexts: programs on per context [7, 9, 8, 9, 7], on everywhere 1; edges in some contexts only 38%, reversed per context 8%
effects: pairs moving no gene 80%, >= 10 genes 19%, >= 50 genes 14%
  members: no program moved in 83% of (perturbation, context); same programs in two contexts 26%; opposite direction 18%
  regulators: no program moved in 40% of (perturbation, context); same programs in two contexts 41%; opposite direction 11%
```

(dense-regulators)=
## Dense regulators

Twice as many regulators, each on about five programs: effects that mix many programs.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `n_regulator_perts` | `80` | `160` |
| `regulator_programs` | `2.5` | `5` |

```bash
capsim simulate out/dense_regulators --config examples/dense_regulators.json
# or, the same:
capsim simulate out/dense_regulators --set n_regulator_perts=160 regulator_programs=5.0
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (201 with an edge), 160 regulators (5.2 programs each), 20 nulls; cells per pair mean 549
contexts: programs on per context [7, 9, 8, 9, 7], on everywhere 1; edges in some contexts only 34%, reversed per context 10%
effects: pairs moving no gene 38%, >= 10 genes 60%, >= 50 genes 52%
  members: no program moved in 49% of (perturbation, context); same programs in two contexts 24%; opposite direction 19%
  regulators: no program moved in 4% of (perturbation, context); same programs in two contexts 5%; opposite direction 15%
```

(weak-knockdown)=
## Weak knockdown

Knockdown efficiency around 0.5 instead of 0.8 and a fifth of the cells escaping: smaller effects, the same structure.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `efficiency_beta` | `[8, 2]` | `[4, 4]` |
| `p_escape` | `0.05` | `0.2` |

```bash
capsim simulate out/weak_knockdown --config examples/weak_knockdown.json
# or, the same:
capsim simulate out/weak_knockdown --set 'efficiency_beta=[4.0,4.0]' p_escape=0.2
```

```text
programs: 1,445 genes in a program; sizes 81-210; genes per number of programs {1: 814, 2: 547, 3: 51, 4: 26, 5: 5, 6: 1, 7: 1}
similarity: max |cos| 0.83 (34 deg), 4 pairs with |cos| > 0.5, max Jaccard 0.82
perturbations: 240 members (203 with an edge), 80 regulators (2.4 programs each), 20 nulls; cells per pair mean 535
contexts: programs on per context [7, 9, 8, 9, 7], on everywhere 1; edges in some contexts only 40%, reversed per context 9%
effects: pairs moving no gene 61%, >= 10 genes 35%, >= 50 genes 20%
  members: no program moved in 56% of (perturbation, context); same programs in two contexts 20%; opposite direction 19%
  regulators: no program moved in 27% of (perturbation, context); same programs in two contexts 15%; opposite direction 14%
```

(large-screen)=
## A larger screen

5,000 genes, 30 programs and 1,000 perturbations; program sizes and the other settings as in the defaults.

Changes to the defaults:

| setting | default | here |
|---|---|---|
| `n_genes` | `2000` | `5000` |
| `n_programs` | `15` | `30` |
| `n_member_perts` | `240` | `600` |
| `n_regulator_perts` | `80` | `300` |
| `n_null_perts` | `20` | `100` |
| `partner_pairs` | `7` | `12` |

```bash
capsim simulate out/large_screen --config examples/large_screen.json
# or, the same:
capsim simulate out/large_screen --set n_genes=5000 n_programs=30 n_member_perts=600 n_regulator_perts=300 n_null_perts=100 partner_pairs=12
```

```text
programs: 3,112 genes in a program; sizes 80-222; genes per number of programs {1: 1957, 2: 988, 3: 128, 4: 25, 5: 9, 6: 5}
similarity: max |cos| 0.85 (31 deg), 6 pairs with |cos| > 0.5, max Jaccard 0.87
perturbations: 600 members (477 with an edge), 300 regulators (2.5 programs each), 100 nulls; cells per pair mean 531
contexts: programs on per context [22, 16, 20, 12, 15], on everywhere 2; edges in some contexts only 40%, reversed per context 10%
effects: pairs moving no gene 51%, >= 10 genes 47%, >= 50 genes 39%
  members: no program moved in 51% of (perturbation, context); same programs in two contexts 28%; opposite direction 18%
  regulators: no program moved in 21% of (perturbation, context); same programs in two contexts 18%; opposite direction 18%
```

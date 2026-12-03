# Settings

Every field of `SimConfig`, with its default. Set them in Python (`Simulator(n_genes=1000)` or `SimConfig(...)`), in a JSON file (`capsim simulate out --config my.json`) or one by one (`--set n_genes=1000`). `capsim defaults` prints them all as JSON. Which settings to change for which property is on the [Recipes](recipes.md) page.

## Size

How big the screen is.

| setting | default | meaning |
|---|---|---|
| `n_genes` | `2000` | genes |
| `n_programs` | `15` | programs |
| `n_contexts` | `5` | contexts |
| `context_names` | `[]` | context names (empty: `ctx1`, `ctx2`, …) |
| `seed` | `0` | random seed; the same settings and seed give the same data |

## Programs: loadings W

Which genes each program contains, and with which loadings. The same in every context.

| setting | default | meaning |
|---|---|---|
| `program_size` | `[80, 200]` | genes per program, uniform in this range |
| `memberships_p` | `0.82` | programs per program gene: geometric, P(k) ∝ p (1 − p)^(k − 1); 1 = disjoint programs |
| `memberships_max` | `7` | at most this many programs per gene |
| `w_positive` | `0.7` | probability that a gene's main sign is positive |
| `w_median` | `0.6` | median loading size (log-normal), divided by √k for a gene in k programs |
| `w_sdlog` | `0.5` | s.d. of the log loading size |
| `w_max` | `1.5` | cap on the loading size |
| `shared_sign_agreement` | `0.95` | a gene keeps its main sign in each of its programs with this probability |
| `shared_magnitude_sdlog` | `0.3` | a loading copied into a partner program: the original size times LogNormal(0, this) |
| `program_w_scale_sdlog` | `0` | per-program scale of the loadings: each program's loadings times its own LogNormal(0, this), after the cap (0: all programs on one scale). Scales every effect through the program and its variation in controls |

## Correlated program pairs

Pairs of programs made similar on purpose, to different degrees.

| setting | default | meaning |
|---|---|---|
| `partner_pairs` | `7` | number of disjoint pairs of correlated programs (0: none; at most n_programs / 2) |
| `partner_affinity` | `[0.3, 0.9]` | range of the probability that a paired program's gene, if it gets a second program, gets the partner |
| `partner_shared` | `[0.05, 0.95]` | range of the share f of the smaller program's genes copied into its partner; sets how similar the pair is |
| `partner_shared_even` | `true` | true: the pairs' f evenly spaced over that range; false: uniform at random |
| `partner_by_size` | `true` | true: pair programs of similar size, so a large f can make a pair very similar |

## Perturbations and edges V

Which genes are knocked down, and which programs each knockdown moves.

| setting | default | meaning |
|---|---|---|
| `n_member_perts` | `240` | perturbed program genes (members) |
| `p_member_edge` | `0.8` | share of members with an edge into each of their programs (sign opposite to the loading) |
| `v_member_median` | `0.8` | median size of a member edge (log-normal) |
| `n_regulator_perts` | `80` | perturbed genes outside all programs (regulators) |
| `regulator_programs` | `2.5` | mean number of programs per regulator: 1 + Poisson(mean − 1) |
| `p_regulator_down` | `0.6` | share of regulator edges that lower their program |
| `v_regulator_median` | `0.7` | median size of a regulator edge (log-normal) |
| `v_sdlog` | `0.5` | s.d. of the log edge size |
| `v_max` | `2` | cap on the edge size |
| `program_v_scale_sdlog` | `0` | per-program scale of the edges: the edges into each program times its own LogNormal(0, this), after the cap (0: none). Scales how strongly perturbations move the program; controls unchanged |
| `n_null_perts` | `20` | perturbed genes with no edge (nulls): only their own transcript changes |

## Contexts: program activity

How active each program is in each context.

| setting | default | meaning |
|---|---|---|
| `on` | `1.5` | mean activity of a program that is on (gate σ(on)) |
| `off` | `-3` | mean activity of a program that is off (gate σ(off)); lower = an off program responds less |
| `p_on` | `0.5` | probability that a program is on in a context |
| `n_always_on` | `1` | programs on in every context |
| `min_contexts_on` | `2` | every program is on in at least this many contexts (0: no minimum) |
| `context_jitter` | `0.2` | s.d. of the jitter added to each context's mean activities |
| `activity_sd` | `0.5` | s.d. of the cell-to-cell activity noise: one value, or a list with one per context (how heterogeneous each context's cells are) |
| `activity_corr` | `0.3` | correlation of that noise between programs (from two shared factors) |
| `activity_noise` | `gaussian` | its shape: `gaussian` or `laplace` |

## Contexts: baseline expression

Whether genes have a different baseline in each context. Off by default; the offsets cancel from every true effect.

| setting | default | meaning |
|---|---|---|
| `context_baseline_share` | `0` | share of genes whose baseline differs between contexts (0: the same baseline everywhere) |
| `context_baseline_sd` | `0.5` | s.d. of those offsets; a gene's offsets are centred over the contexts |
| `context_baseline_genes` | `all` | which genes can get an offset: `all` or `no_program` |

## Contexts: edges

How each perturbation's edges change between contexts.

| setting | default | meaning |
|---|---|---|
| `p_member_context_specific` | `0.5` | share of member edges present in some contexts only (each context with probability 1/2, at least one, not all) |
| `p_regulator_context_specific` | `0.3` | the same for regulator edges |
| `edge_context_sdlog` | `0.5` | each edge's strength per context is multiplied by LogNormal(0, this) |
| `edge_context_flip` | `0.1` | probability that an edge's sign is reversed in a context |
| `feedback_gain` | `0.3` | largest gain of the feedback through members with edges (0: no feedback) |
| `cascade_steps` | `3` | terms of the program shift: the direct edge and the feedback steps after it |

## Knockdown

How strongly each cell is knocked down.

| setting | default | meaning |
|---|---|---|
| `efficiency_beta` | `[8, 2]` | Beta(α, β) of each perturbation's mean knockdown efficiency |
| `efficiency_concentration` | `10` | concentration of the per-cell efficiency around that mean |
| `p_escape` | `0.05` | share of cells with no knockdown at all |

## Cells and counts

How many cells, and how counts are drawn.

| setting | default | meaning |
|---|---|---|
| `n_control_cells` | `20000` | control cells per context |
| `cells_median` | `450` | median cells per (perturbation, context) pair (log-normal) |
| `cells_sdlog` | `0.6` | s.d. of the log number of cells per pair |
| `cells_range` | `[15, 3000]` | cells per pair clipped to this range |
| `cells_source` | `none` | a `.npy` of cells-per-pair counts to draw from instead (e.g. a real screen's) |
| `baseline_mean` | `-1` | mean of the genes' baseline log expression |
| `baseline_sd` | `1.5` | s.d. of the baseline log expression |
| `baseline_max` | `3` | cap on the baseline log expression |
| `size_factor_sdlog` | `0.3` | s.d. of the cells' log size factors |
| `nb_size_median` | `4` | median negative-binomial size (dispersion) per gene |
| `nb_size_sdlog` | `0.7` | s.d. of the log negative-binomial size |
| `target_sum` | `10000` | normalisation total for `X` = log1p(counts / total · target_sum) |

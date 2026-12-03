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

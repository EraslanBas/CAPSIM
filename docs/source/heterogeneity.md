# Control-cell heterogeneity

How different the control cells of a context are from each other is set by `activity_sd`, the
s.d. of the cell-to-cell noise on the program activities ($\sigma_{a,c}$ in [the model](model.md)).
It takes one value for every context, or one value per context. Here, five contexts with
`activity_sd` from 0.1 to 1.5:

```python
from capsim import Simulator

sim = Simulator(activity_sd=[0.1, 0.3, 0.5, 1.0, 1.5],
                context_names=["sd 0.1", "sd 0.3", "sd 0.5", "sd 1", "sd 1.5"],
                n_control_cells=3000, cells_median=20, cells_sdlog=0.3, cells_range=(10, 40))
```

Everything else is the default. The only other change is fewer cells: 3,000 controls and 10–40
cells per perturbation in each context, so that the UMAPs stay readable. The contexts still differ
in which programs are on (7–9 of the 15 per context), so they separate in a joint embedding.
Program 6 is on in all of them, so its score can be compared across the contexts. The figures are
made by `scripts/make_heterogeneity.py`, which also needs scanpy and matplotlib.

## The controls

![Controls](img/heterogeneity_controls.png)

*Left and middle: UMAP of the controls of all five contexts together (`sc.pp.pca` with 30 PCs,
`sc.pp.neighbors`, `sc.tl.umap`), coloured by context and by the score on program 6. The score is
computed as scanpy scores a gene set (`sc.tl.score_genes`) on the program's positively loaded genes.
Right: the controls' spread in each context. The bars show the mean distance to the context's
centroid in the 30 PCs, and the line shows the s.d. of the score on program 6.*

| `activity_sd` | 0.1 | 0.3 | 0.5 | 1.0 | 1.5 |
|---|---|---|---|---|---|
| mean distance to the centroid (30 PCs) | 7.0 | 7.7 | 8.7 | 13.5 | 17.3 |
| s.d. of the score on program 6 | 0.12 | 0.15 | 0.24 | 0.34 | 0.42 |

At `activity_sd` 0.1 the spread is almost entirely the counting noise: the controls of that context
differ by little more than their negative-binomial draws. Above about 0.5 the program activities
dominate, and the spread grows about linearly with `activity_sd`. UMAP rescales each cluster,
so the clusters' sizes on the left hardly change. The spread shows up instead in the score gradient
in the middle, which runs across the whole cluster at 1.0 and 1.5 but is flat at 0.1 and 0.3.

## Controls and perturbed cells, one context at a time

![Contexts](img/heterogeneity_contexts.png)

*One UMAP per context, computed on that context's cells alone: the controls and the cells of all
340 perturbations. Top: by kind (grey: control, blue: member, orange: regulator, green: null).
Bottom: the score on program 6.*

With little heterogeneity, the strongest perturbations leave the control cloud and form their own
small clusters (the streaks at the edges at `activity_sd` 0.1 and 0.3). With more heterogeneity,
the same shifts lie within the controls' own spread and every perturbation is mixed into one cloud.

`activity_sd` changes the true effects as well as the noise: the truth $z$ and the true logFC are
averages over the control activities, and through the softplus a wider spread of activities changes
that average. To vary the heterogeneity without touching the programs' mean activities, change only
`activity_sd`. `activity_corr` sets how correlated the noise is between programs, and
`activity_noise` sets its shape (`gaussian` or `laplace`).

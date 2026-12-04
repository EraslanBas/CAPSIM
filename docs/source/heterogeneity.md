# Control-cell heterogeneity

How different the control cells of a context are from each other is set by `activity_sd`, the
s.d. of the cell-to-cell noise on the program activities ($\sigma_{a,c}$ in [the model](model.md)).
It takes one value for every context, or one value per context.

Below, the defaults (5 contexts) simulated five times, each time with a different `activity_sd`.
The seed is the same, so the network and the contexts are the same in every run and only the
controls' heterogeneity changes. Only the control cells are shown: 2,000 per context.

```python
from capsim import Simulator

for sd in [0.1, 0.5, 1.0, 2.0, 3.0]:
    sim = Simulator(activity_sd=sd, n_control_cells=2000)
    counts, labels, lfc, z = sim.context(0)       # the controls: labels == "non-targeting"
```

![UMAPs](img/heterogeneity_umaps.png)

*One UMAP per run of the controls of all five contexts together (log1p of normalised counts,
`sc.pp.pca` with 30 PCs, `sc.pp.neighbors`, `sc.tl.umap`), coloured by context.*

- **Low heterogeneity (0.1 to 1.0):** each context's controls form one compact blob, well separated
  from the other contexts. UMAP draws clusters at similar sizes, so the blobs hardly grow on the plot
  even though the controls' spread does.
- **High heterogeneity (2.0):** the blobs are wide enough to touch, but each context keeps its own region.
- **Very high heterogeneity (3.0):** the controls of different contexts overlap.

The noise on the activities has one mode, so a context's controls form one continuous cloud at any
`activity_sd`, not separate subtypes. `activity_corr` sets how correlated the noise is between
programs, and `activity_noise` sets its shape (`gaussian` or `laplace`).

`activity_sd` changes the true effects as well as the noise: the truth $z$ and the true logFC are
averages over the control activities, and through the softplus a wider spread of activities changes
that average.

The figure is made by `scripts/make_heterogeneity.py`, which also needs scanpy and matplotlib. It
simulates only 10 cells per perturbation, since the perturbed cells are not used.

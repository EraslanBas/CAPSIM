# CAPSIM

**CAPSIM** (Context-Aware Perturbation Simulator) simulates single-cell perturbation screens
(Perturb-seq) in several contexts, such as cell types or conditions, with a known ground truth network.

Its one assumption: **a perturbation moves a few gene programs, and a program moves its genes.**
The programs themselves, which genes they contain and with which loadings, are the same in every
context. What depends on the context is how active each program is and how each perturbation acts
on the programs: an edge can be stronger, weaker, reversed or absent in a context, and a program
that is off barely responds at all.

```python
from capsim import Simulator

sim = Simulator()                          # the defaults: 2,000 genes, 15 programs, 5 contexts
counts, labels, lfc, z = sim.context(0)    # cells of the first context, and the true effects
```

```bash
capsim describe                            # properties of a configuration, in seconds
capsim simulate out/my_screen              # cells, ground truth and config, one h5ad per context
```

## What you get

- **Cells as counts**, in the layout of a real screen: one AnnData per context with `X` =
  log1p of normalised counts, raw counts in `layers['counts']` and the knocked-down gene in
  `obs['target_gene']` (`non-targeting` for controls).
- **The full ground truth**: the programs' loadings $W$, the perturbation-to-program edges $V$ in
  every context, which programs are on where, and for every (perturbation, context) pair the true
  program change $z$ and the true log-fold change, without cell-sampling noise.
- **Diagnostics** that measure a configuration's properties (how similar the programs are, how
  context-specific the effects are, how many genes each perturbation moves) before any cell is
  simulated.

## Where to go next

| | |
|---|---|
| [Installation](installation.md) | `pip install` and the optional extras |
| [Quickstart](quickstart.md) | a first simulation, from Python and from the command line |
| [The model](model.md) | how the network, the contexts and the cells are generated |
| [Recipes](recipes.md) | **which settings give which properties**, with measured examples |
| [Settings](settings.md) | every setting and its default |
| [Diagnostics](diagnostics.md) | what `capsim describe` measures |
| [Output files](output.md) | the files `capsim simulate` writes, and the ground truth they hold |
| [Example data set](example.md) | the defaults, simulated: figures of the network, the cells and the logFC |
| [Control-cell heterogeneity](heterogeneity.md) | the controls of five contexts at five levels of heterogeneity, as UMAPs |
| [Python API](api.md) | `SimConfig`, `Simulator`, `capsim.io`, `capsim.diagnostics` |

```{toctree}
:hidden:
:maxdepth: 1

installation
quickstart
model
recipes
settings
diagnostics
output
example
heterogeneity
api
```

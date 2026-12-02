# Quickstart

## From Python

```python
from capsim import SimConfig, Simulator

# the defaults, with a few settings changed
sim = Simulator(n_genes=1000, n_programs=10, partner_pairs=3, n_member_perts=120,
                n_regulator_perts=40, n_null_perts=10, n_control_cells=5000)

sim.W.shape            # (1000, 10)   loadings: program -> gene, the same in every context
sim.V_context.shape    # (5, 10, 1000) edges: gene -> program, in each context
sim.gate               # (5, 10)       how strongly each program responds in each context
sim.pert_kind          # 'member' / 'regulator' / 'null' per perturbation

counts, labels, lfc, z = sim.context(0)   # the cells of the first context
# counts: CSR [cells, genes] int32; labels: target gene per cell ('non-targeting' = control)
# lfc:    true logFC [perturbations, genes]; z: true program change [perturbations, programs]
```

The ground truth is drawn when the `Simulator` is created; cells are drawn one context at a time,
so a large screen never has to be in memory at once. A `SimConfig` holds every setting:

```python
cfg = SimConfig(n_genes=1000, seed=3)
cfg.to_dict()                    # every setting
sim = Simulator(cfg, off=-1.5)   # a config plus overrides
```

Check the properties of a configuration before simulating cells:

```python
from capsim.diagnostics import describe, summary
print(summary(describe(sim)))
```

## From the command line

```bash
capsim defaults > my.json                       # every setting, to edit
capsim describe --config my.json                # its properties (a few seconds, no cells)
capsim simulate out/my_screen --config my.json  # cells, truth, config
capsim simulate out/variant --config my.json --set seed=1 off=-1.5 'program_size=[60,120]'
```

Settings are applied in order: the defaults, then `--config` (any JSON file of settings, such as a
`config.json` written by an earlier run, or one of the [recipes](recipes.md) in
`examples/`), then each `--set key=value`. Values are JSON: `0.5`, `true`, `[60,120]`,
`"text"`; quote anything with brackets for the shell.

`capsim simulate` writes one directory:

```text
out/my_screen/
  config.json          every setting used
  truth.npz            the network, the contexts and the program shifts
  ctx1/ctx1.h5ad       the cells of ctx1 (and likewise for every context)
  truth_ctx1.npz       the true logFC and z of every perturbation in ctx1
```

See [Output files](output.md) for every field, and [Recipes](recipes.md) for choosing settings.

## Reading the output

```python
import anndata as ad, numpy as np

a = ad.read_h5ad("out/my_screen/ctx1/ctx1.h5ad")
a.obs["target_gene"].value_counts().head()       # cells per perturbation
truth = np.load("out/my_screen/truth.npz")
truth["W"], truth["V_context"], truth["gate"]
effects = np.load("out/my_screen/truth_ctx1.npz")
effects["lfc"], effects["z"], effects["perturbations"]
```

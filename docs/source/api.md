# Python API

## `capsim.SimConfig`

A dataclass holding every setting (see [Settings](settings.md)). Invalid combinations raise
`ValueError` when it is created.

```python
SimConfig(**settings)          # defaults for everything not given
SimConfig.from_dict(d)         # from a dict, e.g. json.load(open("config.json")); unknown keys raise
cfg.to_dict()                  # every setting, JSON-ready
```

## `capsim.Simulator`

```python
Simulator()                    # the defaults
Simulator(cfg)                 # a SimConfig
Simulator(cfg, **overrides)    # a SimConfig with some settings replaced
Simulator(**settings)          # the defaults with some settings replaced
```

Creating it draws the whole ground truth; nothing about cells is drawn until `context` is called.

| method | returns |
|---|---|
| `context(ci, n_reference=1000)` | the cells of context `ci` and its true effects: `(counts, labels, lfc, z)`. `counts`: CSR [cells, genes] int32; `labels`: the knocked-down gene per cell (`capsim.CONTROL` = `"non-targeting"` for controls); `lfc` [perturbations, genes] and `z` [perturbations, programs], noise-free |
| `true_effects(ci, n_reference=1000, seed=None)` | `(lfc, z)` of context `ci` without simulating cells, from a separate random stream: calling it never changes the cells |
| `truth()` | the ground truth as a dict of arrays (the content of `truth.npz`, see [Output files](output.md)) |
| `config_dict()` | the settings, as a dict |

Contexts must be simulated in order (0, 1, …) to reproduce a data set exactly: each call draws from
the simulator's random stream.

| attribute | content |
|---|---|
| `cfg` | the `SimConfig` |
| `genes`, `contexts` | names |
| `perts`, `pert_kind` | index of each perturbed gene, and its kind |
| `W`, `V`, `V_context`, `edge_contexts`, `edge_factor` | the network (as in `truth.npz`) |
| `activity_mean`, `gate`, `dh`, `efficiency`, `n_cells` | contexts, shifts, knockdown, cells per pair |
| `activity_sd`, `baseline`, `baseline_context`, `baseline_offset` | activity noise per context; baselines (as in `truth.npz`) |
| `program_w_scale`, `program_v_scale` | each program's scale on its loadings and on its incoming edges |
| `partner`, `partner_shared_` | each program's partner, and the shared share $f$ of its pair (0 if unpaired) |

## `capsim.io`

Needs `anndata` and `pandas`.

| function | does |
|---|---|
| `write_dataset(sim, out_dir, contexts=None, verbose=True)` | simulates every context (or those named) and writes the [output files](output.md) |
| `context_anndata(sim, ci)` | the cells of context `ci` as an AnnData, plus `lfc` and `z` |
| `load_config(path)` | the settings in a JSON file, as a dict |

## `capsim.diagnostics`

| function | returns |
|---|---|
| `describe(sim, with_effects=True, n_reference=300)` | every property on the [Diagnostics](diagnostics.md) page, as a nested dict |
| `summary(d)` | a readable text version of `describe`'s result |
| `program_similarity(W)` | `(abs_cos, jaccard)`, each [programs, programs] |
| `network(sim)`, `perturbations(sim)`, `contexts(sim)`, `effects(sim)` | the parts of `describe` |

## Command line

```text
capsim defaults                                      every setting with its default, as JSON
capsim describe  [--config FILE] [--set K=V ...] [--json] [--no-effects]
capsim simulate  OUT_DIR [--config FILE] [--set K=V ...] [--contexts NAME ...]
```

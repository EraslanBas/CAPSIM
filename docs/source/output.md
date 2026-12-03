# Output files

`capsim simulate <out_dir>` (or `capsim.io.write_dataset(sim, out_dir)`) writes:

```text
<out_dir>/
  config.json          every setting used (load it with --config to simulate it again)
  truth.npz            the network, the contexts and the program shifts
  <ctx>/<ctx>.h5ad     the cells of one context
  truth_<ctx>.npz      the true effects of every perturbation in that context
```

The layout matches a real screen's per-context files, so pipelines written for real data read it
unchanged.

## `<ctx>/<ctx>.h5ad`

| field | content |
|---|---|
| `X` | $\log(1 + \text{counts} / \text{total} \cdot 10^4)$, float32, sparse |
| `layers['counts']` | raw counts, int32, sparse |
| `obs['target_gene']` | the knocked-down gene; `non-targeting` for control cells |
| `obs['context']` | the context's name |
| `var` index | gene names `GENE00000`, `GENE00001`, … |
| `var['program_<k>']` | whether the gene is in program $k$ |

Cells are ordered: the controls first, then each perturbation's cells.

## `truth.npz`

$G$ genes, $P$ programs, $C$ contexts, $N$ perturbations.

| key | shape | content |
|---|---|---|
| `genes` | $G$ | gene names |
| `contexts` | $C$ | context names |
| `perturbations` | $N$ | the knocked-down genes |
| `perturbation_kind` | $N$ | `member`, `regulator` or `null` |
| `W` | $G \times P$ | loadings, program → gene (the same in every context) |
| `n_memberships` | $G$ | programs per gene |
| `V` | $P \times G$ | base edges, gene → program |
| `edge_contexts` | $C \times P \times G$ | whether each edge exists in each context ($E_c$) |
| `edge_factor` | $C \times P \times G$ | each edge's factor in each context ($F_c$; 1 where there is no edge) |
| `V_context` | $C \times P \times G$ | the edges of each context, $V_c = V \odot E_c \odot F_c$ |
| `activity_mean` | $C \times P$ | each program's mean activity per context ($m_{ck}$) |
| `gate` | $C \times P$ | $\sigma(m_{ck})$: how strongly the program responds; on where $> 0.5$ |
| `activity_corr` | $P \times P$ | correlation of the cell-to-cell activity noise |
| `dh` | $C \times N \times P$ | the program shift $\Delta h$ of each perturbation per unit knockdown |
| `efficiency` | $N$ | each perturbation's mean knockdown efficiency |
| `baseline`, `nb_size` | $G$ | baseline log expression $b_g$ and negative-binomial size per gene |
| `baseline_context` | $C \times G$ | baseline per context, $b_{cg}$ (equal to $b_g$ when `context_baseline_share` is 0) |
| `baseline_offset` | $C \times G$ | the offsets $b_{cg} - b_g$ before the cap at `baseline_max` (centred over the contexts) |
| `activity_sd` | $C$ | s.d. of the cell-to-cell activity noise in each context |
| `program_w_scale`, `program_v_scale` | $P$ | each program's scale on its loadings and on its incoming edges (1 when off; `W` and `V` already include them) |
| `n_cells` | $C \times N$ | cells of each (perturbation, context) pair |
| `feedback_scale` | scalar | $\kappa$, the feedback's scale |
| `partner` | $P$ | each program's partner (correlated pair), or its most-overlapping program |
| `overlap` | $P$ | share of each program's genes that are in another program |

## `truth_<ctx>.npz`

| key | shape | content |
|---|---|---|
| `lfc` | $N \times G$ | true log-fold change of every gene, perturbed vs control, without sampling noise |
| `z` | $N \times P$ | true program change $z_k$ |
| `perturbations`, `genes` | $N$, $G$ | row and column names |

The true logFC includes the knocked-down gene's own drop (`lfc[j, perturbations[j]]`).

## From cells to log-fold changes

CAPSIM writes cells, not a differential-expression result: compute the logFC of each pair with the
same pipeline you use for real data, and compare it with `truth_<ctx>.npz`. The [example data
set](example.md) was processed with Welch statistics on disjoint 100-cell pseudobulks and `ashr`
shrinkage; its shrunken logFC correlate 0.68–0.78 with the true logFC.

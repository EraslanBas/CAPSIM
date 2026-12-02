# Example data set

The defaults, simulated: 5 contexts, 15 programs, 2,000 genes, 340 perturbations (240 members,
80 regulators, 20 nulls) and about 500 cells per (perturbation, context) pair, with the cells per
pair drawn from a real screen's distribution rescaled to a mean of 500. Its properties are in the
first row of the [Recipes](recipes.md) table.

```bash
capsim simulate out/example --set n_control_cells=100000 \
    'cells_source="examples/cells_per_pair_mean500.npy"'
```

The cells per pair (`examples/cells_per_pair_mean500.npy`) are a real screen's 32,807 per-pair
counts times 500/959.2, rounded. Everything else is the default.

## The network

![The network](img/network_heatmap.png)

*Rows: the 15 programs, annotated with whether each is on in each context (dark: on). Columns: the
1,525 genes with a loading or an edge, annotated with their type (grey: program gene, blue: member,
orange: regulator). Top: loadings $W$; bottom: base edges $V$ (right: the regulators). White: 0.*

- **$W$**: each program is a block on the diagonal; the entries off the blocks are the 631 genes in
  more than one program, under the program they load on most. A correlated pair shows as a program
  whose block is repeated in its partner's row.
- **$V$**: a member's edge sits in its own column, in the row of its program, with the opposite sign
  to its loading (blue in $V$ where it is red in $W$); the regulators act on 2.4 programs on average.
  The per-context factors and absences are not shown: this is $V$, from which every $V_c$ is derived.

The seven correlated pairs, most similar first (|cos| of the loadings, Jaccard similarity of the
gene sets):

| programs | genes | shared genes | Jaccard | \|cos\| | angle |
|---|---|---|---|---|---|
| 1 & 13 | 182 & 153 | 151 | 0.82 | 0.83 | 34° |
| 0 & 10 | 210 & 158 | 158 | 0.75 | 0.71 | 45° |
| 5 & 7 | 88 & 81 | 60 | 0.55 | 0.59 | 54° |
| 3 & 4 | 112 & 140 | 84 | 0.50 | 0.57 | 55° |
| 2 & 12 | 168 & 140 | 77 | 0.33 | 0.43 | 64° |
| 6 & 8 | 89 & 107 | 36 | 0.23 | 0.25 | 75° |
| 11 & 14 | 190 & 207 | 55 | 0.16 | 0.15 | 82° |

Every other pair of programs has $|\cos| \le 0.03$.

## Context dependence

7–9 of the 15 programs are on per context, one is on everywhere, and each is on in 2–5 contexts.
On the true program changes, a member moves the same programs in two contexts in about a third of
the pairs of contexts: its program is off in one of them, or its edge is missing there. Where it
moves its program in both, the direction mostly agrees, but the edge factors reverse it in a fifth of
the pairs.

## Cells

![Cells](img/example_cells.png)

*UMAP of all contexts together (2,000 controls and up to 40 cells per perturbation per context):
by context (blue) and by perturbation kind. The cells separate by context, because contexts switch
programs on and off.*

![Program scores](img/example_programs.png)

*The same cells coloured by their score on each true program, computed as scanpy scores a gene set
(`sc.tl.score_genes`, default settings) on the program's positively loaded genes: their mean
expression minus that of reference genes with similar expression. Title: on/off over ctx1–ctx5.*

## Program overlap

![Overlap](img/example_overlap.png)

*Jaccard similarity of the programs' gene sets, |cos| of their loadings, and correlation of their
true effects over all pairs.*

## Log-fold changes

The cells were processed like a real screen (Welch statistics on disjoint 100-cell pseudobulks,
`ashr` shrinkage). Rows: perturbations, grouped by the program they move most; columns: program
genes, under the program they load on most; one panel per context. Each program is a block on the
diagonal; across the panels a block disappears where its program is off, rows vanish where a
perturbation's edge is missing, and rows change strength or sign where the edge is weaker,
stronger or reversed.

![Shrunken logFC](img/example_heatmap.png)

*Shrunken logFC (ashr posterior mean).*

![True logFC](img/example_heatmap_true.png)

*True logFC, without cell-sampling noise or shrinkage, in the same layout.*

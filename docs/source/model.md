# The model

Expression is generated in three layers: a **network** that says which genes belong to which
program and which genes act on which program; **contexts** that switch programs on or off and change
the edges; and **cells**, drawn as counts from that network. Setting names are in `code`; their
defaults are on the [Settings](settings.md) page.

![A toy network](img/toy_network.png)

*A toy version of the network in the typical case: positive loadings, negative edges. Two programs
A and B over five genes (g3 is in both) and four knockdowns: a regulator R with an edge into A; a
member a1 of A with an edge into its own program; the shared member g3 with an edge into each of its
two programs; and a null N.*

## The network: genes, programs and two kinds of edges

`n_genes` genes and `n_programs` programs are linked by two matrices.

**Loadings $W$** (genes × programs), program → gene. Program $k$ is a set of genes (their number
uniform in `program_size`), each with a loading $W_{gk}$: how much gene $g$'s log-expression rises
(or falls, if negative) when program $k$ becomes more active.

- A gene can belong to several programs. The number $k$ of programs of a program gene is geometric,
  $P(k) \propto p\,(1-p)^{k-1}$ with $p$ = `memberships_p`, truncated at `memberships_max`: most genes
  are in one program, fewer in two, a few in more. Its programs are chosen at random, in proportion
  to the room each program has left, so programs keep their sizes.
- The gene has one main sign (positive with probability `w_positive`), kept in each of its programs
  with probability `shared_sign_agreement`. Each loading's size is log-normal (median `w_median`,
  capped at `w_max`) and divided by $\sqrt{k}$, so that a gene in many programs does not get an
  extreme total effect. Every other entry of $W$ is exactly 0.
- Optionally, every program gets its own scale: its loadings are multiplied by
  $s_k \sim \text{LogNormal}(0, \texttt{program\_w\_scale\_sdlog})$, so some programs move their genes
  more strongly than others. Off by default ($s_k = 1$). Scaling a program's loadings does not change
  the angles between programs.

**Correlated programs.** `partner_pairs` disjoint pairs of programs are made similar, to different
degrees. For each pair, a share $f$ of the smaller program's genes (from `partner_shared`, evenly
spaced over the pairs if `partner_shared_even`) is copied into its partner with the same sign and a
similar loading, and the partner keeps only as many genes of its own as the smaller program has
outside that block, so both have about the same size. $f$ sets how similar the two programs are,
from nearly orthogonal ($f \approx 0$) to nearly the same ($f \approx 1$). Every other pair of
programs shares only the genes that happen to fall in both, and stays nearly orthogonal. This gives
programs that are correlated but still distinct: the case a method that tells programs apart by
their angle has to handle.

**Edges $V$** (programs × genes), gene → program. $V_{kg}$ is how much knocking down gene $g$
shifts the activity of program $k$; most genes have no edge. Three kinds of perturbed genes:

- **members** (`n_member_perts`): genes inside a program. A share `p_member_edge` of them has an
  edge into each of its programs, with the sign opposite to its loading, so knocking down a gene that
  the program raises lowers the program. The others only knock down their own transcript.
- **regulators** (`n_regulator_perts`): genes outside all programs, with edges into
  $1 + \text{Poisson}(\texttt{regulator\_programs} - 1)$ programs, each lowering its program with
  probability `p_regulator_down`.
- **nulls** (`n_null_perts`): no edge at all; knocking them down changes only their own transcript.

Optionally, the edges into each program are multiplied by its own
$t_k \sim \text{LogNormal}(0, \texttt{program\_v\_scale\_sdlog})$, so some programs are moved more
strongly by perturbations than others; control cells do not change. Off by default ($t_k = 1$).

:::{admonition} Why regulators
:class: info
In a real screen most perturbations that change a program are not among the program's own
genes: a transcription factor, a kinase or a chromatin regulator changes the expression of its
downstream genes, while its own transcript is not part of that response. If only members could
move a program, a method could tie a perturbation to a program just from the identity of the
knocked-down gene. Regulators make a program visible only through the response of other genes,
and can act on several programs at once, each edge in its own set of contexts.
:::

## Contexts

The programs (the loadings $W$) are the same in every context. What differs between contexts is how
active each program is and how strongly each perturbation acts.

- **Program activity.** Each context $c$ gives every program a mean activity $m_{ck}$: `on` if the
  program is on (probability `p_on`; `n_always_on` programs are on everywhere, and every program is on
  in at least `min_contexts_on` contexts) and `off` if it is off, plus a small jitter
  (`context_jitter`).
- **Context-dependent effects.** Every edge, of members and regulators alike, gets its own factor
  in each context: its strength is multiplied by LogNormal(0, `edge_context_sdlog`), and with
  probability `edge_context_flip` its sign is reversed in that context.
- **Rewiring.** A share `p_member_context_specific` of the member edges and
  `p_regulator_context_specific` of the regulator edges exist only in a random subset of the contexts
  (each context with probability 1/2, at least one, not all). A member whose edge is absent in a
  context still knocks down its own transcript there, but does not move its program.

Together, the edges of context $c$ are

$$
V_c = V \odot E_c \odot F_c ,
$$

with $V$ the base edges, $E_c$ saying which edges exist in $c$, and $F_c$ the edges' factors in $c$.

## A control cell

A control cell $i$ in context $c$ has program activities around the context's means, and expression
follows from them:

$$
\begin{aligned}
a_i &= m_c + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal N(0,\, \sigma_{a,c}^2 R),\\
\log\mu_{ig} &= b_{cg} + \log s_i + \sum_k W_{gk}\,\big(\operatorname{softplus}(a_{ik}) - \operatorname{softplus}(0)\big),\\
\text{count}_{ig} &\sim \operatorname{NegBinomial}(\text{mean } \mu_{ig},\ \text{size } r_g),
\qquad X_{ig} = \log\!\big(1 + 10^4\,\text{count}_{ig} / \textstyle\sum_{g'}\text{count}_{ig'}\big).
\end{aligned}
$$

$\sigma_{a,c}$ is `activity_sd`, one value for every context or one per context (how heterogeneous
the cells of each context are), and $R$ a correlation matrix from two shared factors (strength
`activity_corr`). $b_{cg}$ is the gene's baseline log expression in context $c$: $b_g$
(`baseline_mean`, `baseline_sd`), plus, for a share `context_baseline_share` of the genes (all
genes, or only those in no program: `context_baseline_genes`), an offset per context drawn from
$\mathcal N(0, \texttt{context\_baseline\_sd}^2)$ and centred over the contexts, so that $b_g$ stays
the gene's average baseline. By default there are no offsets and $b_{cg} = b_g$. The offsets
change expression levels, and so how well each gene is measured in each context, but cancel from
every fold change and from $z$. $s_i$ is
the cell's size factor (`size_factor_sdlog`) and $r_g$ the gene's negative-binomial size
(`nb_size_median`). $\operatorname{softplus}(a) = \log(1 + e^a)$ makes a program's contribution
increasing and smooth; subtracting $\operatorname{softplus}(0) = \ln 2$ only centres it, so that $b_{cg}$
is the expression when all programs sit at activity 0.

## A perturbed cell

Knocking down gene $g$ in context $c$ takes four steps.

1. **Program shift**, once per perturbation and context: the direct edge plus a damped feedback,

    $$
    \Delta h^{(0)} = V_c[:, g], \qquad
    \Delta h^{(t+1)} = \kappa\, V_c\, W_{\setminus g}\big(\sigma(m_c) \odot \Delta h^{(t)}\big), \qquad
    \Delta h = \sum_{t < T} \Delta h^{(t)}
    $$

    with $T$ = `cascade_steps`. Shifting the programs changes their member genes ($W$), members that
    have edges of their own pass part of that change back to the programs ($V_c$), and so on; the
    knocked-down gene relays nothing ($W_{\setminus g}$). $\sigma$ is the logistic function and
    $\sigma(m_{ck})$ the **gate** of program $k$ in context $c$. $\kappa$ is set once so that the
    feedback's largest gain is `feedback_gain`, which keeps it a small correction.
2. **Knockdown efficiency per cell**: each perturbation has a mean efficiency drawn from
   Beta(`efficiency_beta`), each cell its own efficiency $e_i$ around it (`efficiency_concentration`),
   and a share `p_escape` of the cells escape ($e_i = 0$).
3. **Shifted activities and the target's own drop**: $a_i^{\text{pert}} = m_c + \varepsilon_i +
   e_i\,\Delta h$; expression as for a control cell with $a_i^{\text{pert}}$; and the target gene's own
   log mean drops by $\log(1 - e_i)$.
4. **Counts** drawn as for control cells. The number of cells of each pair is log-normal
   (`cells_median`, `cells_sdlog`, `cells_range`) or drawn from a file (`cells_source`).

## Three ways the context changes an effect

A shift $e\,\Delta h_k$ of program $k$'s activity changes gene $g'$ by about
$W_{g'k}\,\sigma(m_{ck})\,e\,\Delta h_k$ in log space, because the slope of softplus is $\sigma$. So:

1. **Gating**: the same shift moves the program's genes $\sigma(\texttt{on})/\sigma(\texttt{off})$
   times more where the program is on than where it is off (about 16 with the defaults, 1.5 and −3).
2. **Context-dependent edges**: $\Delta h_k$ itself carries the edge's factor in that context, so
   the shift is larger, smaller or of the opposite sign.
3. **Rewiring**: an edge that does not exist in a context moves nothing there.

## The ground truth

For every (perturbation, context) pair the simulator also computes, without any cell-sampling
noise (on one shared reference sample of 1,000 control activities):

- the **true program change** $z_k = \operatorname{mean}_i\big[\operatorname{softplus}(a_{ik} +
  e_i\Delta h_k) - \operatorname{softplus}(a_{ik})\big]$, so that a gene's log-mean shift is
  $\sum_k W_{gk} z_k$;
- the **true logFC**, the log ratio of mean expected expression between perturbed and control
  cells (size factors excluded).

These, with $W$, $V$, $E_c$, $F_c$, the gates and the shifts $\Delta h$, are written to the
[output files](output.md).

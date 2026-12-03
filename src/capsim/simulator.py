"""CAPSIM: a Context-Aware Perturbation Simulator.

The network has two kinds of edges and nothing else:

    W [genes, programs]   program -> gene loadings (the programs, the same in every context)
    V [programs, genes]   gene -> program edges (how knocking a gene down moves a program)

A cell's expected expression is

    log mu_ig = b_cg + log s_i + sum_k W_gk * (softplus(a_ik) - softplus(0))

with a_ik the cell's activity of program k: the context mean m_ck plus cell-to-cell noise (s.d.
per context), and b_cg the gene's baseline in context c (b_g, plus an optional offset per context).
Knocking gene g down in context c shifts every activity by e_i * dh_c(g), e_i the cell's
knockdown efficiency, and scales the target's own expression by (1 - e_i). Counts are
negative-binomial draws from mu.

The context changes an effect in three ways, while W stays the same:

* gating: the response of a program's genes to an activity shift is the slope of softplus,
  sigmoid(m_ck), so a program that is off in a context barely responds (and barely relays);
* context-dependent edges: every edge has its own factor per context, LogNormal(0,
  edge_context_sdlog), with its sign reversed with probability edge_context_flip;
* rewiring: some member and regulator edges exist only in some contexts.

dh_c(g) is the direct edge V_c[:, g] plus damped feedback through the program members that
have edges of their own:

    dh^0 = V_c[:, g];   dh^{t+1} = kappa * V_c (W (G_c dh^t)),  target excluded

with G_c = diag(sigmoid(m_c)) and kappa set once so that the largest spectral radius of
kappa V_c W G_c over the contexts is ``feedback_gain``.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields

import numpy as np
import scipy.sparse as sp

CONTROL = "non-targeting"


def softplus(x):
    return np.logaddexp(0.0, x)


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-x))


@dataclass
class SimConfig:
    """Every setting of a simulation. The defaults give the example data set of the
    documentation (``sim2_ctxdep_2k``) except for the cells per pair, which it draws from a file."""

    # ---- size
    n_genes: int = 2000
    n_programs: int = 15
    n_contexts: int = 5
    #: Context names (empty: ctx1, ctx2, ...).
    context_names: list = field(default_factory=list)
    seed: int = 0

    # ---- programs: loadings W
    #: Genes per program, uniform in this range.
    program_size: tuple = (80, 200)
    #: Programs per program gene: geometric with this p, truncated at memberships_max
    #: (P(k) ~ p (1-p)^(k-1)); 1 = every gene in exactly one program. A gene's programs are chosen
    #: in proportion to the room each has left, so programs keep their sizes.
    memberships_p: float = 0.82
    memberships_max: int = 7
    #: A gene's main sign is positive with this probability; it keeps it in each of its programs
    #: with probability shared_sign_agreement. Sizes are lognormal (median w_median, sdlog
    #: w_sdlog), capped at w_max and divided by sqrt(k) for a gene in k programs.
    w_positive: float = 0.7
    w_median: float = 0.6
    w_sdlog: float = 0.5
    w_max: float = 1.5
    shared_sign_agreement: float = 0.95
    #: A loading copied into a partner program: the original size times LogNormal(0, this).
    shared_magnitude_sdlog: float = 0.3
    #: Per-program scale of the loadings: program k's column of W times LogNormal(0, this), after
    #: the cap (0 = every program on the same scale). It sets how strongly the program moves its
    #: genes, so it scales every effect through the program, and the program's variation in controls.
    program_w_scale_sdlog: float = 0.0

    # ---- correlated program pairs
    #: This many disjoint pairs of programs are partners. A gene of a paired program that gets a
    #: second program picks the partner with a probability drawn per pair from partner_affinity.
    #: Then a share f of the smaller program's genes (per pair, from partner_shared) is copied into
    #: the partner with the same sign and a similar loading, and the partner keeps only as many
    #: genes of its own as the smaller program has outside that block: the two get about the same
    #: size and a similarity set by f. 0 = no pairs.
    partner_pairs: int = 7
    partner_affinity: tuple = (0.3, 0.9)
    partner_shared: tuple = (0.05, 0.95)
    #: True: the pairs' f evenly spaced over partner_shared (in random order); False: uniform.
    partner_shared_even: bool = True
    #: True: pair programs of similar size, so a large f can make a pair very similar.
    partner_by_size: bool = True

    # ---- perturbations and edges V
    #: Perturbed program genes (members); a share p_member_edge of them has an edge into each of
    #: its programs, with the sign opposite to the loading.
    n_member_perts: int = 240
    p_member_edge: float = 0.8
    v_member_median: float = 0.8
    #: Perturbed genes outside all programs (regulators), each on 1 + Poisson(regulator_programs - 1)
    #: programs; an edge lowers its program with probability p_regulator_down.
    n_regulator_perts: int = 80
    regulator_programs: float = 2.5
    p_regulator_down: float = 0.6
    v_regulator_median: float = 0.7
    #: sdlog of the edge sizes, and their cap.
    v_sdlog: float = 0.5
    v_max: float = 2.0
    #: Per-program scale of the edges into a program: program k's row of V times LogNormal(0, this),
    #: after the cap (0 = none). It sets how strongly perturbations move the program; controls unchanged.
    program_v_scale_sdlog: float = 0.0
    #: Perturbed genes with no edge (nulls).
    n_null_perts: int = 20

    # ---- contexts: program activity
    #: Mean activity of a program that is on / off; the gate sigmoid(m) is 0.82 / 0.05.
    on: float = 1.5
    off: float = -3.0
    p_on: float = 0.5
    #: Programs on in every context.
    n_always_on: int = 1
    #: Every program is on in at least this many contexts (0 = no minimum).
    min_contexts_on: int = 2
    context_jitter: float = 0.2
    #: Cell-to-cell activity noise: sd (one value, or a list with one per context), correlation
    #: between programs (from two shared factors) and shape ("gaussian" or "laplace").
    activity_sd: float | list = 0.5
    activity_corr: float = 0.3
    activity_noise: str = "gaussian"

    # ---- contexts: edges
    #: Share of member / regulator edges present only in a random subset of the contexts (each
    #: context with probability 1/2, at least one and not all).
    p_member_context_specific: float = 0.5
    p_regulator_context_specific: float = 0.3
    #: Every edge's factor per context: LogNormal(0, edge_context_sdlog), its sign reversed with
    #: probability edge_context_flip. Both 0: the same edge in every context where it exists.
    edge_context_sdlog: float = 0.5
    edge_context_flip: float = 0.1
    #: Largest gain of the feedback (0 = none) and number of terms of the program shift.
    feedback_gain: float = 0.3
    cascade_steps: int = 3

    # ---- knockdown
    #: Per-perturbation mean efficiency ~ Beta(efficiency_beta); per cell around it with this
    #: concentration; a share p_escape of the cells is not knocked down at all.
    efficiency_beta: tuple = (8.0, 2.0)
    efficiency_concentration: float = 10.0
    p_escape: float = 0.05

    # ---- cells and counts
    n_control_cells: int = 20_000
    #: Cells per (perturbation, context) pair: lognormal, clipped to cells_range ...
    cells_median: int = 450
    cells_sdlog: float = 0.6
    cells_range: tuple = (15, 3000)
    #: ... or drawn (with replacement) from a .npy of counts, e.g. a real screen's.
    cells_source: str | None = None
    #: Baseline log expression per gene (normal, capped), size factors, NB size per gene.
    baseline_mean: float = -1.0
    baseline_sd: float = 1.5
    baseline_max: float = 3.0
    #: Share of genes whose baseline differs between contexts (0 = the same baseline everywhere),
    #: the s.d. of those offsets, and which genes can get one ("all" or "no_program"). A gene's
    #: offsets are centred over the contexts, so b_g stays its average baseline. They cancel from
    #: every true effect: they change expression levels, not the logFC or z.
    context_baseline_share: float = 0.0
    context_baseline_sd: float = 0.5
    context_baseline_genes: str = "all"
    size_factor_sdlog: float = 0.3
    nb_size_median: float = 4.0
    nb_size_sdlog: float = 0.7
    #: Normalisation total for X = log1p(counts / total * target_sum).
    target_sum: float = 1e4

    def __post_init__(self):
        for name in ("program_size", "partner_affinity", "partner_shared", "efficiency_beta", "cells_range"):
            setattr(self, name, tuple(getattr(self, name)))
        self.context_names = list(self.context_names)
        if isinstance(self.activity_sd, (list, tuple, np.ndarray)):
            self.activity_sd = [float(x) for x in self.activity_sd]
            if len(self.activity_sd) != self.n_contexts:
                raise ValueError(f"activity_sd: one value, or one per context ({self.n_contexts}), "
                                 f"got {len(self.activity_sd)}")
        if min(np.atleast_1d(self.activity_sd)) < 0:
            raise ValueError("activity_sd must be >= 0")
        if not 0 <= self.context_baseline_share <= 1:
            raise ValueError(f"context_baseline_share must be in [0, 1], got {self.context_baseline_share}")
        if self.program_w_scale_sdlog < 0 or self.program_v_scale_sdlog < 0:
            raise ValueError("program_w_scale_sdlog and program_v_scale_sdlog must be >= 0")
        if self.context_baseline_sd < 0:
            raise ValueError("context_baseline_sd must be >= 0")
        if self.context_baseline_genes not in ("all", "no_program"):
            raise ValueError(f"context_baseline_genes must be 'all' or 'no_program', got {self.context_baseline_genes!r}")
        if not 0 < self.memberships_p <= 1:
            raise ValueError(f"memberships_p must be in (0, 1], got {self.memberships_p}")
        if self.activity_noise not in ("gaussian", "laplace"):
            raise ValueError(f"activity_noise must be 'gaussian' or 'laplace', got {self.activity_noise!r}")
        if 2 * self.partner_pairs > self.n_programs:
            raise ValueError("partner_pairs: at most n_programs / 2 disjoint pairs")
        if self.context_names and len(self.context_names) != self.n_contexts:
            raise ValueError("context_names must have n_contexts names")
        if self.program_size[1] * self.n_programs > self.n_genes * self.memberships_max:
            raise ValueError("programs too large for n_genes")
        if self.n_regulator_perts + self.n_null_perts > self.n_genes:
            raise ValueError("more regulators and nulls than genes")

    @classmethod
    def from_dict(cls, d: dict) -> "SimConfig":
        """A config from a dict (e.g. a config.json); unknown keys raise."""
        known = {f.name for f in fields(cls)}
        bad = set(d) - known
        if bad:
            raise ValueError(f"unknown settings: {sorted(bad)}")
        return cls(**d)

    def to_dict(self) -> dict:
        return asdict(self)


class Simulator:
    """A simulated screen: the ground truth is drawn once, here; cells one context at a time.

    ``Simulator()`` uses the defaults; ``Simulator(cfg)`` a ``SimConfig``; keyword arguments
    override single settings, e.g. ``Simulator(n_genes=1000, partner_pairs=0)``.
    """

    def __init__(self, config: SimConfig | None = None, **overrides):
        if config is None:
            config = SimConfig(**overrides)
        elif overrides:
            config = SimConfig(**{**config.to_dict(), **overrides})
        self.cfg = c = config
        self.rng = rng = np.random.default_rng(c.seed)
        G, P = c.n_genes, c.n_programs
        self.genes = np.array([f"GENE{i:05d}" for i in range(G)])
        self.contexts = list(c.context_names) or [f"ctx{i + 1}" for i in range(c.n_contexts)]
        C = len(self.contexts)

        # ---- programs: sizes, geometric memberships, signed loadings, correlated pairs
        self.members, self.partner, self.overlap = [], np.full(P, -1), np.zeros(P)
        self.W = np.zeros((G, P))
        self._memberships(rng)
        # per-program scales, from a separate random stream so that switching them on changes no other draw
        srng = np.random.default_rng([c.seed, 3, 7727])
        self.program_w_scale = srng.lognormal(0.0, c.program_w_scale_sdlog, P) if c.program_w_scale_sdlog > 0 else np.ones(P)
        self.program_v_scale = srng.lognormal(0.0, c.program_v_scale_sdlog, P) if c.program_v_scale_sdlog > 0 else np.ones(P)
        self.W *= self.program_w_scale[None]
        in_program = (self.W != 0).any(1)

        # ---- contexts: on/off mean activities; gate = slope of softplus
        on = rng.random((C, P)) < c.p_on
        on[:, rng.choice(P, c.n_always_on, replace=False)] = True
        if c.min_contexts_on > 0:
            for k in np.flatnonzero(on.sum(0) < min(c.min_contexts_on, C)):
                off_ = np.flatnonzero(~on[:, k])
                on[rng.choice(off_, min(c.min_contexts_on, C) - on[:, k].sum(), replace=False), k] = True
        self.activity_mean = np.where(on, c.on, c.off) + rng.normal(0, c.context_jitter, (C, P))
        self.gate = sigmoid(self.activity_mean)

        # activity noise correlation from two shared factors
        F = rng.normal(size=(P, 2))
        R = F @ F.T
        d = np.sqrt(np.diag(R))
        self.activity_corr = (1 - c.activity_corr) * np.eye(P) + c.activity_corr * (R / np.outer(d, d))
        self.activity_chol = np.linalg.cholesky(self.activity_corr)
        self.activity_sd = np.broadcast_to(np.asarray(c.activity_sd, float), (C,)).copy()

        # ---- perturbations and gene -> program edges
        members_all = np.flatnonzero(in_program)
        outside = np.flatnonzero(~in_program)
        if c.n_member_perts > len(members_all):
            raise ValueError(f"n_member_perts={c.n_member_perts} but only {len(members_all)} genes are in a program")
        if c.n_regulator_perts + c.n_null_perts > len(outside):
            raise ValueError(f"{c.n_regulator_perts + c.n_null_perts} regulators and nulls but only "
                             f"{len(outside)} genes are in no program")
        member_perts = rng.choice(members_all, c.n_member_perts, replace=False)
        others = rng.choice(outside, c.n_regulator_perts + c.n_null_perts, replace=False)
        reg_perts, null_perts = others[:c.n_regulator_perts], others[c.n_regulator_perts:]
        self.perts = np.concatenate([member_perts, reg_perts, null_perts])
        self.pert_kind = np.array(["member"] * len(member_perts) + ["regulator"] * len(reg_perts)
                                  + ["null"] * len(null_perts))
        n_pert = len(self.perts)

        V = np.zeros((P, G))
        for g in member_perts:
            if rng.random() < c.p_member_edge:
                ks = np.flatnonzero(self.W[g])
                V[ks, g] = -np.sign(self.W[g, ks]) * np.minimum(
                    c.v_member_median * rng.lognormal(0, c.v_sdlog, len(ks)), c.v_max)
        # which contexts each edge exists in: all, unless context-specific
        self.edge_contexts = np.ones((C, P, G), bool)
        for g in reg_perts:
            ks = rng.choice(P, min(P, 1 + rng.poisson(c.regulator_programs - 1)), replace=False)
            for k in ks:
                sign = -1.0 if rng.random() < c.p_regulator_down else 1.0
                V[k, g] = sign * min(c.v_regulator_median * rng.lognormal(0, c.v_sdlog), c.v_max)
                if rng.random() < c.p_regulator_context_specific and C > 1:
                    keep = rng.random(C) < 0.5
                    keep[rng.integers(C)] = True            # at least one context ...
                    if keep.all():
                        keep[rng.integers(C)] = False       # ... and not all of them
                    self.edge_contexts[:, k, g] = keep
        # member edges in some contexts only
        if c.p_member_context_specific > 0 and C > 1:
            for g in member_perts:
                for k in np.flatnonzero(V[:, g]):
                    if rng.random() < c.p_member_context_specific:
                        keep = rng.random(C) < 0.5
                        keep[rng.integers(C)] = True
                        if keep.all():
                            keep[rng.integers(C)] = False
                        self.edge_contexts[:, k, g] = keep
        V *= self.program_v_scale[:, None]
        self.V = V
        # per-context factor of every edge (1 everywhere when both settings are 0)
        self.edge_factor = np.ones((C, P, G))
        if c.edge_context_sdlog > 0 or c.edge_context_flip > 0:
            nz = V != 0
            for ci in range(C):
                f = rng.lognormal(0.0, c.edge_context_sdlog, int(nz.sum()))
                f *= np.where(rng.random(len(f)) < c.edge_context_flip, -1.0, 1.0)
                self.edge_factor[ci][nz] = f
        self.V_context = V[None] * self.edge_contexts * self.edge_factor     # [C, P, G]

        # ---- program shifts per unit knockdown, with the gated cascade
        rho = max(np.abs(np.linalg.eigvals(self.V_context[ci] @ self.W * self.gate[ci])).max()
                  for ci in range(C))
        self.feedback_scale = c.feedback_gain / rho if rho > 0 else 0.0
        self.dh = np.zeros((C, n_pert, P))
        for ci in range(C):
            Vc, Gc = self.V_context[ci], self.gate[ci]
            for j, g in enumerate(self.perts):
                step = Vc[:, g].copy()
                total = step.copy()
                for _ in range(1, c.cascade_steps):
                    dg = self.W @ (Gc * step)
                    dg[g] = 0.0                                  # the target relays nothing
                    step = self.feedback_scale * (Vc @ dg)
                    total += step
                self.dh[ci, j] = total

        a, b = c.efficiency_beta
        self.efficiency = rng.beta(a, b, n_pert)

        # ---- expression parameters
        self.baseline = np.minimum(rng.normal(c.baseline_mean, c.baseline_sd, G), c.baseline_max)
        self._context_baselines(in_program)
        self.nb_size = c.nb_size_median * rng.lognormal(0, c.nb_size_sdlog, G)
        lo, hi = c.cells_range
        if c.cells_source:
            self.n_cells = rng.choice(np.load(c.cells_source).astype(int), (C, n_pert))
        else:
            self.n_cells = np.clip(np.round(c.cells_median * rng.lognormal(0, c.cells_sdlog, (C, n_pert))),
                                   lo, hi).astype(int)
        self._sp0 = softplus(0.0)

    # ------------------------------------------------------------------

    def _context_baselines(self, in_program) -> None:
        """Per-context baselines b_cg = min(b_g + d_cg, baseline_max), d centred over the contexts.

        Drawn from a separate random stream, so that switching them on changes nothing else.
        """
        c, C, G = self.cfg, len(self.contexts), self.cfg.n_genes
        self.baseline_offset = np.zeros((C, G))
        if c.context_baseline_share > 0 and c.context_baseline_sd > 0 and C > 1:
            rng = np.random.default_rng([c.seed, 2, 104729])
            ok = np.ones(G, bool) if c.context_baseline_genes == "all" else ~in_program
            chosen = np.flatnonzero(ok & (rng.random(G) < c.context_baseline_share))
            d = rng.normal(0.0, c.context_baseline_sd, (C, len(chosen)))
            self.baseline_offset[:, chosen] = d - d.mean(0, keepdims=True)
        self.baseline_context = np.minimum(self.baseline[None] + self.baseline_offset, c.baseline_max)

    def _memberships(self, rng) -> None:
        """Programs from genes with a geometric number of memberships (see ``memberships_p``)."""
        c, G, P = self.cfg, self.cfg.n_genes, self.cfg.n_programs
        room = rng.integers(c.program_size[0], c.program_size[1] + 1, P).astype(float)
        kk = np.arange(1, c.memberships_max + 1)
        pk = c.memberships_p * (1 - c.memberships_p) ** (kk - 1)
        pk /= pk.sum()
        self.n_memberships = np.zeros(G, int)
        mate, affinity = np.full(P, -1), np.zeros(P)
        if c.partner_pairs:
            chosen = rng.choice(P, 2 * c.partner_pairs, replace=False)
            if c.partner_by_size:
                chosen = chosen[np.argsort(room[chosen], kind='stable')]
            for a_, b_ in zip(chosen[0::2], chosen[1::2]):
                mate[a_], mate[b_] = b_, a_
                affinity[a_] = affinity[b_] = rng.uniform(*c.partner_affinity)
        self.partner_affinity_ = affinity
        for g in rng.permutation(G):
            if room.sum() == 0:
                break
            open_ = np.flatnonzero(room > 0)
            m = min(int(rng.choice(kk, p=pk)), len(open_))
            if not c.partner_pairs or m < 2:
                ks = rng.choice(open_, m, replace=False, p=room[open_] / room[open_].sum())
            else:
                ks = [int(rng.choice(open_, p=room[open_] / room[open_].sum()))]
                q = mate[ks[0]]
                if q >= 0 and room[q] > 0 and rng.random() < affinity[ks[0]]:
                    ks.append(int(q))
                rest = np.setdiff1d(open_, ks)
                extra = m - len(ks)
                if extra > 0:
                    ks += list(rng.choice(rest, min(extra, len(rest)), replace=False, p=room[rest] / room[rest].sum()))
                ks = np.array(ks); m = len(ks)
            room[ks] -= 1
            base = 1.0 if rng.random() < c.w_positive else -1.0
            sign = np.where(rng.random(m) < c.shared_sign_agreement, base, -base)
            size = np.minimum(c.w_median * rng.lognormal(0.0, c.w_sdlog, m), c.w_max) / np.sqrt(m)
            self.W[g, ks] = sign * size
            self.n_memberships[g] = m
        # partner pairs: a block of shared genes, so the pairs are correlated programs
        self.partner_shared_ = np.zeros(P)
        if c.partner_pairs and c.partner_shared[1] > 0:
            even = list(rng.permutation(np.linspace(*c.partner_shared, c.partner_pairs))) if c.partner_shared_even else None
            for a_ in range(P):
                b_ = mate[a_]
                if b_ < a_:
                    continue
                f = even.pop() if even is not None else rng.uniform(*c.partner_shared)
                self.partner_shared_[a_] = self.partner_shared_[b_] = f
                ka, kb = (self.W[:, a_] != 0), (self.W[:, b_] != 0)
                small, big = (a_, b_) if ka.sum() <= kb.sum() else (b_, a_)
                ks_, kb_ = (self.W[:, small] != 0), (self.W[:, big] != 0)
                cand = np.flatnonzero(ks_ & ~kb_ & ((self.W != 0).sum(1) < c.memberships_max))
                n_add = min(int(round(f * ks_.sum())), len(cand))
                add = rng.choice(cand, n_add, replace=False)
                # the partner keeps only as many genes of its own as the smaller program has outside
                # the shared block, so the two have about the same size and their overlap is set by
                # f alone (a dropped gene leaves the partner; it may stay in other programs)
                own = np.flatnonzero(kb_ & ~ks_)
                keep_own = max(int(ks_.sum()) - n_add, 0)
                drop = rng.choice(own, max(min(len(own) - keep_own, len(own)), 0), replace=False)
                self.W[drop, big] = 0.0
                # a shared gene keeps its sign (with prob. shared_sign_agreement) and a similar size
                # in the partner, at full strength (a gene in two programs: at most two loadings)
                w_s = self.W[add, small]
                flip = np.where(rng.random(n_add) < c.shared_sign_agreement, 1.0, -1.0)
                self.W[add, big] = flip * np.sign(w_s) * np.minimum(
                    np.abs(w_s) * rng.lognormal(0.0, c.shared_magnitude_sdlog, n_add), c.w_max)
        mem = self.W != 0
        shared = mem.T.astype(int) @ mem.astype(int)
        np.fill_diagonal(shared, 0)
        for k in range(P):
            self.members.append(np.flatnonzero(mem[:, k]))
            self.partner[k] = mate[k] if mate[k] >= 0 else (int(shared[k].argmax()) if shared[k].max() > 0 else -1)
            self.overlap[k] = float((mem[mem[:, k]].sum(1) >= 2).mean())

    def _activities(self, ci: int, n: int) -> np.ndarray:
        c, rng = self.cfg, self.rng
        if c.activity_noise == "gaussian":
            eps = rng.normal(size=(n, c.n_programs))
        else:
            eps = rng.laplace(scale=1 / np.sqrt(2), size=(n, c.n_programs))   # unit variance
        return self.activity_mean[ci] + self.activity_sd[ci] * eps @ self.activity_chol.T

    def _efficiencies(self, j: int, n: int) -> np.ndarray:
        c, rng = self.cfg, self.rng
        m, k = self.efficiency[j], c.efficiency_concentration
        e = rng.beta(m * k, (1 - m) * k, n)
        e[rng.random(n) < c.p_escape] = 0.0
        return e

    def _log_mu(self, ci: int, a: np.ndarray, s: np.ndarray) -> np.ndarray:
        return self.baseline_context[ci] + np.log(s)[:, None] + (softplus(a) - self._sp0) @ self.W.T

    def _counts(self, log_mu: np.ndarray) -> np.ndarray:
        # guard only: with the caps above no mean comes near it
        mu = np.exp(np.minimum(log_mu, np.log(1e5)))
        r = self.nb_size
        return self.rng.negative_binomial(r, r / (r + mu)).astype(np.int32)

    def context(self, ci: int, n_reference: int = 1000):
        """Cells of context ``ci`` and the truth for each pair.

        Returns ``(counts CSR [cells, genes] int32, target_gene labels,
        lfc [perts, genes], z [perts, P])``. ``lfc`` is the log ratio of expected
        expression (size factors removed) between the pair's cells and the
        controls; ``z`` is the mean program-scale change
        softplus(a + e dh) - softplus(a), so that log-mean shifts are W z per
        cell. Both are computed on one reference sample of ``n_reference``
        control activities shared by every pair (common random numbers), not
        on the simulated cells, so they carry no cell-sampling noise.
        """
        c, rng = self.cfg, self.rng
        blocks, labels = [], []
        for start in range(0, c.n_control_cells, 10_000):       # in chunks: bounded memory
            n = min(10_000, c.n_control_cells - start)
            a = self._activities(ci, n)
            s = rng.lognormal(0, c.size_factor_sdlog, n)
            blocks.append(sp.csr_matrix(self._counts(self._log_mu(ci, a, s))))
            labels += [CONTROL] * n

        ones = np.ones(n_reference)
        a_ref = self._activities(ci, n_reference)
        ctrl_ref = np.log(np.exp(self._log_mu(ci, a_ref, ones)).mean(0))
        lfc = np.zeros((len(self.perts), c.n_genes), np.float32)
        z = np.zeros((len(self.perts), c.n_programs), np.float32)
        for j, g in enumerate(self.perts):
            n = int(self.n_cells[ci, j])
            a = self._activities(ci, n)
            e = self._efficiencies(j, n)
            s = rng.lognormal(0, c.size_factor_sdlog, n)
            lm = self._log_mu(ci, a + e[:, None] * self.dh[ci, j], s)
            lm[:, g] += np.log1p(-np.minimum(e, 1 - 1e-6))      # the target's own knockdown
            blocks.append(sp.csr_matrix(self._counts(lm)))
            labels += [self.genes[g]] * n

            e_ref = self._efficiencies(j, n_reference)
            ap = a_ref + e_ref[:, None] * self.dh[ci, j]
            lm_ref = self._log_mu(ci, ap, ones)
            lm_ref[:, g] += np.log1p(-np.minimum(e_ref, 1 - 1e-6))
            lfc[j] = np.log(np.exp(lm_ref).mean(0)) - ctrl_ref
            z[j] = (softplus(ap) - softplus(a_ref)).mean(0)
        return sp.vstack(blocks, format="csr"), np.array(labels), lfc, z

    def true_effects(self, ci: int, n_reference: int = 1000, seed: int | None = None):
        """The true logFC [perts, genes] and z [perts, programs] of context ``ci``, without cells.

        The same quantities as ``context`` returns, on a reference sample drawn from a separate
        random stream (so calling this never changes the simulated cells); fast enough to check a
        configuration before simulating any cell.
        """
        rng = np.random.default_rng([self.cfg.seed if seed is None else seed, ci, 7919])
        saved, self.rng = self.rng, rng
        try:
            ones = np.ones(n_reference)
            a_ref = self._activities(ci, n_reference)
            ctrl_ref = np.log(np.exp(self._log_mu(ci, a_ref, ones)).mean(0))
            lfc = np.zeros((len(self.perts), self.cfg.n_genes), np.float32)
            z = np.zeros((len(self.perts), self.cfg.n_programs), np.float32)
            for j, g in enumerate(self.perts):
                e_ref = self._efficiencies(j, n_reference)
                ap = a_ref + e_ref[:, None] * self.dh[ci, j]
                lm_ref = self._log_mu(ci, ap, ones)
                lm_ref[:, g] += np.log1p(-np.minimum(e_ref, 1 - 1e-6))
                lfc[j] = np.log(np.exp(lm_ref).mean(0)) - ctrl_ref
                z[j] = (softplus(ap) - softplus(a_ref)).mean(0)
        finally:
            self.rng = saved
        return lfc, z

    def truth(self) -> dict:
        """Everything that defines the data, as arrays (for ``np.savez``)."""
        return dict(
            genes=self.genes, contexts=np.array(self.contexts), perturbations=self.genes[self.perts],
            perturbation_kind=self.pert_kind, W=self.W, V=self.V, edge_contexts=self.edge_contexts,
            edge_factor=self.edge_factor.astype(np.float32), V_context=self.V_context.astype(np.float32),
            n_memberships=(self.W != 0).sum(1),
            activity_mean=self.activity_mean, gate=self.gate, activity_corr=self.activity_corr,
            dh=self.dh, efficiency=self.efficiency, baseline=self.baseline, nb_size=self.nb_size,
            baseline_context=self.baseline_context, baseline_offset=self.baseline_offset,
            activity_sd=self.activity_sd,
            program_w_scale=self.program_w_scale, program_v_scale=self.program_v_scale,
            n_cells=self.n_cells, feedback_scale=self.feedback_scale,
            partner=self.partner, overlap=self.overlap,
        )

    def config_dict(self) -> dict:
        return asdict(self.cfg)

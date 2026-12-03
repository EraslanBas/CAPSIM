"""The simulator: network, contexts, cells and the ground truth."""
import hashlib

import numpy as np
import pytest

from capsim import CONTROL, SimConfig, Simulator


def _small(**kw):
    base = dict(n_genes=600, n_programs=6, program_size=(20, 50), n_contexts=3, n_member_perts=40,
                n_regulator_perts=15, n_null_perts=5, n_control_cells=200, partner_pairs=2,
                cells_median=30, cells_range=(10, 60), seed=1)
    base.update(kw)
    return Simulator(**base)


def test_same_seed_same_simulation_and_keyword_overrides():
    a, b = _small(), _small()
    assert np.array_equal(a.W, b.W) and np.array_equal(a.V_context, b.V_context)
    c = Simulator(_small().cfg, seed=5)
    assert c.cfg.seed == 5 and c.cfg.n_genes == 600


def test_invalid_settings_raise():
    with pytest.raises(ValueError):
        SimConfig(memberships_p=0)
    with pytest.raises(ValueError):
        SimConfig.from_dict({"n_genes": 100, "not_a_setting": 1})
    with pytest.raises(ValueError):
        SimConfig(n_programs=4, partner_pairs=3)


def test_no_context_dependence_when_switched_off():
    sim = _small(edge_context_sdlog=0.0, edge_context_flip=0.0, p_member_context_specific=0.0,
                 p_regulator_context_specific=0.0)
    assert np.array_equal(sim.edge_factor, np.ones_like(sim.edge_factor))
    assert sim.edge_contexts.all()
    assert np.array_equal(sim.V_context, np.broadcast_to(sim.V, sim.V_context.shape))


def test_context_dependent_edges_change_the_effect_but_not_the_programs():
    base, sim = _small(edge_context_sdlog=0.0, edge_context_flip=0.0), _small(edge_context_flip=0.2)
    assert np.array_equal(base.W, sim.W)                       # programs unchanged
    nz = sim.V != 0
    f = sim.edge_factor[:, nz]
    assert (f != 1).all() and not np.allclose(f[0], f[1])      # own factor per edge and context
    assert 0.1 < (f < 0).mean() < 0.3                          # sign reversed with probability 0.2
    assert np.allclose(sim.V_context, sim.V[None] * sim.edge_contexts * sim.edge_factor)
    j = next(j for j, k in enumerate(sim.pert_kind) if k == "member" and (sim.V[:, sim.perts[j]] != 0).any())
    assert not np.allclose(sim.dh[0, j], sim.dh[1, j])         # it reaches the program shifts


def test_geometric_memberships():
    sim = _small(memberships_p=0.5, memberships_max=4, partner_pairs=0)
    k = (sim.W != 0).sum(1)
    k = k[k > 0]
    assert k.max() <= 4 and (k == 1).mean() > (k == 2).mean() > (k == 3).mean()
    sizes = (sim.W != 0).sum(0)
    assert (sizes >= 20).all() and (sizes <= 50).all()          # program sizes kept
    one = _small(memberships_p=1.0, partner_pairs=0)
    assert ((one.W != 0).sum(1) <= 1).all()                     # p = 1: disjoint programs


def test_partner_pairs_are_correlated_programs():
    sim = _small(partner_shared=(0.4, 0.5))
    U = sim.W / np.linalg.norm(sim.W, axis=0)
    C = np.abs(U.T @ U)
    pairs = [(k, int(sim.partner[k])) for k in range(6) if sim.partner_shared_[k] > 0 and k < sim.partner[k]]
    assert len(pairs) == 2
    others = [C[a, b] for a in range(6) for b in range(a + 1, 6) if (a, b) not in pairs]
    assert min(C[a, b] for a, b in pairs) > 2 * max(others)


def test_member_edges_can_be_context_specific():
    sim = _small(p_member_context_specific=1.0)
    member = np.isin(np.arange(sim.cfg.n_genes), sim.perts[sim.pert_kind == "member"])
    has = sim.V[:, member] != 0
    present = sim.edge_contexts[:, :, member][:, has]
    assert has.sum() > 0
    assert (present.any(0) & ~present.all(0)).all()          # in some contexts, never all or none


def test_every_program_on_somewhere():
    sim = _small(p_on=0.1, n_always_on=0, min_contexts_on=2)
    assert ((sim.gate > 0.5).sum(0) >= 2).all()


def test_context_cells_and_truth():
    sim = _small()
    counts, labels, lfc, z = sim.context(0)
    assert counts.shape == (len(labels), sim.cfg.n_genes)
    assert (labels == CONTROL).sum() == sim.cfg.n_control_cells
    for j, g in enumerate(sim.perts):
        assert (labels == sim.genes[g]).sum() == sim.n_cells[0, j]
    assert lfc.shape == (len(sim.perts), sim.cfg.n_genes) and z.shape == (len(sim.perts), sim.cfg.n_programs)
    # the knocked-down gene goes down, the nulls move nothing else
    assert (lfc[np.arange(len(sim.perts)), sim.perts] < 0).all()
    null = np.flatnonzero(sim.pert_kind == "null")
    assert np.abs(z[null]).max() == 0


def test_true_effects_do_not_change_the_cells():
    a, b = _small(), _small()
    a.true_effects(0, 100)
    ca, cb = a.context(1)[0], b.context(1)[0]
    assert (ca != cb).nnz == 0


def test_activity_sd_per_context():
    with pytest.raises(ValueError):
        SimConfig(n_contexts=3, activity_sd=[0.5, 0.5])
    with pytest.raises(ValueError):
        SimConfig(activity_sd=-0.1)
    # one value repeated per context is the same simulation as the one value
    a, b = _small(), _small(activity_sd=[0.5, 0.5, 0.5])
    assert (a.context(0)[0] != b.context(0)[0]).nnz == 0
    # each context gets its own spread of control activities
    sim = _small(activity_sd=[0.1, 0.5, 2.0])
    sd = [sim._activities(ci, 4000).std(0).mean() for ci in range(3)]
    assert np.allclose(sd, [0.1, 0.5, 2.0], rtol=0.1)


def test_context_baselines_change_expression_not_effects():
    base, sim = _small(), _small(context_baseline_share=0.5, context_baseline_sd=1.0)
    assert np.array_equal(base.baseline_context, np.broadcast_to(base.baseline, base.baseline_context.shape))
    # nothing else of the ground truth changes
    for k in ("W", "V_context", "dh", "baseline", "n_cells", "efficiency"):
        assert np.array_equal(getattr(base, k), getattr(sim, k))
    moved = (sim.baseline_offset != 0).any(0)
    assert 0.4 < moved.mean() < 0.6
    assert np.allclose(sim.baseline_offset.sum(0), 0)          # centred: b_g stays the average
    # the offsets cancel from every true effect, but change the cells
    lb, zb = base.true_effects(1, 200)
    ls, zs = sim.true_effects(1, 200)
    assert np.allclose(lb, ls, atol=1e-5) and np.array_equal(zb, zs)
    assert (base.context(0)[0] != sim.context(0)[0]).nnz > 0
    # only genes in no program
    np_ = _small(context_baseline_share=1.0, context_baseline_genes="no_program")
    in_prog = (np_.W != 0).any(1)
    assert not (np_.baseline_offset[:, in_prog] != 0).any() and (np_.baseline_offset[:, ~in_prog] != 0).all()


def test_per_program_scales():
    base = _small()
    assert np.array_equal(base.program_w_scale, np.ones(6)) and np.array_equal(base.program_v_scale, np.ones(6))
    sim = _small(program_w_scale_sdlog=0.5, program_v_scale_sdlog=0.5)
    s, t = sim.program_w_scale, sim.program_v_scale
    assert np.ptp(s) > 0 and np.ptp(t) > 0
    # each program's loadings and edges are the unscaled ones times its own factor
    assert np.allclose(sim.W, base.W * s[None]) and np.allclose(sim.V, base.V * t[:, None])
    assert np.array_equal(sim.W != 0, base.W != 0) and np.array_equal(sim.edge_contexts, base.edge_contexts)
    # the angles between programs and every other draw stay the same
    U0, U1 = base.W / np.linalg.norm(base.W, axis=0), sim.W / np.linalg.norm(sim.W, axis=0)
    assert np.allclose(np.abs(U0.T @ U0), np.abs(U1.T @ U1))
    assert np.array_equal(base.edge_factor, sim.edge_factor) and np.array_equal(base.n_cells, sim.n_cells)
    with pytest.raises(ValueError):
        SimConfig(program_v_scale_sdlog=-1)


def test_default_ground_truth_is_stable():
    """The defaults reproduce the documentation's example data set (sim2_ctxdep_2k).

    Fingerprinted on the discrete structure and on values rounded to 6 decimals, so that
    last-bit differences between BLAS builds do not matter.
    """
    sim = Simulator()
    h = hashlib.sha256()
    for x in (sim.W != 0, sim.V != 0, sim.edge_contexts, sim.gate > 0.5, sim.perts,
              np.round(sim.W, 6), np.round(sim.V, 6), np.round(sim.edge_factor, 6)):
        h.update(np.ascontiguousarray(x).tobytes())
    assert h.hexdigest()[:16] == EXPECTED_DEFAULT_HASH
    # the program shifts go through BLAS: compared with a tolerance
    assert np.isclose(np.abs(sim.dh).sum(), EXPECTED_DH_ABS_SUM, rtol=1e-9)


EXPECTED_DEFAULT_HASH = "0f1a4a45a7e17eb9"
EXPECTED_DH_ABS_SUM = 1910.9268710378442

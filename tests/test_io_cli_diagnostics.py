"""Writing to disk, the command line and the diagnostics."""
import json

import numpy as np
import pytest

from capsim import Simulator
from capsim.cli import main
from capsim.diagnostics import describe, program_similarity, summary

SMALL = ["n_genes=600", "n_programs=6", "[20,50]", "n_contexts=2", "n_member_perts=40",
         "n_regulator_perts=15", "n_null_perts=5", "n_control_cells=100", "partner_pairs=2",
         "cells_median=20", "[10,40]"]
SMALL[2] = "program_size=" + SMALL[2]
SMALL[-1] = "cells_range=" + SMALL[-1]


def test_program_similarity_of_disjoint_and_identical_programs():
    W = np.zeros((6, 3))
    W[:3, 0] = W[:3, 1] = 1.0
    W[3:, 2] = 2.0
    cos, jac = program_similarity(W)
    assert np.isclose(cos[0, 1], 1) and np.isclose(jac[0, 1], 1)
    assert cos[0, 2] == 0 and jac[0, 2] == 0


def test_describe_runs_and_reports_the_pairs():
    sim = Simulator(n_genes=600, n_programs=6, program_size=(20, 50), n_contexts=3, n_member_perts=40,
                    n_regulator_perts=15, n_null_perts=5, partner_pairs=2)
    d = describe(sim, n_reference=50)
    assert d["perturbations"]["members"] == 40
    assert len(d["contexts"]["programs_on_per_context"]) == 3
    assert 0 <= d["effects"]["pairs_moving_no_gene"] <= 1
    assert "similarity" in summary(d)


def test_cli_defaults_and_describe(capsys):
    main(["defaults"])
    d = json.loads(capsys.readouterr().out)
    assert d["n_genes"] == 2000
    main(["describe", "--no-effects", "--set", *SMALL])
    assert "programs:" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        main(["describe", "--set", "no_such_setting=1"])


def test_cli_simulate_writes_the_layout(tmp_path):
    pytest.importorskip("anndata")
    import anndata as ad
    main(["simulate", str(tmp_path / "s"), "--set", *SMALL])
    out = tmp_path / "s"
    cfg = json.loads((out / "config.json").read_text())
    assert cfg["n_genes"] == 600 and tuple(cfg["program_size"]) == (20, 50)
    a = ad.read_h5ad(out / "ctx1" / "ctx1.h5ad")
    assert a.n_vars == 600 and "counts" in a.layers and "target_gene" in a.obs
    t = np.load(out / "truth_ctx2.npz")
    assert t["lfc"].shape == (60, 600)

# CAPSIM — a Context-Aware Perturbation Simulator

CAPSIM simulates single-cell perturbation screens (Perturb-seq) in several contexts, with a known
ground truth network. A perturbation moves a few gene programs, and a program moves its genes; the programs
are the same in every context, while program activities and perturbation effects depend on it
(gating, context-dependent edge strengths and signs, rewiring).

```bash
git clone https://github.com/EraslanBas/CAPSIM.git && cd CAPSIM
pip install -e ".[io]"
capsim describe                      # properties of the default configuration, in seconds
capsim simulate out/my_screen        # one h5ad per context + ground truth + config
```

```python
from capsim import Simulator
sim = Simulator(n_genes=1000, partner_pairs=3)
counts, labels, lfc, z = sim.context(0)
```

**Documentation: <https://eraslanbas.github.io/CAPSIM/>**, in particular the
[quickstart](https://eraslanbas.github.io/CAPSIM/quickstart.html) and the
[recipes](https://eraslanbas.github.io/CAPSIM/recipes.html) (which settings give which
properties). Build it locally with `pip install -r docs/requirements.txt && make -C docs html`.

Tests: `pip install -e ".[dev]" && pytest`.

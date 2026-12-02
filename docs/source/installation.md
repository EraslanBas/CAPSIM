# Installation

CAPSIM needs Python 3.10 or newer. The simulator itself depends only on NumPy and SciPy; writing
h5ad files needs `anndata` and `pandas`.

```bash
git clone https://github.com/EraslanBas/CAPSIM.git
cd CAPSIM
pip install -e ".[io]"          # simulator + h5ad output (what `capsim simulate` needs)
```

| extra | adds | for |
|---|---|---|
| (none) | `numpy`, `scipy` | the simulator in Python, `capsim describe`, `capsim defaults` |
| `io` | `anndata`, `pandas` | `capsim simulate`, `capsim.io` |
| `docs` | `sphinx`, `pydata-sphinx-theme`, `myst-parser` | building this documentation |
| `dev` | `pytest`, `anndata`, `pandas` | running the tests |

Check the installation:

```bash
capsim describe --no-effects     # prints the properties of the default configuration
pytest                           # in the repository: the test suite (about 5 seconds)
```

## Building this documentation

```bash
pip install -r docs/requirements.txt
python scripts/make_settings.py   # docs/source/settings.md from SimConfig
python scripts/make_recipes.py    # docs/source/recipes.md and examples/*.json, measured
make -C docs html                 # -> docs/_build/html/index.html
```

The site is rebuilt and published to GitHub Pages on every push to `main`
(`.github/workflows/docs.yml`).

:::{admonition} Speed
:class: note
`capsim describe` runs many small matrix products; on machines with many cores it limits the
BLAS threads to 8 while measuring the effects (through `threadpoolctl`, when installed), which
is much faster than using all cores. For `capsim simulate`, set `OMP_NUM_THREADS` yourself if
it is slow.
:::

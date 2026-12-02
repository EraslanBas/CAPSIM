"""CAPSIM: a Context-Aware Perturbation Simulator.

    from capsim import Simulator
    sim = Simulator(n_genes=1000)                # defaults, one setting changed
    counts, labels, lfc, z = sim.context(0)      # cells and true effects of the first context
"""

from .simulator import CONTROL, SimConfig, Simulator

__all__ = ["CONTROL", "SimConfig", "Simulator"]
__version__ = "0.1.0"

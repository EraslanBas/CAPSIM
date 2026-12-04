# Control-cell heterogeneity

**Parameter:** `activity_sd`, how much the control cells of a context vary from cell to cell.
One value sets it for all contexts; a list sets it per context.

```python
from capsim import Simulator

sim = Simulator(activity_sd=2.0)                              # every context
sim = Simulator(activity_sd=[0.1, 0.5, 1.0, 2.0, 3.0])        # one value per context
```

The 5 default contexts, simulated with five values of `activity_sd` (controls only, coloured by
context):

![UMAPs](img/heterogeneity_umaps.png)

Low values give one tight blob per context; high values spread the controls until the contexts
overlap.

Made by `scripts/make_heterogeneity.py`.

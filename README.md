# stochastic-chemical-reaction-simulator

A modular implementation of the exact direct-method Gillespie Stochastic Simulation Algorithm (SSA).

## Installation

```bash
python -m venv .venv
# Windows PowerShell:
.venv\Scripts\Activate.ps1
# macOS/Linux:
source .venv/bin/activate

python -m pip install -e ".[dev]"
```

## Quick start

```python
from stochchem import Reaction, ReactionNetwork, simulate

network = ReactionNetwork([
    Reaction({"A": 1, "B": 1}, {"C": 1}, rate=1.0, name="R1")
])

result = simulate(network, {"A": 100, "B": 100, "C": 0},
                  t_max=10.0, seed=42)

print(result["A"])
print(result.events, result.stopped_by)
```

## Reaction convention

The implementation uses the combinatorial mass-action propensity

`a_mu(n) = c_mu * product(comb(n_i, nu_i))`.

Thus `A + B -> C` has propensity `c*A*B`, while `A + A -> B` has propensity `c*A*(A-1)/2`. Keep the kinetic-constant convention consistent with the model being reproduced.

## Current scope

- Generic reaction definitions and stoichiometric updates.
- Exact direct-method SSA.
- Reproducible random seeds.
- Event recording controls.
- Ensemble means on a common time grid.
- Trajectory and mean plots.

Before using the simulator for a scientific report, validate rate-constant conventions and compare selected cases against analytical expectations or published reference results.

# Stochastic Chemical Reaction Simulator

[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

A modular Python implementation of the **direct-method Gillespie Stochastic Simulation Algorithm (SSA)** for simulating well-mixed stochastic chemical reaction networks.

The project provides reusable reaction and network abstractions, exact event-driven simulation, reproducible random-number generation, ensemble averages, plotting helpers, and a small test suite.

> **Scientific scope:** the implementation is a general-purpose starting point for discrete-state reaction networks. Rate constants must be defined consistently with the propensity convention documented below. The Lotka example currently treats one population as a fixed reservoir; it is not a fully dynamic three-species Lotka model.

## Contents

- [Features](#features)
- [The Gillespie SSA](#the-gillespie-ssa)
- [Reaction propensity convention](#reaction-propensity-convention)
- [Project structure](#project-structure)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Running the examples](#running-the-examples)
- [Running tests](#running-tests)
- [Code architecture](#code-architecture)
- [Simulation output](#simulation-output)
- [Scientific assumptions and limitations](#scientific-assumptions-and-limitations)
- [Author](#author)

## Features

- Define reactions using reactant and product stoichiometries.
- Build networks containing any number of species and reaction channels.
- Calculate combinatorial mass-action propensities.
- Simulate reaction events with the direct Gillespie SSA.
- Set a random seed for reproducible trajectories.
- Control how often states are recorded.
- Estimate mean population trajectories over multiple independent simulations.
- Plot individual trajectories and ensemble means.
- Run a small automated test suite with pytest.

## The Gillespie SSA

The Gillespie Stochastic Simulation Algorithm describes the time evolution of a well-mixed system in which reaction events occur randomly.

For a system with state vector

\[
\mathbf{n}(t) = (n_1(t), n_2(t), \ldots, n_S(t)),
\]

each component represents the integer population of one chemical species. Each reaction channel \(\mu\) has a propensity \(a_\mu(\mathbf{n})\), which is the instantaneous probability rate of that reaction occurring in the current state.

The total propensity is

\[
a_0(\mathbf{n}) = \sum_{\mu=1}^{M} a_\mu(\mathbf{n}).
\]

At each iteration, the direct method performs two random draws:

1. **Waiting time:** draw the time until the next event from an exponential distribution,

   \[
   \tau = -\frac{\ln(U_1)}{a_0},
   \]

   where \(U_1\) is uniformly distributed between 0 and 1.

2. **Reaction selection:** choose reaction channel \(\mu\) with probability

   \[
   P(\mu \mid \mathbf{n}) = \frac{a_\mu(\mathbf{n})}{a_0(\mathbf{n})}.
   \]

The selected reaction updates the populations according to its stoichiometric changes. The process is repeated until the requested final time is reached, no reaction is enabled, or the maximum number of events is reached.

If the total propensity is zero, no reaction can occur and the simulation stops with the reason `no_enabled_reactions`.

## Reaction propensity convention

For reaction channel \(\mu\), let \(\nu_{i\mu}\) be the number of molecules of species \(i\) required as reactants. This implementation uses the combinatorial propensity

\[
a_\mu(\mathbf{n}) =
c_\mu \prod_i \binom{n_i}{\nu_{i\mu}},
\]

where \(c_\mu\) is the rate parameter supplied to the `Reaction` object.

Examples:

| Reaction | Propensity used by this project |
|---|---|
| \(A \rightarrow B\) | \(c A\) |
| \(A+B \rightarrow C\) | \(c A B\) |
| \(2A \rightarrow B\) | \(c \binom{A}{2} = c A(A-1)/2\) |
| \(A+2B \rightarrow C\) | \(c A\binom{B}{2}\) |

This convention matters: some references define macroscopic rate constants with additional factorial or volume factors. Before comparing simulations with a paper, an ODE model, or another software package, verify that both use the same definition of the stochastic rate constant.

## Project structure

```text
stochastic-chemical-reaction-simulator/
├── examples/
│   ├── basic_reactions.py
│   └── lotka.py
├── src/
│   └── stochchem/
│       ├── __init__.py
│       ├── reaction.py
│       ├── network.py
│       ├── simulator.py
│       ├── ensemble.py
│       └── plotting.py
├── tests/
│   └── test_simulator.py
├── .gitignore
├── pyproject.toml
├── README.md
└── README.fr.md
```

## Installation

Python **3.10 or later** is required.

Create a virtual environment:

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
```

On macOS or Linux:

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Install the project and its development dependency:

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

The runtime dependencies are:

- **NumPy**: numerical arrays, cumulative propensities, and random-number generation.
- **Matplotlib**: trajectory and ensemble plots.

The optional development dependency is **pytest**, used for tests.

## Quick start

The following example simulates the reaction \(A+B\rightarrow C\):

```python
from stochchem import Reaction, ReactionNetwork, simulate
from stochchem.plotting import plot_trajectory

# Define one reaction channel.
reaction = Reaction(
    reactants={"A": 1, "B": 1},
    products={"C": 1},
    rate=1.0,
    name="A + B -> C",
)

# Assemble the reaction network.
network = ReactionNetwork([reaction])

# Run one stochastic trajectory.
result = simulate(
    network,
    initial_state={"A": 30, "B": 30, "C": 0},
    t_max=2.0,
    seed=42,
    record_every=1,
)

print("Number of events:", result.events)
print("Stopping reason:", result.stopped_by)
print("Final A population:", result["A"][-1])

plot_trajectory(result, title="A + B -> C")
```

The seed makes the trajectory reproducible for the same software environment and implementation.

## Running the examples

From the repository root, after installation:

```bash
python examples/basic_reactions.py
python examples/lotka.py
```

The scripts save figures in the current working directory:

- `A_B_to_C.png`: one trajectory for \(A+B\rightarrow C\).
- `lotka.png`: one trajectory for the reduced Lotka-style example.

### Lotka example: important modelling note

The example uses three tracked species, `Y1`, `Y2`, and `Z`, and the reactions:

- \(Y1\rightarrow 2Y1\), with rate parameter 10;
- \(Y1+Y2\rightarrow 2Y2\), with rate parameter 0.01;
- \(Y2\rightarrow Z\), with rate parameter 10.

The first reaction represents \(X+Y1\rightarrow 2Y1\) after treating \(X\) as a fixed reservoir and absorbing its constant abundance into the first rate parameter. Consequently, \(X\) is not simulated and does not change. To model the fully dynamic Lotka system, include \(X\) as an explicit species and implement all reaction channels with their intended stoichiometry and propensity constants.

## Running tests

Run the test suite from the repository root:

```bash
python -m pytest -v
```

The current tests cover:

- completion of the \(A+B\rightarrow C\) reaction in a sufficiently long simulation;
- a unimolecular \(A\rightarrow B\) reaction;
- the requirement for two molecules in the dimerisation reaction \(2A\rightarrow B\), including its combinatorial propensity.

These tests are useful regression checks, but they do not constitute a complete validation of every possible reaction network or numerical edge case.

## Code architecture

The package is located in `src/stochchem/`. Each module has one main responsibility.

### 1. `reaction.py` — defining a reaction

The `Reaction` dataclass stores:

- `reactants`: species and their required stoichiometric coefficients;
- `products`: species and their product coefficients;
- `rate`: the non-negative rate parameter \(c_\mu\);
- `name`: a descriptive reaction name.

Its `propensity(state)` method evaluates the combinatorial propensity. If the state does not contain enough reactant molecules, the propensity is zero. Its `net_change()` method calculates the population change for each species after the reaction.

For example, for \(2A\rightarrow B\), the net changes are \(\Delta A=-2\) and \(\Delta B=+1\).

### 2. `network.py` — assembling the reaction network

The `ReactionNetwork` class groups reaction channels into one model.

- `species` returns the sorted list of species appearing in the network.
- `validate_state(...)` checks the initial populations and fills omitted network species with zero.
- `propensities(...)` calculates the propensity of every reaction and returns a NumPy array.
- `apply(...)` applies a selected reaction after checking that enough reactant molecules are available.

This separates the chemical model from the simulation algorithm.

### 3. `simulator.py` — running one Gillespie trajectory

The `simulate(...)` function implements the direct SSA loop:

1. Validate the time limit, event limit, recording interval, and initial state.
2. Calculate every reaction propensity and their sum.
3. Stop if no reaction is enabled.
4. Draw the exponentially distributed waiting time.
5. Stop if the next event would occur after `t_max`.
6. Select a reaction according to its relative propensity.
7. Update the state and increment the event count.
8. Record the state according to `record_every`.

The function returns a `SimulationResult` containing the recorded times, population arrays, number of executed events, and stopping reason.

### 4. `ensemble.py` — averaging independent trajectories

A single SSA trajectory is stochastic and may differ from another trajectory with the same initial conditions. `simulate_ensemble(...)` runs multiple independent simulations with child random seeds generated from a NumPy `SeedSequence`.

Each trajectory is evaluated on a common time grid using a right-continuous, piecewise-constant interpretation of the SSA path. The function returns:

- the common time grid;
- the mean population of each species at every grid point.

The ensemble mean is an estimate of the expected population, not a deterministic trajectory followed by every individual simulation.

### 5. `plotting.py` — visualising results

- `plot_trajectory(...)` draws each species as a step function, which reflects the piecewise-constant populations between reaction events.
- `plot_means(...)` draws the mean population curves returned by `simulate_ensemble`.

Both functions can optionally save the figure using `save_path` and return the Matplotlib figure and axes.

### 6. `__init__.py` — public package interface

This file exposes the main classes and functions so they can be imported directly:

```python
from stochchem import Reaction, ReactionNetwork, SimulationResult, simulate, simulate_ensemble
```

### 7. `pyproject.toml` — package configuration

This file defines the build backend, package metadata, minimum Python version, runtime dependencies, optional development dependencies, source layout, and pytest configuration.

### 8. `tests/test_simulator.py` — regression tests

The tests check selected expected behaviours of reaction propensities and simulation outcomes. They help detect regressions when the implementation changes.

## Simulation output

A `SimulationResult` provides:

| Attribute | Meaning |
|---|---|
| `result.time` | Times at which states were recorded |
| `result.populations` | Dictionary mapping each species to its recorded population array |
| `result["A"]` | Convenient access to the recorded population array for species A |
| `result["t"]` | Convenient access to the recorded time array |
| `result.events` | Number of reaction events executed |
| `result.stopped_by` | Stopping reason: `t_max`, `no_enabled_reactions`, or `max_events` |

The `record_every` parameter controls storage frequency, not reaction frequency: the algorithm still simulates every event. The initial state and final simulated state are retained.

For ensemble simulations:

```python
from stochchem import Reaction, ReactionNetwork, simulate_ensemble
from stochchem.plotting import plot_means

network = ReactionNetwork([
    Reaction({"A": 1}, {"B": 1}, rate=0.5, name="A -> B")
])

time, means = simulate_ensemble(
    network,
    initial_state={"A": 100, "B": 0},
    t_max=10.0,
    n_simulations=500,
    n_points=201,
    seed=123,
)

plot_means(time, means, title="Ensemble mean: A -> B")
```

## Scientific assumptions and limitations

- The model represents integer molecule populations in a well-mixed system.
- Reaction events are simulated as discrete stochastic events using the direct SSA.
- Propensities follow the combinatorial convention described above.
- The current tests cover only a small selection of reaction types.
- The Lotka example fixes the reservoir species rather than simulating its population.
- No spatial diffusion, compartment model, delayed reaction, parameter inference, or automatic conversion from macroscopic kinetic constants is currently implemented.
- For scientific use, validate units and rate-constant conventions, test conservation laws where applicable, compare simple systems with analytical results, and assess ensemble convergence.

## Author

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)

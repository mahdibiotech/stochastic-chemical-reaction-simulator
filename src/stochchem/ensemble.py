import numpy as np
from .network import ReactionNetwork
from .simulator import simulate


def simulate_ensemble(network, initial_state, t_max, n_simulations=1000,
                      n_points=501, seed=0, max_events=10_000_000):
    """Estimate mean populations on a common time grid using right-continuous SSA paths."""
    if n_simulations < 1 or n_points < 2:
        raise ValueError("n_simulations must be >= 1 and n_points >= 2.")
    grid = np.linspace(0.0, t_max, n_points)
    sums = {species: np.zeros(n_points, dtype=float) for species in network.species}

    seed_sequence = np.random.SeedSequence(seed)
    child_seeds = seed_sequence.spawn(n_simulations)

    for child in child_seeds:
        result = simulate(
            network, initial_state, t_max,
            seed=int(child.generate_state(1)[0]),
            max_events=max_events,
            record_every=1,
        )
        indices = np.searchsorted(result.time, grid, side="right") - 1
        indices = np.maximum(indices, 0)
        for species in network.species:
            sums[species] += result.populations[species][indices]

    return grid, {species: values / n_simulations for species, values in sums.items()}

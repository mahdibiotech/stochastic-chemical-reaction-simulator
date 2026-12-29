from dataclasses import dataclass
import numpy as np
from .network import ReactionNetwork


@dataclass
class SimulationResult:
    time: np.ndarray
    populations: dict[str, np.ndarray]
    events: int
    stopped_by: str

    def __getitem__(self, species: str):
        if species == "t":
            return self.time
        return self.populations[species]


def simulate(
    network: ReactionNetwork,
    initial_state: dict[str, int],
    t_max: float,
    seed: int | None = None,
    max_events: int = 10_000_000,
    record_every: int = 1,
) -> SimulationResult:
    """Run the exact direct-method Gillespie SSA.

    The state is recorded initially and then every `record_every` events.
    The final state is always recorded, including when the event limit is reached.
    """
    if t_max < 0:
        raise ValueError("t_max must be non-negative.")
    if max_events < 0:
        raise ValueError("max_events must be non-negative.")
    if record_every < 1:
        raise ValueError("record_every must be at least 1.")

    rng = np.random.default_rng(seed)
    state = network.validate_state(initial_state)
    t = 0.0
    times = [t]
    records = {species: [count] for species, count in state.items()}
    events = 0
    stopped_by = "t_max"

    while t < t_max and events < max_events:
        a = network.propensities(state)
        if not np.all(np.isfinite(a)) or np.any(a < 0):
            raise ValueError("Propensities must be finite and non-negative.")
        a0 = float(a.sum())
        if a0 == 0.0:
            stopped_by = "no_enabled_reactions"
            break

        # Exponential waiting time, numerically equivalent to -log(U)/a0.
        u1 = max(float(rng.random()), np.finfo(float).tiny)
        tau = -np.log(u1) / a0
        if t + tau > t_max:
            break

        threshold = float(rng.random()) * a0
        reaction_index = int(np.searchsorted(np.cumsum(a), threshold, side="right"))
        reaction_index = min(reaction_index, len(network.reactions) - 1)

        network.apply(state, reaction_index)
        t += tau
        events += 1

        if events % record_every == 0:
            times.append(t)
            for species in state:
                records[species].append(state[species])

    if events >= max_events and t < t_max:
        stopped_by = "max_events"

    # Ensure the last event state is not lost when events is not a multiple of record_every.
    if len(times) == 1 or times[-1] != t:
        times.append(t)
        for species in state:
            records[species].append(state[species])

    return SimulationResult(
        time=np.asarray(times, dtype=float),
        populations={species: np.asarray(values, dtype=np.int64)
                     for species, values in records.items()},
        events=events,
        stopped_by=stopped_by,
    )

from dataclasses import dataclass
from typing import Mapping, Sequence
import numpy as np
from .reaction import Reaction


@dataclass
class ReactionNetwork:
    reactions: Sequence[Reaction]

    @property
    def species(self) -> list[str]:
        names = set()
        for reaction in self.reactions:
            names.update(reaction.reactants)
            names.update(reaction.products)
        return sorted(names)

    def validate_state(self, initial_state: Mapping[str, int]) -> dict[str, int]:
        unknown = set(initial_state) - set(self.species)
        if unknown:
            raise ValueError(f"Unknown species in initial state: {sorted(unknown)}")
        state = {name: int(initial_state.get(name, 0)) for name in self.species}
        for name, count in state.items():
            if count < 0 or count != initial_state.get(name, 0):
                raise ValueError(f"Population for {name} must be a non-negative integer.")
        return state

    def propensities(self, state: Mapping[str, int]) -> np.ndarray:
        return np.asarray([reaction.propensity(state) for reaction in self.reactions], dtype=float)

    def apply(self, state: dict[str, int], reaction_index: int) -> None:
        reaction = self.reactions[reaction_index]
        # Check reactants before changing the state.
        for species, required in reaction.reactants.items():
            if state.get(species, 0) < required:
                raise RuntimeError(f"Reaction {reaction.name} selected without enough {species}.")
        for species, delta in reaction.net_change().items():
            state[species] = state.get(species, 0) + delta
            if state[species] < 0:
                raise RuntimeError(f"Negative population produced for {species}.")

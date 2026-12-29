from dataclasses import dataclass
from math import comb
from typing import Mapping


@dataclass(frozen=True)
class Reaction:
    """A mass-action reaction with integer stoichiometric coefficients.

    Example:
        Reaction({"A": 1, "B": 1}, {"C": 1}, rate=1.0, name="R1")
        Reaction({"A": 2}, {"B": 1}, rate=1.0, name="dimerisation")
    """
    reactants: Mapping[str, int]
    products: Mapping[str, int]
    rate: float
    name: str = "reaction"

    def __post_init__(self):
        if self.rate < 0:
            raise ValueError("The rate constant must be non-negative.")
        for side_name, side in (("reactants", self.reactants), ("products", self.products)):
            for species, coefficient in side.items():
                if not isinstance(species, str) or not species:
                    raise ValueError(f"Invalid species name in {side_name}.")
                if not isinstance(coefficient, int) or coefficient < 0:
                    raise ValueError(f"Stoichiometric coefficients must be non-negative integers ({species}).")

    def propensity(self, state: Mapping[str, int]) -> float:
        """Compute a(n) = rate * product(comb(n_i, nu_i))."""
        value = float(self.rate)
        for species, required in self.reactants.items():
            available = state.get(species, 0)
            if available < required:
                return 0.0
            value *= comb(available, required)
        return value

    def net_change(self) -> dict[str, int]:
        change = {}
        for species in set(self.reactants) | set(self.products):
            delta = self.products.get(species, 0) - self.reactants.get(species, 0)
            if delta:
                change[species] = delta
        return change

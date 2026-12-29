from stochchem import Reaction, ReactionNetwork, simulate
from stochchem.plotting import plot_trajectory

# Lotka model in the three-species representation used in the previous code:
# Y1 -> 2 Y1 is represented as Y1 -> Y1 + Y1, etc.
# X is treated as a fixed reservoir and is absorbed into c1X.
network = ReactionNetwork([
    Reaction({"Y1": 1}, {"Y1": 2}, rate=10.0, name="R1: X + Y1 -> 2Y1"),
    Reaction({"Y1": 1, "Y2": 1}, {"Y2": 2}, rate=0.01, name="R2: Y1 + Y2 -> 2Y2"),
    Reaction({"Y2": 1}, {"Z": 1}, rate=10.0, name="R3: Y2 -> Z"),
])

result = simulate(network, {"Y1": 1000, "Y2": 1000, "Z": 0},
                  t_max=30.0, seed=14, record_every=1)
plot_trajectory(result, "Lotka model", "lotka.png")

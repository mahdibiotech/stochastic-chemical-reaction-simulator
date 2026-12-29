from stochchem import Reaction, ReactionNetwork, simulate
from stochchem.plotting import plot_trajectory

# A + B -> C
network = ReactionNetwork([
    Reaction({"A": 1, "B": 1}, {"C": 1}, rate=1.0, name="R1")
])

result = simulate(
    network,
    initial_state={"A": 30, "B": 30, "C": 0},
    t_max=2.0,
    seed=42,
    record_every=1,
)
print(f"Events: {result.events}; stop reason: {result.stopped_by}")
plot_trajectory(result, "A + B -> C", "A_B_to_C.png")

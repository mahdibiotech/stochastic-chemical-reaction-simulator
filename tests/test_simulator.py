from stochchem import Reaction, ReactionNetwork, simulate


def test_a_plus_b_to_c_conserves_expected_total():
    network = ReactionNetwork([
        Reaction({"A": 1, "B": 1}, {"C": 1}, 1.0, "R1")
    ])
    result = simulate(network, {"A": 5, "B": 5, "C": 0},
                      t_max=100.0, seed=3)
    assert result["A"][-1] == 0
    assert result["B"][-1] == 0
    assert result["C"][-1] == 5


def test_unimolecular_reaction():
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, 1.0)])
    result = simulate(network, {"A": 10, "B": 0}, t_max=100.0, seed=1)
    assert result["A"][-1] == 0
    assert result["B"][-1] == 10


def test_dimerisation_requires_two_molecules():
    reaction = Reaction({"A": 2}, {"B": 1}, 1.0)
    assert reaction.propensity({"A": 1, "B": 0}) == 0.0
    assert reaction.propensity({"A": 4, "B": 0}) == 6.0

"""The nodes that start recovered are in R, and not in S, from the first time."""
import networkx as nx
import numpy as np

import EoN

G = nx.fast_gnp_random_graph(60, 0.1, seed=1)
infecteds, recovereds = [0, 1, 2], list(range(10, 30))


def simulations(**options):
    options.update(initial_infecteds=infecteds, initial_recovereds=recovereds)
    yield EoN.fast_SIR(G, 1., 1., **options)
    yield EoN.Gillespie_SIR(G, 1., 1., **options)
    yield EoN.basic_discrete_SIR(G, 0.5, **options)
    yield EoN.discrete_SIR(G, lambda u, v: True, (), **options)
    yield EoN.fast_nonMarkov_SIR(G, trans_time_fxn=lambda u, v: 0.5,
                                 rec_time_fxn=lambda u: 1., **options)


def test_numbers():
    for t, S, I, R in simulations():
        assert (S[0], I[0], R[0]) == (37, 3, 20)
        assert np.all(S + I + R == 60)
        assert I[-1] == 0


def test_history():
    for simulation in simulations(return_full_data=True):
        for node in recovereds:
            times, statuses = simulation.node_history(node)
            assert list(times) == [0] and list(statuses) == ['R']
        S, I, R = simulation.S(), simulation.I(), simulation.R()
        assert (S[0], I[0], R[0]) == (37, 3, 20)
        assert np.all(S + I + R == 60)

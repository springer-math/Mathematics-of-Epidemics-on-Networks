"""The super compact pairwise model has the same solution as other models in these networks."""
import networkx as nx
import numpy as np

import EoN

options = dict(rho=0.05, tmax=10, tcount=21)


def test_two_degrees():
    # two degrees have only one possible distribution for each average, so the
    # approximation of the model is exact
    G = nx.complete_bipartite_graph(4, 6)
    result = EoN.SIS_super_compact_pairwise_from_graph(G, 0.3, 1., **options)
    expected = EoN.SIS_compact_pairwise_from_graph(G, 0.3, 1., **options)
    assert np.allclose(result, expected, atol=1e-5)


def test_one_degree():
    G = nx.random_regular_graph(4, 50, seed=1)
    result = EoN.SIS_super_compact_pairwise_from_graph(G, 0.5, 1., **options)
    expected = EoN.SIS_homogeneous_pairwise_from_graph(G, 0.5, 1., **options)
    assert np.allclose(result, expected, atol=1e-5)


def test_initial_edges():
    G = nx.barbell_graph(6, 4)
    t, S, I, SS, SI, II = EoN.SIS_super_compact_pairwise_from_graph(G, 0.3, 1., return_full_data=True, **options)
    assert np.allclose(SS + 2*SI + II, 2*G.size())
    assert np.isclose(II[0], 0.05**2*2*G.size())

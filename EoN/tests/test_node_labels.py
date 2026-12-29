"""The simulations work with any kind of node: tuples, strings or a mixture."""
import networkx as nx
import numpy as np

import EoN


def graphs():
    grid = nx.grid_2d_graph(5, 5)
    names = {node: str(node) for node in grid}
    mixed = {node: str(node) if node[0] % 2 else node[0] * 5 + node[1] for node in grid}
    return [grid, nx.relabel_nodes(grid, names), nx.relabel_nodes(grid, mixed)]


def check(simulation, G):
    """All the nodes in the history and in the transmissions are nodes of G."""
    transmissions = simulation.transmissions()
    assert len([1 for time, source, target in transmissions if source is None]) == 5
    for time, source, target in transmissions:
        assert target in G
        assert source is None or G.has_edge(source, target)
    infected = [node for node in G if simulation.node_status(node, 0) == 'I']
    assert len(infected) == 5


def test_random_initial_infecteds():
    for seed, G in enumerate(graphs()):
        options = dict(rho=0.2, return_full_data=True, rng=np.random.default_rng(seed))
        check(EoN.fast_SIR(G, 1., 1., **options), G)
        check(EoN.Gillespie_SIR(G, 1., 1., **options), G)
        check(EoN.fast_SIS(G, 1., 1., tmax=3, **options), G)
        check(EoN.basic_discrete_SIR(G, 0.5, **options), G)
        check(EoN.basic_discrete_SIS(G, 0.5, tmax=3, **options), G)
        simulation = EoN.Gillespie_SIS(G, 1., 1., tmax=3, **options)
        assert sum(simulation.node_status(node, 0) == 'I' for node in G) == 5


def test_weights():
    rng = np.random.default_rng(1)
    for G in graphs():
        nx.set_edge_attributes(G, {edge: 1 + i % 3 for i, edge in enumerate(G.edges())}, 'weight')
        nx.set_node_attributes(G, {node: 1 + i % 2 for i, node in enumerate(G)}, 'recovery')
        options = dict(rho=0.2, transmission_weight='weight', recovery_weight='recovery', rng=rng)
        t, S, I, R = EoN.Gillespie_SIR(G, 1., 1., **options)
        assert I[0] == 5 and I[-1] == 0
        t, S, I = EoN.Gillespie_SIS(G, 1., 1., tmax=3, **options)
        assert I[0] == 5


def test_simple_contagion():
    H = nx.DiGraph([('I', 'R')])
    J = nx.DiGraph([(('I', 'S'), ('I', 'I'))])
    nx.set_edge_attributes(H, 1., 'rate')
    nx.set_edge_attributes(J, 1., 'rate')
    for G in graphs():
        IC = {node: 'S' for node in G}
        IC[list(G)[12]] = 'I'
        t, S, I, R = EoN.Gillespie_simple_contagion(G, H, J, IC, ('S', 'I', 'R'), tmax=100)
        assert (S[0], I[0], R[0]) == (24, 1, 0) and I[-1] == 0


def test_get_infected_nodes():
    for G in graphs():
        assert EoN.get_infected_nodes(G, 1., 1.) <= set(G)

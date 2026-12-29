"""Functions that are not in the other tests, checked against equivalent functions."""
import networkx as nx
import numpy as np

import EoN

Pk = {1: 0.3, 3: 0.5, 6: 0.2}


def test_percolation_based_discrete_SIR():
    G = nx.fast_gnp_random_graph(200, 0.02, seed=1)
    rng = np.random.default_rng(1)
    sizes = [[f(G, 0.4, initial_infecteds=range(10), rng=rng)[3][-1] for i in range(500)]
             for f in (EoN.percolation_based_discrete_SIR, EoN.basic_discrete_SIR)]
    error = np.sqrt(np.var(sizes[0])/500 + np.var(sizes[1])/500)
    assert abs(np.mean(sizes[0]) - np.mean(sizes[1])) < 4*error


def test_fast_nonMarkov_SIS():
    # Each node is infected for a time 2, and transmits after a time 1.5.
    # Node 0 infects 1, which infects 0 and 2, and these infect 1 again.
    G = nx.path_graph(3)
    t, S, I = EoN.fast_nonMarkov_SIS(G, trans_time_fxn=lambda u, v, duration: [1.5],
                                     rec_time_fxn=lambda u: 2., initial_infecteds=[0], tmax=5.2)
    assert list(t) == [0, 1.5, 2, 3, 3, 3.5, 4.5, 5, 5]
    assert list(I) == [1, 2, 1, 2, 3, 2, 3, 2, 1]
    assert np.all(S + I == 3)
    t, S, I = EoN.fast_nonMarkov_SIS(G, trans_time_fxn=lambda u, v, duration: [1.5],
                                     rec_time_fxn=lambda u: 2., rho=1, tmax=1,
                                     rng=np.random.default_rng(1))
    assert list(I) == [3]


def test_epidemic_probability():
    tau, gamma = 2., 1.5
    # the same integral as a sum over 201 recovery times
    u = np.linspace(0, 10, 201)
    weights = 0.05*np.exp(-u)
    weights[[0, -1]] /= 2
    expected = EoN.Epi_Prob_non_Markovian(Pk, dict(zip(u, weights)),
                                          lambda u: 1 - np.exp(-tau*u/gamma))
    assert np.isclose(EoN.Epi_Prob_cts_time(Pk, tau, gamma, ucount=201), expected)
    assert np.isclose(EoN.Epi_Prob_cts_time(Pk, tau, gamma), expected, rtol=0.005)


def test_constant_transmission_probability():
    # when all the nodes transmit with the same probability, the times do not matter
    expected = EoN.Epi_Prob_discrete(Pk, 0.6)
    assert np.isclose(EoN.Epi_Prob_non_Markovian(Pk, {1.: 0.3, 2.: 0.7}, lambda xi: 0.6), expected)
    assert np.isclose(EoN.Attack_rate_non_Markovian(Pk, {1.: 0.3, 2.: 0.7}, lambda zeta: 0.6), expected)


def test_PGF():
    x = np.array([0., 0.3, 1.])
    assert np.allclose(EoN.get_PGF(Pk)(x), 0.3*x + 0.5*x**3 + 0.2*x**6)
    assert np.allclose(EoN.get_PGFPrime(Pk)(x), 0.3 + 1.5*x**2 + 1.2*x**5)
    assert np.allclose(EoN.get_PGFDPrime(Pk)(x), 3*x + 6*x**4)
    assert np.isclose(EoN.get_PGF(Pk)(0.3), 0.3*0.3 + 0.5*0.3**3 + 0.2*0.3**6)


def test_EBCM_uniform_introduction():
    G = nx.random_regular_graph(4, 100, seed=1)
    degrees = EoN.get_Pk(G)
    result = EoN.EBCM_uniform_introduction(100, EoN.get_PGF(degrees), EoN.get_PGFPrime(degrees),
                                           0.5, 1., 0.05, tmax=5, tcount=11)
    assert np.allclose(result, EoN.EBCM_from_graph(G, 0.5, 1., rho=0.05, tmax=5, tcount=11))


def test_SIR_individual_based_pure_IC():
    G = nx.path_graph(4)
    result = EoN.SIR_individual_based_pure_IC(G, 0.5, 1., [0], initial_recovereds=[3], tmax=5, tcount=11)
    expected = EoN.SIR_individual_based(G, 0.5, 1., Y0=np.array([1, 0, 0, 0]), X0=np.array([0, 1, 1, 0]),
                                        nodelist=[0, 1, 2, 3], tmax=5, tcount=11)
    assert np.allclose(result, expected)


def test_SIS_heterogeneous_pairwise_full_data():
    G = nx.barbell_graph(5, 3)  # its degrees are 2, 4 and 5
    t, S, I, Sk, Ik, SkIl, SkSl, IkIl = EoN.SIS_heterogeneous_pairwise_from_graph(
        G, 0.5, 1., rho=0.1, tmax=3, tcount=4, return_full_data=True)
    ks = np.array([2, 4, 5])[:, None]
    # each susceptible or infected node of degree k has k edges
    assert np.allclose(SkSl.sum(axis=1) + SkIl.sum(axis=1), ks*Sk)
    assert np.allclose(IkIl.sum(axis=1) + SkIl.sum(axis=0), ks*Ik)

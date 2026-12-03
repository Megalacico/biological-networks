"""El núcleo en Rust debe dar lo mismo que la versión en Python y que NetworkX (red del TB2)."""

import os
import random
import sys

import pytest

nx = pytest.importorskip("networkx")
pytest.importorskip("redes_nucleo", reason="instala el núcleo: pip install ./nucleo")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "Código fuente"))
import redes  # noqa: E402


@pytest.fixture(scope="module")
def red():
    return redes.Red()


@pytest.fixture(scope="module")
def adj_py(red):
    adj = [[] for _ in range(red.n)]
    for u, v, w in red.edges:
        adj[u].append((v, w))
        adj[v].append((u, w))
    return adj


@pytest.fixture(scope="module")
def G(red):
    g = nx.Graph()
    g.add_nodes_from(range(red.n))
    for u, v, w in red.edges:
        g.add_edge(u, v, weight=w, costo=1000 - w, costo_bc=(1000 - w) * red.n + 1)
    return g


def en_python(f, *args):
    antes = redes.USAR_RUST
    redes.USAR_RUST = False
    try:
        return f(*args)
    finally:
        redes.USAR_RUST = antes


def test_usa_rust(red):
    assert redes.motor() == "rust"
    assert isinstance(red.adj, redes.Adyacencia)


def test_adyacencia_igual(red, adj_py):
    for u in range(0, red.n, 37):
        assert red.adj[u] == adj_py[u]


def test_rutas_iguales_a_python(red, adj_py):
    random.seed(1)
    for _ in range(30):
        a, b = random.sample(range(red.n), 2)
        for h in (False, True):
            assert redes.algoritmo_a_estrella(red.adj, a, b, h) == en_python(redes.algoritmo_a_estrella, adj_py, a, b, h)
        assert redes.ruta_bfs(red.adj, a, b) == en_python(redes.ruta_bfs, adj_py, a, b)
    assert redes.bfs(red.adj, 5) == en_python(redes.bfs, adj_py, 5)
    assert redes.algoritmo_a_estrella(red.adj, 3, 3) == ([3], 0, 1)


def test_dijkstra(red, adj_py, G):
    d, _ = redes.dijkstra(red.adj, 10)
    assert d == nx.single_source_dijkstra_path_length(G, 10, weight="costo")
    assert d == en_python(redes.dijkstra, adj_py, 10)[0]


def test_kruskal_y_modulos(red, G):
    mst, total = redes.kruskal(red.n, red.edges)
    assert (mst, total) == en_python(redes.kruskal, red.n, list(red.edges))
    assert redes.kruskal(red.n, list(red.edges)) == (mst, total)  # lista normal, sin grafo
    T = nx.maximum_spanning_tree(G)
    assert total == sum(d["weight"] for *_, d in T.edges(data=True))
    for umbral in (700, 900, 950):
        g = redes.modulos(red.n, red.edges, umbral)
        assert g == en_python(redes.modulos, red.n, list(red.edges), umbral)


def test_centralidades(red, G):
    grado = redes.centralidad_grado(red)
    ref = nx.degree_centrality(G)
    assert max(abs(grado[i] - ref[i]) for i in range(red.n)) < 1e-12
    for k, ponderado in ((None, False), (50, False), (50, True)):
        b = redes.betweenness(red, muestras=k, semilla=3, ponderado=ponderado)
        ref = nx.betweenness_centrality(G, k=k, seed=3, weight="costo_bc" if ponderado else None)
        assert max(abs(b[i] - ref[i]) for i in range(red.n)) < 1e-9
    p = redes.pagerank(red)
    ref = nx.pagerank(G, weight="weight")
    assert max(abs(p[i] - ref[i]) for i in range(red.n)) < 1e-8


def test_louvain(red, G):
    c = redes.comunidades_louvain(red, semilla=1)
    assert sorted(i for grupo in c for i in grupo) == list(range(red.n))
    q = redes.modularidad(red, c)
    assert abs(q - nx.community.modularity(G, c, weight="weight")) < 1e-9
    q_nx = nx.community.modularity(G, nx.community.louvain_communities(G, weight="weight", seed=1), weight="weight")
    assert q > q_nx - 0.02  # misma calidad que NetworkX
    assert redes.comunidades_louvain(red, semilla=1) == c  # determinista con la semilla

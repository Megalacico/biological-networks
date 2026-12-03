"""Red de proteínas y algoritmos de grafos.

El cálculo pesado lo hace el núcleo en Rust (`nucleo/`, módulo `redes_nucleo`) cuando está
instalado. Si no lo está (por ejemplo en la web, que corre Python en el navegador con
Pyodide), se usan las implementaciones en Python de este mismo archivo, que dan los mismos
resultados. Para forzar Python aunque Rust esté instalado: REDES_SIN_RUST=1.

La API es la misma en los dos casos: `Red`, `bfs`, `ruta_bfs`, `algoritmo_a_estrella`,
`kruskal`, `modulos`, `proteinas_puente`. Las funciones nuevas (`centralidad_grado`,
`betweenness`, `pagerank`, `comunidades_louvain`, `modularidad`) usan Rust y, si no está,
NetworkX.
"""

import csv
import heapq
import os
import random
from collections import deque

try:
    import redes_nucleo as _nucleo
except ImportError:  # sin el núcleo compilado: todo en Python
    _nucleo = None

USAR_RUST = _nucleo is not None and os.environ.get("REDES_SIN_RUST", "") not in ("1", "true", "si", "sí")

CARPETA_DATASET = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Dataset")


def motor():
    """'rust' o 'python', según qué implementación se está usando."""
    return "rust" if USAR_RUST else "python"


class UFDS:
    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n
        self.conjuntos = n

    def find(self, i):
        raiz = i
        while self.parent[raiz] != raiz:
            raiz = self.parent[raiz]
        while self.parent[i] != raiz:
            self.parent[i], i = raiz, self.parent[i]
        return raiz

    def union(self, i, j):
        root_i = self.find(i)
        root_j = self.find(j)
        if root_i != root_j:
            if self.rank[root_i] < self.rank[root_j]:
                self.parent[root_i] = root_j
            elif self.rank[root_i] > self.rank[root_j]:
                self.parent[root_j] = root_i
            else:
                self.parent[root_j] = root_i
                self.rank[root_i] += 1
            self.conjuntos -= 1
            return True
        return False


class Adyacencia:
    """Lista de adyacencia respaldada por el grafo en Rust.

    Se comporta como la lista `adj` de siempre (`adj[u]` da la lista de (vecino, puntaje) en
    el mismo orden), pero los algoritmos de este módulo la reconocen y trabajan en Rust.
    """

    def __init__(self, grafo):
        self._grafo = grafo

    def __len__(self):
        return self._grafo.n

    def __getitem__(self, u):
        if u < 0:
            u += self._grafo.n
        return self._grafo.vecinos(u)

    def __iter__(self):
        return (self._grafo.vecinos(u) for u in range(self._grafo.n))


class Aristas(list):
    """Lista de aristas (u, v, puntaje) que recuerda su grafo en Rust."""

    _grafo = None


def _grafo_de(obj):
    return getattr(obj, "_grafo", None) if USAR_RUST else None


class Red:
    def __init__(self, carpeta=CARPETA_DATASET):
        self.vertices = []
        self.tema = {}
        self.integrante = {}
        self.grado = {}
        self.descripcion = {}
        with open(os.path.join(carpeta, "nodos.csv"), encoding="utf-8") as f:
            for fila in csv.DictReader(f):
                self.vertices.append(fila["nombre"])
                self.tema[fila["nombre"]] = fila["tema"]
                self.integrante[fila["nombre"]] = fila["integrante"]
                self.grado[fila["nombre"]] = int(fila["grado"])
                self.descripcion[fila["nombre"]] = fila["descripcion"]
        self.n = len(self.vertices)
        self.v_to_idx = {v: i for i, v in enumerate(self.vertices)}
        self.idx_to_v = dict(enumerate(self.vertices))
        self.edges = Aristas()
        self.tipo = {}
        with open(os.path.join(carpeta, "aristas.csv"), encoding="utf-8") as f:
            for fila in csv.DictReader(f):
                u = self.v_to_idx[fila["origen"]]
                v = self.v_to_idx[fila["destino"]]
                self.edges.append((u, v, int(fila["puntaje"])))
                self.tipo[(min(u, v), max(u, v))] = fila["tipo"]
        if USAR_RUST:
            self.grafo = _nucleo.Grafo(self.n, self.edges)
            self.edges._grafo = self.grafo
            self.adj = Adyacencia(self.grafo)
        else:
            self.grafo = None
            self.adj = [[] for _ in range(self.n)]
            for u, v, w in self.edges:
                self.adj[u].append((v, w))
                self.adj[v].append((u, w))

    def puntaje(self, u, v):
        if self.grafo is not None:
            return self.grafo.puntaje(u, v)
        for x, w in self.adj[u]:
            if x == v:
                return w
        return None

    def es_puente(self, u, v):
        return self.tipo[(min(u, v), max(u, v))] == "entre_temas"


# --------------------------------------------------------------------------- recorridos


def bfs(adj, origen):
    g = _grafo_de(adj)
    if g is not None:
        dist, padre, orden = g.bfs(origen)
        return {v: dist[v] for v in orden}, {v: padre[v] for v in orden}
    dist = {origen: 0}
    padre = {origen: None}
    cola = deque([origen])
    while cola:
        u = cola.popleft()
        for v, _ in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                padre[v] = u
                cola.append(v)
    return dist, padre


def ruta_bfs(adj, origen, destino):
    g = _grafo_de(adj)
    if g is not None:
        return g.ruta_bfs(origen, destino)
    dist, padre = bfs(adj, origen)
    if destino not in dist:
        return None
    return reconstruir(padre, destino)


def reconstruir(padre, destino):
    ruta = []
    u = destino
    while u is not None:
        ruta.append(u)
        u = padre[u]
    ruta.reverse()
    return ruta


def costo(w):
    return 1000 - w


def costo_minimo(adj):
    """Menor costo de arista. La heurística de A* es saltos × costo mínimo, así nunca
    sobreestima aunque haya aristas con puntaje 1000 (costo 0). En el TB2 vale 1."""
    g = _grafo_de(adj)
    if g is not None:
        return g.costo_minimo()
    return max(0, min((costo(w) for vecinos in adj for _, w in vecinos), default=0))


def algoritmo_a_estrella(grafo, inicio, objetivo, usar_heuristica=True):
    g = _grafo_de(grafo)
    if g is not None:
        return g.a_estrella(inicio, objetivo, usar_heuristica)
    if usar_heuristica:
        c = costo_minimo(grafo)
        saltos, _ = bfs(grafo, objetivo)
        heuristica = {v: d * c for v, d in saltos.items()}
    else:
        heuristica = {}
    cola_prioridad = [(heuristica.get(inicio, 0), 0, inicio)]
    mejor_g = {inicio: 0}
    padre = {inicio: None}
    visitados = set()
    nodos_expandidos = 0
    while cola_prioridad:
        f, g_act, actual = heapq.heappop(cola_prioridad)
        if actual in visitados:
            continue
        visitados.add(actual)
        nodos_expandidos += 1
        if actual == objetivo:
            return reconstruir(padre, objetivo), g_act, nodos_expandidos
        for vecino, w in grafo[actual]:
            nuevo_g = g_act + costo(w)
            if vecino not in mejor_g or nuevo_g < mejor_g[vecino]:
                mejor_g[vecino] = nuevo_g
                padre[vecino] = actual
                heapq.heappush(cola_prioridad, (nuevo_g + heuristica.get(vecino, 0), nuevo_g, vecino))
    return None, float("inf"), nodos_expandidos


def dijkstra(adj, origen):
    """Costo mínimo (1000 - puntaje) desde `origen` a cada nodo alcanzable: (dist, padre)."""
    g = _grafo_de(adj)
    if g is not None:
        dist, padre = g.dijkstra(origen)
        return ({v: d for v, d in enumerate(dist) if d is not None},
                {v: padre[v] for v, d in enumerate(dist) if d is not None})
    dist = {origen: 0}
    padre = {origen: None}
    hecho = set()
    cola = [(0, origen)]
    while cola:
        d, u = heapq.heappop(cola)
        if u in hecho:
            continue
        hecho.add(u)
        for v, w in adj[u]:
            nd = d + costo(w)
            if v not in dist or nd < dist[v]:
                dist[v] = nd
                padre[v] = u
                heapq.heappush(cola, (nd, v))
    return dist, padre


# --------------------------------------------------------------------------- UFDS


def kruskal(n, edges):
    g = _grafo_de(edges)
    if g is not None and g.n == n:
        return g.kruskal()
    if USAR_RUST:
        return _nucleo.kruskal(n, edges)
    edges_sorted = sorted(edges, key=lambda e: -e[2])
    dsu = UFDS(n)
    mst = []
    total = 0
    for u, v, w in edges_sorted:
        if dsu.union(u, v):
            mst.append((u, v, w))
            total += w
    return mst, total


def modulos(n, edges, umbral):
    g = _grafo_de(edges)
    if g is not None and g.n == n:
        return g.modulos(int(umbral))
    if USAR_RUST:
        return _nucleo.modulos(n, edges, int(umbral))
    dsu = UFDS(n)
    for u, v, w in edges:
        if w >= umbral:
            dsu.union(u, v)
    grupos = {}
    for i in range(n):
        grupos.setdefault(dsu.find(i), []).append(i)
    return sorted(grupos.values(), key=len, reverse=True)


def proteinas_puente(red, top=15):
    cuenta = [0] * red.n
    for u, v, _ in red.edges:
        if red.es_puente(u, v):
            cuenta[u] += 1
            cuenta[v] += 1
    orden = sorted(range(red.n), key=lambda i: -cuenta[i])
    return [(i, cuenta[i]) for i in orden[:top]]


# --------------------------------------------------------------------------- centralidades y comunidades


def _nx(red):
    import networkx as nx

    G = nx.Graph()
    G.add_nodes_from(range(red.n))
    G.add_weighted_edges_from(red.edges)
    for u, v, d in G.edges(data=True):
        d["costo"] = costo(d["weight"])
        d["costo_bc"] = costo(d["weight"]) * red.n + 1
    return G


def centralidad_grado(red):
    """Grado normalizado de cada nodo (grado / (n - 1)), como networkx.degree_centrality."""
    grados = red.grafo.grados() if red.grafo is not None else [len(x) for x in red.adj]
    s = 1 / (red.n - 1) if red.n > 1 else 0
    return [g * s for g in grados]


def betweenness(red, muestras=None, semilla=2026, ponderado=False, normalizado=True):
    """Betweenness de cada nodo (lista indexada por nodo).

    muestras=None la calcula exacta. Con `muestras=k` usa k fuentes al azar (las mismas que
    elegiría networkx.betweenness_centrality(G, k, seed=semilla)) y aproxima.
    ponderado=True usa los caminos de menor costo (1000 - puntaje) en vez de los de menos saltos;
    a igual costo cuenta solo los de menos saltos (costo efectivo = costo × n + 1). Así las
    aristas con puntaje 1000 no cuestan 0, que rompe el algoritmo de Brandes (NetworkX da NaN).
    """
    fuentes = None
    if muestras is not None and muestras < red.n:
        fuentes = random.Random(semilla).sample(range(red.n), muestras)
    if red.grafo is not None:
        return red.grafo.betweenness(fuentes, ponderado, normalizado)
    import networkx as nx

    G = _nx(red)
    b = nx.betweenness_centrality(G, k=len(fuentes) if fuentes else None, seed=semilla,
                                  weight="costo_bc" if ponderado else None, normalized=normalizado)
    return [b[i] for i in range(red.n)]


def pagerank(red, alpha=0.85, ponderado=True, tol=1e-6, max_iter=100):
    """PageRank de cada nodo (lista indexada por nodo), ponderado por puntaje."""
    if red.grafo is not None:
        valores, _, convergio = red.grafo.pagerank(alpha, tol, max_iter, ponderado)
        if not convergio:
            raise RuntimeError(f"PageRank no convergió en {max_iter} iteraciones")
        return valores
    import networkx as nx

    p = nx.pagerank(_nx(red), alpha=alpha, tol=tol, max_iter=max_iter, weight="weight" if ponderado else None)
    return [p[i] for i in range(red.n)]


def comunidades_louvain(red, resolucion=1.0, semilla=2026, ponderado=True):
    """Comunidades de Louvain (listas de índices), de la más grande a la más chica."""
    if red.grafo is not None:
        return red.grafo.louvain(resolucion, 1e-7, semilla, ponderado)
    import networkx as nx

    cs = nx.community.louvain_communities(_nx(red), weight="weight" if ponderado else None,
                                          resolution=resolucion, seed=semilla)
    return sorted((sorted(c) for c in cs), key=len, reverse=True)


def modularidad(red, comunidades, resolucion=1.0, ponderado=True):
    if red.grafo is not None:
        return red.grafo.modularidad([list(c) for c in comunidades], resolucion, ponderado)
    import networkx as nx

    return nx.community.modularity(_nx(red), comunidades, weight="weight" if ponderado else None,
                                   resolution=resolucion)


if __name__ == "__main__":
    red = Red()
    print("Motor:", motor(), "| Nodos:", red.n, "| Aristas:", len(red.edges))
    a = red.v_to_idx["TP53"]
    b = red.v_to_idx["INS"]
    ruta, c, exp = algoritmo_a_estrella(red.adj, a, b, usar_heuristica=False)
    print("UCS:", [red.idx_to_v[i] for i in ruta], c, exp)
    ruta, c, exp = algoritmo_a_estrella(red.adj, a, b)
    print("A*:", [red.idx_to_v[i] for i in ruta], c, exp)
    mst, total = kruskal(red.n, red.edges)
    print("MST:", len(mst), total)

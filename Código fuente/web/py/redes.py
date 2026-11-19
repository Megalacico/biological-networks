import csv
import heapq
import os
from collections import deque

CARPETA_DATASET = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Dataset")


class UFDS:
    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n
        self.conjuntos = n

    def find(self, i):
        if self.parent[i] == i:
            return i
        self.parent[i] = self.find(self.parent[i])
        return self.parent[i]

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
        self.idx_to_v = {i: v for i, v in enumerate(self.vertices)}
        self.edges = []
        self.tipo = {}
        self.adj = [[] for _ in range(self.n)]
        with open(os.path.join(carpeta, "aristas.csv"), encoding="utf-8") as f:
            for fila in csv.DictReader(f):
                u = self.v_to_idx[fila["origen"]]
                v = self.v_to_idx[fila["destino"]]
                w = int(fila["puntaje"])
                self.edges.append((u, v, w))
                self.tipo[(min(u, v), max(u, v))] = fila["tipo"]
                self.adj[u].append((v, w))
                self.adj[v].append((u, w))

    def puntaje(self, u, v):
        for x, w in self.adj[u]:
            if x == v:
                return w
        return None

    def es_puente(self, u, v):
        return self.tipo[(min(u, v), max(u, v))] == "entre_temas"


def bfs(adj, origen):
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


def algoritmo_a_estrella(grafo, inicio, objetivo, usar_heuristica=True):
    heuristica, _ = bfs(grafo, objetivo) if usar_heuristica else ({}, None)
    h_inicial = heuristica.get(inicio, 0) if usar_heuristica else 0
    cola_prioridad = [(h_inicial, 0, inicio)]
    mejor_g = {inicio: 0}
    padre = {inicio: None}
    visitados = set()
    nodos_expandidos = 0
    while cola_prioridad:
        f, g, actual = heapq.heappop(cola_prioridad)
        if actual in visitados:
            continue
        visitados.add(actual)
        nodos_expandidos += 1
        if actual == objetivo:
            return reconstruir(padre, objetivo), g, nodos_expandidos
        for vecino, w in grafo[actual]:
            nuevo_g = g + costo(w)
            h = heuristica.get(vecino, 0) if usar_heuristica else 0
            if vecino not in mejor_g or nuevo_g < mejor_g[vecino]:
                mejor_g[vecino] = nuevo_g
                padre[vecino] = actual
                heapq.heappush(cola_prioridad, (nuevo_g + h, nuevo_g, vecino))
    return None, float("inf"), nodos_expandidos


def kruskal(n, edges):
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




def bfs_camino_aumento(grafo_residual, fuente, sumidero, padre):
    visitados = {fuente}
    cola = deque([fuente])
    while cola:
        u = cola.popleft()
        for v, capacidad_residual in grafo_residual[u].items():
            if v not in visitados and capacidad_residual > 0:
                visitados.add(v)
                padre[v] = u
                if v == sumidero:
                    return True
                cola.append(v)
    return False


def edmonds_karp(n, edges, fuentes, sumideros):
    fuente, sumidero = n, n + 1
    grafo_residual = [dict() for _ in range(n + 2)]
    for u, v, w in edges:
        grafo_residual[u][v] = grafo_residual[u].get(v, 0) + w
        grafo_residual[v][u] = grafo_residual[v].get(u, 0) + w
    infinito = 10 ** 9
    for s in fuentes:
        grafo_residual[fuente][s] = infinito
        grafo_residual[s].setdefault(fuente, 0)
    for t in sumideros:
        grafo_residual[t][sumidero] = infinito
        grafo_residual[sumidero].setdefault(t, 0)
    padre = {}
    flujo_maximo = 0
    aumentos = 0
    while bfs_camino_aumento(grafo_residual, fuente, sumidero, padre):
        flujo_camino = infinito
        s = sumidero
        while s != fuente:
            u = padre[s]
            flujo_camino = min(flujo_camino, grafo_residual[u][s])
            s = padre[s]
        v = sumidero
        while v != fuente:
            u = padre[v]
            grafo_residual[u][v] -= flujo_camino
            grafo_residual[v][u] += flujo_camino
            v = padre[v]
        flujo_maximo += flujo_camino
        aumentos += 1
        padre = {}
    alcanzables = {fuente}
    cola = deque([fuente])
    while cola:
        u = cola.popleft()
        for v, c in grafo_residual[u].items():
            if c > 0 and v not in alcanzables:
                alcanzables.add(v)
                cola.append(v)
    corte = [(u, v, w) for u, v, w in edges if (u in alcanzables) != (v in alcanzables)]
    return flujo_maximo, aumentos, corte


if __name__ == "__main__":
    red = Red()
    print("Nodos:", red.n, "| Aristas:", len(red.edges))
    a = red.v_to_idx["TP53"]
    b = red.v_to_idx["INS"]
    ruta, c, exp = algoritmo_a_estrella(red.adj, a, b, usar_heuristica=False)
    print("UCS:", [red.idx_to_v[i] for i in ruta], c, exp)
    ruta, c, exp = algoritmo_a_estrella(red.adj, a, b)
    print("A*:", [red.idx_to_v[i] for i in ruta], c, exp)
    mst, total = kruskal(red.n, red.edges)
    print("MST:", len(mst), total)

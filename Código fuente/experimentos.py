import csv
import random
import statistics as st
import sys
import time

import networkx as nx

from redes import Red, bfs, ruta_bfs, algoritmo_a_estrella, costo, kruskal, modulos

red = Red()
G = nx.Graph()
G.add_nodes_from(range(red.n))
for u, v, w in red.edges:
    G.add_edge(u, v, weight=w, costo=costo(w))

random.seed(2026)
pares = []
while len(pares) < 200:
    a, b = random.sample(range(red.n), 2)
    pares.append((a, b))


def costo_ruta(ruta):
    return sum(costo(red.puntaje(ruta[i], ruta[i + 1])) for i in range(len(ruta) - 1))


def minimo(ruta):
    return min(red.puntaje(ruta[i], ruta[i + 1]) for i in range(len(ruta) - 1))


filas = []
t_ucs, t_astar, t_bfs = [], [], []
for a, b in pares:
    t = time.perf_counter()
    r1, c1, e1 = algoritmo_a_estrella(red.adj, a, b, usar_heuristica=False)
    t_ucs.append((time.perf_counter() - t) * 1000)
    t = time.perf_counter()
    r2, c2, e2 = algoritmo_a_estrella(red.adj, a, b)
    t_astar.append((time.perf_counter() - t) * 1000)
    t = time.perf_counter()
    r3 = ruta_bfs(red.adj, a, b)
    t_bfs.append((time.perf_counter() - t) * 1000)
    cn = nx.dijkstra_path_length(G, a, b, weight="costo")
    sn = nx.shortest_path_length(G, a, b)
    filas.append({
        "cruza": red.tema[red.idx_to_v[a]] != red.tema[red.idx_to_v[b]],
        "ok": c1 == c2 == cn and costo_ruta(r1) == c1 and costo_ruta(r2) == c2,
        "bfs_ok": len(r3) - 1 == sn,
        "e1": e1, "e2": e2,
        "pasos_ucs": len(r1) - 1, "pasos_bfs": len(r3) - 1,
        "costo_ucs": c1, "costo_bfs": costo_ruta(r3),
        "min_ucs": minimo(r1), "min_bfs": minimo(r3),
    })

if len(sys.argv) > 1:
    with open(sys.argv[1], "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]))
        w.writeheader()
        w.writerows(filas)

n = len(filas)
print("== 200 pares al azar (semilla 2026) ==")
print("UCS = A* = Dijkstra de NetworkX (costo) en:", sum(f["ok"] for f in filas), "de", n)
print("BFS = distancia en pasos de NetworkX en:", sum(f["bfs_ok"] for f in filas), "de", n)
print("Pares que cruzan de tema:", sum(f["cruza"] for f in filas))
print("Nodos expandidos, promedio UCS / A*:",
      round(st.mean(f["e1"] for f in filas), 1), "/", round(st.mean(f["e2"] for f in filas), 1),
      "| reducción media:", round(100 * (1 - st.mean(f["e2"] for f in filas) / st.mean(f["e1"] for f in filas)), 1), "%")
print("A* expande menos o igual que UCS en:", sum(f["e2"] <= f["e1"] for f in filas), "de", n)
print("Pasos promedio: ruta más confiable", round(st.mean(f["pasos_ucs"] for f in filas), 2),
      "| ruta con menos pasos", round(st.mean(f["pasos_bfs"] for f in filas), 2))
print("Costo promedio: ruta más confiable", round(st.mean(f["costo_ucs"] for f in filas), 1),
      "| ruta BFS", round(st.mean(f["costo_bfs"] for f in filas), 1))
dif = [f for f in filas if f["costo_bfs"] > f["costo_ucs"]]
print("Pares donde la ruta BFS es menos confiable:", len(dif), "de", n,
      "| costo extra medio en esos:", round(st.mean(f["costo_bfs"] - f["costo_ucs"] for f in dif), 1))
print("Puntaje mínimo medio en la ruta: UCS", round(st.mean(f["min_ucs"] for f in filas), 1),
      "| BFS", round(st.mean(f["min_bfs"] for f in filas), 1))
print("Pares donde la ruta más confiable usa más pasos que BFS:", sum(f["pasos_ucs"] > f["pasos_bfs"] for f in filas),
      "| pasos extra medios:",
      round(st.mean(f["pasos_ucs"] - f["pasos_bfs"] for f in filas if f["pasos_ucs"] > f["pasos_bfs"]), 2))
print("Máximo de pasos en la ruta más confiable:", max(f["pasos_ucs"] for f in filas))
print("Tiempo mediano por consulta (ms): UCS", round(st.median(t_ucs), 2), "| A*", round(st.median(t_astar), 2),
      "| BFS", round(st.median(t_bfs), 2))
for tipo in (True, False):
    sub = [f for f in filas if f["cruza"] == tipo]
    print("  cruzan de tema" if tipo else "  mismo tema", len(sub),
          "pares | pasos", round(st.mean(f["pasos_ucs"] for f in sub), 2),
          "| costo", round(st.mean(f["costo_ucs"] for f in sub), 1))

print("\n== Módulos (UFDS) y árbol (Kruskal) ==")
ms = []
for umbral in (700, 800, 900, 950):
    t = time.perf_counter()
    g = modulos(red.n, red.edges, umbral)
    ms.append((time.perf_counter() - t) * 1000)
    H = nx.Graph()
    H.add_nodes_from(range(red.n))
    H.add_edges_from((u, v) for u, v, w in red.edges if w >= umbral)
    cc = sorted((len(c) for c in nx.connected_components(H)), reverse=True)
    print("umbral", umbral, "módulos", len(g), "mayor", len(g[0]), "igual a NetworkX:",
          [len(x) for x in g] == cc)
print("tiempo UFDS (ms) por umbral:", [round(x, 1) for x in ms])
t = time.perf_counter()
mst, total = kruskal(red.n, red.edges)
ms_k = (time.perf_counter() - t) * 1000
T = nx.maximum_spanning_tree(G, weight="weight")
tn = sum(d["weight"] for _, _, d in T.edges(data=True))
entre = sum(1 for u, v, w in mst if red.es_puente(u, v))
print("Kruskal: aristas", len(mst), "peso", total, "NetworkX", tn, "igual:", total == tn,
      "| entre temas", entre, f"({100 * entre / len(mst):.1f} %)", "| ms", round(ms_k, 1))
print("Kruskal: puntaje mínimo del árbol", min(w for _, _, w in mst))

print("\n== BFS desde 5 orígenes vs NetworkX ==")
ok = 0
for nombre in ("TP53", "INS", "IL6", "BRCA1", "PPARG"):
    d, _ = bfs(red.adj, red.v_to_idx[nombre])
    ok += d == nx.single_source_shortest_path_length(G, red.v_to_idx[nombre])
print("coinciden:", ok, "de 5")

print("\n== Ejemplos concretos ==")
print("origen,destino,pasos_ucs,pasos_bfs,costo_ucs,costo_bfs,min_ucs,min_bfs,exp_ucs,exp_astar")
for o, d_ in (("TP53", "INS"), ("BRCA1", "LEP"), ("IL6", "PPARG"), ("CD4", "HMGCR")):
    a, b = red.v_to_idx[o], red.v_to_idx[d_]
    r1, c1, e1 = algoritmo_a_estrella(red.adj, a, b, usar_heuristica=False)
    r2, c2, e2 = algoritmo_a_estrella(red.adj, a, b)
    r3 = ruta_bfs(red.adj, a, b)
    print(o, d_, len(r1) - 1, len(r3) - 1, c1, costo_ruta(r3), minimo(r1), minimo(r3), e1, e2, sep=",")
    print("  UCS :", " > ".join(red.idx_to_v[i] for i in r1))
    print("  BFS :", " > ".join(red.idx_to_v[i] for i in r3))

print("\n== Casos de borde del puente web ==")
sys.path.insert(0, ".")
import json
import api_web
api_web.iniciar("../Dataset")
for o, d_, alg in (("TP53", "TP53", "ucs"), ("XYZ123", "INS", "astar"), ("TP53", "INS", "bfs")):
    r = json.loads(api_web.buscar_ruta(o, d_, alg))
    print(o, d_, alg, "->", r.get("error") or {k: r[k] for k in ("nombres", "costo", "cruces")})

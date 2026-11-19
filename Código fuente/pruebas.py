import time

import networkx as nx

from redes import (Red, bfs, algoritmo_a_estrella, kruskal, modulos, edmonds_karp,
                   proteinas_puente)

red = Red()
G = nx.Graph()
G.add_nodes_from(range(red.n))
for u, v, w in red.edges:
    G.add_edge(u, v, weight=w, costo=1000 - w, cap=w)

casos = [("TP53", "INS"), ("BRCA1", "LEP"), ("EGFR", "GCK"), ("IL6", "PPARG"),
         ("MYC", "TLR4"), ("KRAS", "FASN"), ("CD4", "HMGCR"), ("AKT1", "STAT3")]

print("== Rutas: UCS vs A* vs Dijkstra de NetworkX ==")
print("origen,destino,pasos,costo_ucs,costo_astar,costo_nx,exp_ucs,exp_astar,ok")
todo_ok = True
for o, d in casos:
    a, b = red.v_to_idx[o], red.v_to_idx[d]
    r1, c1, e1 = algoritmo_a_estrella(red.adj, a, b, usar_heuristica=False)
    r2, c2, e2 = algoritmo_a_estrella(red.adj, a, b)
    cn = nx.dijkstra_path_length(G, a, b, weight="costo")
    ok = c1 == c2 == cn
    todo_ok &= ok
    print(f"{o},{d},{len(r1) - 1},{c1},{c2},{cn},{e1},{e2},{ok}")

print("== BFS vs NetworkX ==")
dist, _ = bfs(red.adj, red.v_to_idx["TP53"])
dn = nx.single_source_shortest_path_length(G, red.v_to_idx["TP53"])
ok = dist == dn
todo_ok &= ok
print("distancias desde TP53 iguales:", ok, "| excentricidad:", max(dist.values()))

print("== Kruskal vs NetworkX ==")
mst, total = kruskal(red.n, red.edges)
T = nx.maximum_spanning_tree(G, weight="weight")
tn = sum(d["weight"] for _, _, d in T.edges(data=True))
ok = total == tn and len(mst) == red.n - 1
todo_ok &= ok
print("peso propio:", total, "| peso NetworkX:", tn, "| aristas:", len(mst), "|", ok)

print("== Módulos (UFDS) vs NetworkX ==")
for umbral in (700, 800, 900, 950):
    g = modulos(red.n, red.edges, umbral)
    H = nx.Graph()
    H.add_nodes_from(range(red.n))
    H.add_edges_from((u, v) for u, v, w in red.edges if w >= umbral)
    ok = len(g) == nx.number_connected_components(H)
    todo_ok &= ok
    print(f"umbral {umbral}: {len(g)} módulos, mayor {len(g[0])}, igual a NetworkX: {ok}")

print("== Flujo máximo vs NetworkX ==")
pares = [("TP53", "INS"), ("IL6", "PPARG"), ("EGFR", "GCK")]
for o, d in pares:
    a, b = red.v_to_idx[o], red.v_to_idx[d]
    t0 = time.perf_counter()
    f, aum, corte = edmonds_karp(red.n, red.edges, [a], [b])
    seg = time.perf_counter() - t0
    D = nx.DiGraph()
    for u, v, w in red.edges:
        D.add_edge(u, v, capacity=w)
        D.add_edge(v, u, capacity=w)
    fn = nx.maximum_flow_value(D, a, b)
    ok = f == fn and sum(w for _, _, w in corte) == f
    todo_ok &= ok
    print(f"{o}->{d}: flujo {f}, NetworkX {fn}, corte {len(corte)} aristas, {aum} aumentos, {seg:.2f} s, {ok}")

print("== Proteínas puente (top 10) ==")
for i, c in proteinas_puente(red, 10):
    n = red.idx_to_v[i]
    print(f"{n},{red.tema[n]},{c},{red.grado[n]}")

print("\nTODAS LAS PRUEBAS OK" if todo_ok else "\nHAY DIFERENCIAS")

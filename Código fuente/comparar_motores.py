"""Valida el núcleo en Rust contra NetworkX y contra la versión en Python, y mide tiempos.

    python comparar_motores.py                                  # red del TB2 (Dataset/)
    python comparar_motores.py ../datos/red/humana/tb2          # proteoma completo (pipeline --tb2)

Opciones: --pares N (pares al azar para rutas, 200), --pares-python N (cuántos de esos se
corren también en Python puro, 20), --muestras K (fuentes para betweenness aproximada, 200),
--betweenness-exacta (la calcula exacta en Rust; en la red completa tarda minutos).
"""

import argparse
import os
import random
import statistics as st
import sys
import time

import networkx as nx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import redes  # noqa: E402

if not redes.USAR_RUST:
    sys.exit("Este script compara Rust con Python: instala el núcleo (pip install ./nucleo) y quita REDES_SIN_RUST.")


def reloj(f, *args, **kw):
    t = time.perf_counter()
    r = f(*args, **kw)
    return r, time.perf_counter() - t


def fila(nombre, rust, python=None, nx_=None, ok=None):
    def fmt(s):
        if s is None:
            return "—"
        return f"{s * 1000:.2f} ms" if s < 1 else f"{s:.2f} s"

    def razon(x):
        if not x or not rust:
            return "—"
        r = x / rust
        return f"{r:.0f}×" if r >= 10 else f"{r:.1f}×"

    vel, vel_nx = razon(python), razon(nx_)
    estado = "—" if ok is None else ("sí" if ok else "**NO**")
    print(f"| {nombre} | {fmt(rust)} | {fmt(python)} | {fmt(nx_)} | {vel} | {vel_nx} | {estado} |")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("carpeta", nargs="?", default=redes.CARPETA_DATASET)
    ap.add_argument("--pares", type=int, default=200)
    ap.add_argument("--pares-python", type=int, default=20)
    ap.add_argument("--muestras", type=int, default=200)
    ap.add_argument("--betweenness-exacta", action="store_true")
    args = ap.parse_args()

    red, t_carga = reloj(redes.Red, args.carpeta)
    # Copia de la red en listas de Python puro, para medir la versión original.
    adj_py = [[] for _ in range(red.n)]
    for u, v, w in red.edges:
        adj_py[u].append((v, w))
        adj_py[v].append((u, w))
    edges_py = list(red.edges)

    G = nx.Graph()
    G.add_nodes_from(range(red.n))
    for u, v, w in red.edges:
        G.add_edge(u, v, weight=w, costo=redes.costo(w), costo_bc=redes.costo(w) * red.n + 1)

    print(f"Red: {red.n:,} proteínas, {len(red.edges):,} aristas | carga {t_carga:.1f} s | "
          f"hilos Rust: {redes._nucleo.hilos()} | costo mínimo de arista: {red.grafo.costo_minimo()}\n")
    print("| Operación | Rust | Python | NetworkX | Rust vs Python | Rust vs NetworkX | Igual a NetworkX |")
    print("|---|---|---|---|---|---|---|")

    # ---- Rutas
    random.seed(2026)
    pares = [tuple(random.sample(range(red.n), 2)) for _ in range(args.pares)]
    por_alg = {}
    for alg in ("ucs", "astar", "bfs"):
        tr, tp, tn, ok, igual_py = [], [], [], True, True
        for i, (a, b) in enumerate(pares):
            if alg == "bfs":
                r, t = reloj(redes.ruta_bfs, red.adj, a, b)
                tr.append(t)
                ref, t = reloj(nx.shortest_path_length, G, a, b) if nx.has_path(G, a, b) else (None, 0)
                tn.append(t)
                ok &= (r is None and ref is None) or (len(r) - 1 == ref)
                if i < args.pares_python:
                    rp, t = reloj(_ruta_bfs_py, adj_py, a, b)
                    tp.append(t)
                    igual_py &= rp == r
            else:
                h = alg == "astar"
                (r, c, e), t = reloj(redes.algoritmo_a_estrella, red.adj, a, b, h)
                tr.append(t)
                try:
                    ref, t = reloj(nx.dijkstra_path_length, G, a, b, weight="costo")
                except nx.NetworkXNoPath:
                    ref, t = float("inf"), 0
                tn.append(t)
                ok &= c == ref
                if i < args.pares_python:
                    (rp, cp, ep), t = reloj(_a_estrella_py, adj_py, a, b, h)
                    tp.append(t)
                    igual_py &= (rp, cp, ep) == (r, c, e)
        por_alg[alg] = igual_py
        nombre = {"ucs": "UCS / Dijkstra (por consulta, mediana)", "astar": "A* (por consulta, mediana)",
                  "bfs": "BFS ruta (por consulta, mediana)"}[alg]
        fila(nombre, st.median(tr), st.median(tp), st.median(tn), ok)

    # ---- BFS completo
    origenes = random.sample(range(red.n), 5)
    tr, tn, ok = [], [], True
    for o in origenes:
        (d, _), t = reloj(redes.bfs, red.adj, o)
        tr.append(t)
        ref, t = reloj(nx.single_source_shortest_path_length, G, o)
        tn.append(t)
        ok &= d == ref
    (_, _), tp = reloj(_bfs_py, adj_py, origenes[0])
    fila("BFS desde un origen a todos", st.median(tr), tp, st.median(tn), ok)

    # ---- Kruskal
    (mst, total), tr = reloj(redes.kruskal, red.n, red.edges)
    (mst_p, total_p), tp = reloj(_kruskal_py, red.n, edges_py)
    T, tn = reloj(nx.maximum_spanning_tree, G, weight="weight")
    tot_nx = sum(d["weight"] for _, _, d in T.edges(data=True))
    por_alg["kruskal"] = mst == mst_p
    fila("Kruskal (árbol de máxima confianza)", tr, tp, tn, total == tot_nx and len(mst) == T.number_of_edges())

    # ---- Módulos por umbral
    for umbral in (700, 900):
        g, tr = reloj(redes.modulos, red.n, red.edges, umbral)
        gp, tp = reloj(_modulos_py, red.n, edges_py, umbral)
        H = nx.Graph()
        H.add_nodes_from(range(red.n))
        H.add_edges_from((u, v) for u, v, w in red.edges if w >= umbral)
        cc, tn = reloj(lambda: sorted((len(c) for c in nx.connected_components(H)), reverse=True))
        por_alg[f"modulos{umbral}"] = g == gp
        fila(f"Módulos UFDS, umbral {umbral} ({len(g):,} módulos)", tr, tp, tn, [len(x) for x in g] == cc)

    # ---- Centralidades
    gr, tr = reloj(redes.centralidad_grado, red)
    ref, tn = reloj(nx.degree_centrality, G)
    fila("Centralidad de grado", tr, None, tn, all(abs(gr[i] - ref[i]) < 1e-12 for i in range(red.n)))

    k = min(args.muestras, red.n)
    b, tr = reloj(redes.betweenness, red, muestras=k, semilla=7)
    ref, tn = reloj(nx.betweenness_centrality, G, k=k, seed=7)
    err = max(abs(b[i] - ref[i]) for i in range(red.n))
    fila(f"Betweenness aprox. ({k} fuentes)", tr, None, tn, err < 1e-9)
    bp, tr = reloj(redes.betweenness, red, muestras=k, semilla=7, ponderado=True)
    ref, tn = reloj(nx.betweenness_centrality, G, k=k, seed=7, weight="costo_bc")
    err_p = max(abs(bp[i] - ref[i]) for i in range(red.n))
    fila(f"Betweenness aprox. por costo ({k} fuentes)", tr, None, tn, err_p < 1e-9)
    if args.betweenness_exacta:
        _, tr = reloj(redes.betweenness, red)
        fila("Betweenness exacta (todas las fuentes)", tr)

    p, tr = reloj(redes.pagerank, red)
    ref, tn = reloj(nx.pagerank, G, weight="weight")
    err_pr = max(abs(p[i] - ref[i]) for i in range(red.n))
    fila("PageRank ponderado", tr, None, tn, err_pr < 1e-8)

    # ---- Comunidades
    c, tr = reloj(redes.comunidades_louvain, red, semilla=2026)
    q = redes.modularidad(red, c)
    q_nx_de_rust = nx.community.modularity(G, c, weight="weight")
    cn, tn = reloj(nx.community.louvain_communities, G, weight="weight", seed=2026)
    q_nx = nx.community.modularity(G, cn, weight="weight")
    fila(f"Louvain ponderado (Rust Q={q:.4f}, {len(c)} com. / NetworkX Q={q_nx:.4f}, {len(cn)} com.)",
         tr, None, tn, abs(q - q_nx_de_rust) < 1e-9)

    print()
    print("Rust da exactamente lo mismo que la versión en Python (rutas, costos, nodos expandidos, "
          "árbol y módulos):", all(por_alg.values()), por_alg)
    print(f"Error máximo vs NetworkX: betweenness {err:.1e}, betweenness por costo {err_p:.1e}, PageRank {err_pr:.1e}")
    print("La columna 'Igual a NetworkX' de Louvain compara la modularidad calculada en Rust con la de NetworkX "
          "para la misma partición (las particiones de Louvain dependen del orden aleatorio).")


# Versiones en Python puro (las de redes.py sin pasar por Rust), para medir la diferencia.
def _forzar_python(f):
    def g(*args, **kw):
        antes = redes.USAR_RUST
        redes.USAR_RUST = False
        try:
            return f(*args, **kw)
        finally:
            redes.USAR_RUST = antes
    return g


_a_estrella_py = _forzar_python(redes.algoritmo_a_estrella)
_ruta_bfs_py = _forzar_python(redes.ruta_bfs)
_bfs_py = _forzar_python(redes.bfs)
_kruskal_py = _forzar_python(redes.kruskal)
_modulos_py = _forzar_python(redes.modulos)

if __name__ == "__main__":
    main()

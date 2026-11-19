import json
import time

from redes import (Red, ruta_bfs, algoritmo_a_estrella, kruskal, modulos,
                   proteinas_puente, edmonds_karp)

red = None


def iniciar(carpeta):
    global red
    red = Red(carpeta)
    nodos = [{"nombre": red.idx_to_v[i], "tema": red.tema[red.idx_to_v[i]],
              "grado": red.grado[red.idx_to_v[i]]} for i in range(red.n)]
    return json.dumps({"nodos": nodos, "aristas": len(red.edges)})


def buscar_ruta(origen, destino, algoritmo):
    if origen not in red.v_to_idx or destino not in red.v_to_idx:
        return json.dumps({"error": "Elige proteínas válidas de la lista."})
    if origen == destino:
        return json.dumps({"error": "Origen y destino son la misma proteína."})
    a, b = red.v_to_idx[origen], red.v_to_idx[destino]
    t0 = time.perf_counter()
    expandidos = None
    if algoritmo == "ucs":
        ruta, _, expandidos = algoritmo_a_estrella(red.adj, a, b, usar_heuristica=False)
    elif algoritmo == "astar":
        ruta, _, expandidos = algoritmo_a_estrella(red.adj, a, b)
    else:
        ruta = ruta_bfs(red.adj, a, b)
    ms = (time.perf_counter() - t0) * 1000
    if ruta is None:
        return json.dumps({"error": "No existe ruta."})
    pasos = [red.puntaje(ruta[i], ruta[i + 1]) for i in range(len(ruta) - 1)]
    cruces = sum(1 for i in range(len(ruta) - 1) if red.es_puente(ruta[i], ruta[i + 1]))
    return json.dumps({
        "ruta": ruta,
        "nombres": [red.idx_to_v[i] for i in ruta],
        "temas": [red.tema[red.idx_to_v[i]] for i in ruta],
        "puntajes": pasos,
        "costo": sum(1000 - p for p in pasos),
        "minimo": min(pasos),
        "promedio": round(sum(pasos) / len(pasos), 1),
        "cruces": cruces,
        "expandidos": expandidos,
        "ms": round(ms, 2),
    })


def calcular_modulos(umbral):
    t0 = time.perf_counter()
    grupos = modulos(red.n, red.edges, int(umbral))
    ms = (time.perf_counter() - t0) * 1000
    return json.dumps({"total": len(grupos), "grupos": grupos[:8],
                       "tamanos": [len(g) for g in grupos[:10]], "ms": round(ms, 2)})


def calcular_arbol():
    t0 = time.perf_counter()
    mst, total = kruskal(red.n, red.edges)
    ms = (time.perf_counter() - t0) * 1000
    aristas = [[u, v, w, red.es_puente(u, v)] for u, v, w in mst]
    return json.dumps({"aristas": aristas, "total": total, "promedio": round(total / len(mst), 1),
                       "entre_temas": sum(1 for a in aristas if a[3]), "ms": round(ms, 2)})


def calcular_flujo(tema1, tema2):
    fuentes = [i for i in range(red.n) if red.tema[red.idx_to_v[i]] == tema1]
    sumideros = [i for i in range(red.n) if red.tema[red.idx_to_v[i]] == tema2]
    t0 = time.perf_counter()
    flujo, aumentos, corte = edmonds_karp(red.n, red.edges, fuentes, sumideros)
    ms = (time.perf_counter() - t0) * 1000
    cuenta = {}
    for u, v, _ in corte:
        cuenta[u] = cuenta.get(u, 0) + 1
        cuenta[v] = cuenta.get(v, 0) + 1
    top = sorted(cuenta.items(), key=lambda x: -x[1])[:10]
    return json.dumps({"flujo": flujo, "aumentos": aumentos, "corte": corte,
                       "top": [[red.idx_to_v[i], red.tema[red.idx_to_v[i]], c] for i, c in top],
                       "ms": round(ms, 2)})


def calcular_puentes(top):
    return json.dumps([[red.idx_to_v[i], red.tema[red.idx_to_v[i]], c, red.grado[red.idx_to_v[i]]]
                       for i, c in proteinas_puente(red, int(top))])

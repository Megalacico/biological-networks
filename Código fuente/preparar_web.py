"""Prepara web/ para publicar: el núcleo en WebAssembly y los datos de cada red.

    python preparar_web.py                 # red del TB2 y, si existe, la red completa del pipeline
    python preparar_web.py --sin-wasm      # no recompila el WebAssembly

Cada red queda en web/data/<clave>/ con:
  nodos.tsv     nombre, grado, grupo (tema o comunidad de Louvain), descripción corta
  aristas.bin   columnas binarias little-endian: origen u32[m], destino u32[m], puntaje u16[m]
  layout.csv    posiciones x, y por proteína
y web/data/redes.json lista las redes disponibles.

La red completa sale de `python -m pipeline construir --tb2` (datos/red/humana/tb2). Su layout se
calcula con DrL (igraph) sobre todas las aristas, ponderadas por puntaje, y tarda unos 4 minutos; se reutiliza si
ya existe (usa --rehacer-layout para recalcularlo).
"""

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys

import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.join(BASE, "..")
WEB = os.path.join(BASE, "web")
NUCLEO = os.path.join(RAIZ, "nucleo")

sys.path.insert(0, BASE)
import redes  # noqa: E402

REDES = [
    {"clave": "humana", "carpeta": os.path.join(RAIZ, "datos", "red", "humana", "tb2"),
     "titulo": "Proteoma humano completo", "fuente": "STRING, BioGRID, HIPPIE, BioPlex y OmniPath",
     "grupos": "comunidades"},
    {"clave": "tb2", "carpeta": os.path.join(RAIZ, "Dataset"),
     "titulo": "Red del TB2", "fuente": "STRING v12.5", "grupos": "temas"},
]


def compilar_wasm():
    if not (shutil.which("cargo") and shutil.which("wasm-bindgen")):
        # Pasa en el build de Cloudflare, que no tiene Rust: se publica el wasm ya incluido en el repo.
        print("[wasm] sin cargo o wasm-bindgen: se usa web/wasm/ tal como está en el repo")
        return
    subprocess.run(["cargo", "build", "--release", "--target", "wasm32-unknown-unknown",
                    "--no-default-features", "--features", "wasm"], cwd=NUCLEO, check=True)
    wasm = os.path.join(NUCLEO, "target", "wasm32-unknown-unknown", "release", "redes_nucleo.wasm")
    subprocess.run(["wasm-bindgen", "--target", "web", "--no-typescript",
                    "--out-dir", os.path.join(WEB, "wasm"), wasm], check=True)


def layout_drl(red, umbral=0):
    import igraph as ig

    fuertes = [(u, v, w) for u, v, w in red.edges if w >= umbral]
    g = ig.Graph(n=red.n, edges=[(u, v) for u, v, _ in fuertes])
    pesos = [w / 1000 for *_, w in fuertes]
    return np.array(g.layout_drl(weights=pesos, seed=np.random.default_rng(7).random((red.n, 2)).tolist()).coords)


def preparar_red(info, rehacer_layout):
    red = redes.Red(info["carpeta"])
    destino = os.path.join(WEB, "data", info["clave"])
    os.makedirs(destino, exist_ok=True)

    if info["grupos"] == "temas":
        nombres_grupo = sorted({red.tema[v] for v in red.vertices})
        grupo = [nombres_grupo.index(red.tema[v]) for v in red.vertices]
    else:
        comunidades = redes.comunidades_louvain(red, semilla=2026)
        grupo = [0] * red.n
        for k, c in enumerate(comunidades):
            for i in c:
                grupo[i] = k
        nombres_grupo = [f"Comunidad {k + 1}" for k in range(len(comunidades))]

    with open(os.path.join(destino, "nodos.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("nombre\tgrado\tgrupo\tdescripcion\n")
        for i, v in enumerate(red.vertices):
            d = " ".join(red.descripcion[v].replace("\t", " ").split())
            d = d if len(d) <= 90 else d[:87] + "…"
            f.write(f"{v}\t{red.grado[v]}\t{grupo[i]}\t{d}\n")

    e = np.array(red.edges, dtype=np.int64)
    with open(os.path.join(destino, "aristas.bin"), "wb") as f:
        f.write(e[:, 0].astype("<u4").tobytes())
        f.write(e[:, 1].astype("<u4").tobytes())
        f.write(e[:, 2].astype("<u2").tobytes())

    ruta_layout = os.path.join(destino, "layout.csv")
    if info["clave"] == "tb2":
        shutil.copy(os.path.join(info["carpeta"], "layout.csv"), ruta_layout)
    elif rehacer_layout or not os.path.exists(ruta_layout):
        print(f"[{info['clave']}] calculando layout DrL de {red.n:,} nodos…", flush=True)
        pos = layout_drl(red)
        with open(ruta_layout, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["nombre", "x", "y"])
            for i, v in enumerate(red.vertices):
                w.writerow([v, round(float(pos[i, 0]), 3), round(float(pos[i, 1]), 3)])

    print(f"[{info['clave']}] {red.n:,} proteínas, {len(red.edges):,} aristas, {len(nombres_grupo)} {info['grupos']}")
    return {"clave": info["clave"], "titulo": info["titulo"], "fuente": info["fuente"],
            "proteinas": red.n, "aristas": len(red.edges), "tipo_grupo": info["grupos"],
            "grupos": nombres_grupo}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sin-wasm", action="store_true")
    ap.add_argument("--rehacer-layout", action="store_true")
    args = ap.parse_args()
    if not args.sin_wasm:
        compilar_wasm()
    ruta_json = os.path.join(WEB, "data", "redes.json")
    previas = {}
    if os.path.exists(ruta_json):
        with open(ruta_json, encoding="utf-8") as f:
            previas = {r["clave"]: r for r in json.load(f)}
    disponibles = []
    for info in REDES:
        if os.path.exists(os.path.join(info["carpeta"], "aristas.csv")):
            disponibles.append(preparar_red(info, args.rehacer_layout))
        elif info["clave"] in previas and os.path.exists(os.path.join(WEB, "data", info["clave"], "aristas.bin")):
            # datos/ no se sube al repo (p. ej. en el build de Cloudflare): se conservan los ya generados.
            print(f"[{info['clave']}] no está {info['carpeta']}; se conservan los datos ya generados en web/data/")
            disponibles.append(previas[info["clave"]])
        else:
            print(f"[{info['clave']}] no está {info['carpeta']}; corre: python -m pipeline construir --tb2")
    with open(ruta_json, "w", encoding="utf-8") as f:
        json.dump(disponibles, f, ensure_ascii=False, indent=1)
    print("web/ lista para publicar")


if __name__ == "__main__":
    main()

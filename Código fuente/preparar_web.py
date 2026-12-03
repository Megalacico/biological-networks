"""Prepara web/ para publicar: el núcleo en WebAssembly y los datos de cada red.

    python preparar_web.py                 # proteoma completo (si existe datos/) y red del TB2
    python preparar_web.py --sin-wasm      # no recompila el WebAssembly

Cada red queda en web/data/<clave>/ con:
  nodos.tsv       nombre, grado, ensembl, uniprot, entrez, nombre de la proteína
  funciones.tsv   nombre, función resumida (se carga solo al abrir la ficha de una proteína)
  alias.tsv       alias o ID (en mayúsculas) -> nombre en la red: símbolos previos, UniProt, Ensembl, Entrez
  aristas.bin     columnas binarias little-endian: origen u16[m], destino u16[m], puntaje u16[m]
  evidencia.bin   (solo proteoma) columnas u8[m]: clases, fuentes, experimental, base de datos,
                  textmining, signo, publicaciones (ver CLASES y FUENTES abajo)
y web/data/redes.json lista las redes disponibles.

La red completa sale de `python -m pipeline construir` (datos/red/humana/*.parquet). Los alias salen de
HGNC (se descarga a datos/crudos/hgnc/ la primera vez). El build de Cloudflare no tiene datos/ ni Rust:
en ese caso no se regenera nada y se publican los archivos que están en el repo (solo usa la
biblioteca estándar, sin pandas).
"""

import argparse
import json
import os
import shutil
import subprocess
import urllib.request

BASE = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.join(BASE, "..")
WEB = os.path.join(BASE, "web")
NUCLEO = os.path.join(RAIZ, "nucleo")
DATOS = os.path.join(RAIZ, "datos")
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC = os.path.join(DATOS, "crudos", "hgnc", "hgnc_complete_set.txt")

# Bits de la columna "clases" de evidencia.bin. Un canal de STRING cuenta desde 400 (confianza media).
CLASES = {"fisica": 1, "base_datos": 2, "textmining": 4, "prediccion": 8}
# Bits de la columna "fuentes".
FUENTES = {"string": 1, "biogrid": 2, "hippie": 4, "bioplex": 8, "omnipath": 16, "biogrid_baja_escala": 32}
UMBRAL_CANAL = 400

REDES = [
    {"clave": "humana", "titulo": "Proteoma humano completo",
     "fuente": "STRING v12.5, BioGRID, HIPPIE, BioPlex y OmniPath"},
    {"clave": "tb2", "titulo": "Red del TB2 (1 500 proteínas)", "fuente": "STRING v12.5"},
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


# --------------------------------------------------------------------------- lectura de cada red


def leer_humana():
    import pandas as pd
    carpeta = os.path.join(DATOS, "red", "humana")
    if not os.path.exists(os.path.join(carpeta, "aristas.parquet")):
        return None
    nodos = pd.read_parquet(os.path.join(carpeta, "nodos.parquet"))
    aristas = pd.read_parquet(os.path.join(carpeta, "aristas.parquet"))
    # Mismos nombres que exportar_tb2 del pipeline: el símbolo, o símbolo_ID si está repetido.
    simbolo = nodos["simbolo"].fillna(nodos["id"])
    repetido = simbolo.duplicated(keep=False)
    nodos["nombre_red"] = simbolo.where(~repetido, simbolo + "_" + nodos["id"])
    nodos["proteina"] = nodos["nombre"].fillna("").map(nombre_corto)
    nodos["funcion"] = nodos["anotacion"].fillna("").map(funcion_corta)
    nodos["entrez"] = nodos["entrez"].fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
    indice = dict(zip(nodos["id"], range(len(nodos))))
    origen = aristas["a"].map(indice).to_numpy()
    destino = aristas["b"].map(indice).to_numpy()
    return nodos, origen, destino, aristas["puntaje"].to_numpy(), evidencia(aristas)


def leer_tb2():
    import pandas as pd
    carpeta = os.path.join(RAIZ, "Dataset")
    nodos = pd.read_csv(os.path.join(carpeta, "nodos.csv"))
    aristas = pd.read_csv(os.path.join(carpeta, "aristas.csv"))
    nodos["nombre_red"] = nodos["nombre"]
    nodos["id"] = nodos["nombre"]
    nodos["uniprot"] = ""
    nodos["entrez"] = ""
    texto = nodos["descripcion"].fillna("")
    nodos["proteina"] = texto.str.split(";").str[0].map(nombre_corto)
    nodos["funcion"] = texto.map(funcion_corta)
    indice = dict(zip(nodos["nombre"], range(len(nodos))))
    return (nodos, aristas["origen"].map(indice).to_numpy(), aristas["destino"].map(indice).to_numpy(),
            aristas["puntaje"].to_numpy(), None)


def nombre_corto(texto: str) -> str:
    """'Myc proto-oncogene protein (Class E ...) (...)' -> 'Myc proto-oncogene protein'."""
    t = str(texto).split(" (")[0].strip()
    return t if len(t) <= 80 else t[:77] + "…"


def funcion_corta(texto: str) -> str:
    """Anotación de STRING sin el nombre inicial, recortada a unas dos frases."""
    partes = [p.strip() for p in str(texto).replace("\t", " ").split(";") if p.strip()]
    t = " ".join("; ".join(partes[1:] if len(partes) > 1 else partes).split())
    return t if len(t) <= 320 else t[:317].rsplit(" ", 1)[0] + "…"


def evidencia(a) -> dict:
    """Columnas u8 por arista: clases de evidencia, fuentes y detalle de los canales de STRING."""
    import numpy as np
    col = lambda c: a[c].fillna(0).to_numpy() if c in a else np.zeros(len(a))  # noqa: E731
    fuentes_txt = a["fuentes"].fillna("")
    tiene = lambda f: fuentes_txt.str.contains(rf"(?:^|\|){f}(?:\||$)").to_numpy()  # noqa: E731

    exp, db, txt = col("string_experimental"), col("string_database"), col("string_textmining")
    prediccion = np.max([col(c) for c in ("string_coexpression", "string_neighborhood",
                                          "string_fusion", "string_cooccurence")], axis=0)
    baja_escala = a["biogrid_baja_escala"].fillna(False).astype(bool).to_numpy() if "biogrid_baja_escala" in a \
        else np.zeros(len(a), bool)
    fisica = tiene("biogrid") | tiene("hippie") | tiene("bioplex") | tiene("intact") | \
        (exp >= UMBRAL_CANAL) | (col("string_fisica") >= UMBRAL_CANAL)
    base = tiene("omnipath") | (db >= UMBRAL_CANAL)

    clases = (fisica * CLASES["fisica"] + base * CLASES["base_datos"] +
              (txt >= UMBRAL_CANAL) * CLASES["textmining"] + (prediccion >= UMBRAL_CANAL) * CLASES["prediccion"])
    # Aristas que solo pasan el umbral por el puntaje combinado de STRING: se clasifican por su canal mayor.
    sin_clase = clases == 0
    if sin_clase.any():
        mayor = np.argmax(np.vstack([exp, db, txt, prediccion]), axis=0)
        valor = np.array([CLASES["fisica"], CLASES["base_datos"], CLASES["textmining"], CLASES["prediccion"]])
        clases[sin_clase] = valor[mayor[sin_clase]]

    fuentes = np.zeros(len(a), np.int64)
    for f in ("string", "biogrid", "hippie", "bioplex", "omnipath"):
        fuentes += tiene(f) * FUENTES[f]
    fuentes += baja_escala * FUENTES["biogrid_baja_escala"]

    # Regulación según OmniPath ("A>B:+|B>A:-"): bit 1 = a regula a b, 2 = b regula a a,
    # 4 = activa, 8 = inhibe.
    signo = np.zeros(len(a), np.int64)
    if "omnipath_signo" in a:
        for k, (ida, texto) in enumerate(zip(a["a"].to_numpy(), a["omnipath_signo"].fillna("").to_numpy())):
            if not texto:
                continue
            for parte in str(texto).split("|"):
                par, _, s = parte.partition(":")
                fuente = par.split(">")[0]
                signo[k] |= 1 if fuente == ida else 2
                signo[k] |= 4 if s == "+" else 8 if s == "-" else 0

    pubs = np.maximum(col("biogrid_pubs"), col("omnipath_n_refs"))
    a8 = lambda x: np.clip(np.round(x), 0, 255).astype(np.uint8)  # noqa: E731
    return {"clases": a8(clases), "fuentes": a8(fuentes), "experimental": a8(exp / 4),
            "base_datos": a8(db / 4), "textmining": a8(txt / 4), "signo": a8(signo), "publicaciones": a8(pubs)}


# --------------------------------------------------------------------------- alias (HGNC)


def leer_hgnc():
    import pandas as pd
    if not os.path.exists(HGNC):
        try:
            os.makedirs(os.path.dirname(HGNC), exist_ok=True)
            print("[hgnc] descargando la tabla de símbolos de HGNC…", flush=True)
            urllib.request.urlretrieve(HGNC_URL, HGNC)
        except OSError as e:
            print(f"[hgnc] no se pudo descargar ({e}); se omiten alias")
            return None
    return pd.read_csv(HGNC, sep="\t", dtype=str, low_memory=False)


def agregar_ids_hgnc(nodos, hgnc):
    """Completa ensembl (y uniprot/entrez si faltan) cruzando por UniProt y luego por símbolo."""
    nodos["ensembl"] = ""
    if hgnc is None:
        return nodos
    h = hgnc[hgnc["status"] == "Approved"]
    por_uniprot, por_simbolo = {}, {}
    for _, f in h.iterrows():
        datos = (f["ensembl_gene_id"] if isinstance(f["ensembl_gene_id"], str) else "",
                 f["entrez_id"] if isinstance(f["entrez_id"], str) else "",
                 str(f["uniprot_ids"]).split("|")[0] if isinstance(f["uniprot_ids"], str) else "")
        por_simbolo[f["symbol"]] = datos
        for u in str(f["uniprot_ids"]).split("|"):
            if u and u != "nan":
                por_uniprot.setdefault(u, datos)
    ens, ent, uni = [], [], []
    for _, n in nodos.iterrows():
        d = por_uniprot.get(n["uniprot"]) if n["uniprot"] else None
        d = d or por_simbolo.get(str(n["nombre_red"]).split("_")[0]) or ("", "", "")
        ens.append(d[0])
        ent.append(n["entrez"] or d[1])
        uni.append(n["uniprot"] or d[2])
    nodos["ensembl"], nodos["entrez"], nodos["uniprot"] = ens, ent, uni
    return nodos


def alias(nodos, hgnc) -> dict:
    """alias en mayúsculas -> nombre en la red. Los alias ambiguos se descartan."""
    nombres = set(nodos["nombre_red"])
    candidatos = {}

    def agregar(a, nombre):
        a = str(a).strip().upper()
        if a and a != "NAN" and nombre in nombres:
            candidatos.setdefault(a, set()).add(nombre)

    for _, n in nodos.iterrows():
        for c in ("uniprot", "ensembl", "entrez", "id"):
            agregar(n.get(c, ""), n["nombre_red"])
        agregar(str(n["nombre_red"]).split("_")[0], n["nombre_red"])
    if hgnc is not None:
        simbolo_a_nombre = {str(v).split("_")[0]: v for v in nodos["nombre_red"]}
        for _, f in hgnc[hgnc["status"] == "Approved"].iterrows():
            nombre = simbolo_a_nombre.get(f["symbol"])
            if not nombre:
                continue
            for c in ("alias_symbol", "prev_symbol"):
                if isinstance(f[c], str):
                    for a in f[c].split("|"):
                        agregar(a, nombre)
    oficiales = {str(v).upper() for v in nombres}
    return {a: next(iter(s)) for a, s in candidatos.items()
            if len(s) == 1 and a not in oficiales}


# --------------------------------------------------------------------------- escritura


def escribir(info, leido, hgnc):
    import numpy as np
    nodos, origen, destino, puntaje, ev = leido
    if np.isnan(origen.astype(float)).any() or len(nodos) >= 65536:
        raise SystemExit(f"[{info['clave']}] aristas con proteínas desconocidas o red demasiado grande")
    destino_dir = os.path.join(WEB, "data", info["clave"])
    os.makedirs(destino_dir, exist_ok=True)
    for viejo in ("layout.csv",):
        if os.path.exists(os.path.join(destino_dir, viejo)):
            os.remove(os.path.join(destino_dir, viejo))

    # Grado y orden de los nodos tal cual vienen (el pipeline ya los ordena por grado).
    grado = np.bincount(np.concatenate([origen, destino]).astype(int), minlength=len(nodos))
    nodos = agregar_ids_hgnc(nodos, hgnc)
    limpio = lambda s: " ".join(str(s).replace("\t", " ").split()) if isinstance(s, str) else ""  # noqa: E731
    with open(os.path.join(destino_dir, "nodos.tsv"), "w", encoding="utf-8", newline="") as f:
        f.write("nombre\tgrado\tensembl\tuniprot\tentrez\tproteina\n")
        for i, n in enumerate(nodos.itertuples()):
            f.write(f"{n.nombre_red}\t{grado[i]}\t{n.ensembl}\t{n.uniprot}\t{n.entrez}\t{limpio(n.proteina)}\n")
    with open(os.path.join(destino_dir, "funciones.tsv"), "w", encoding="utf-8", newline="") as f:
        for n in nodos.itertuples():
            f.write(f"{n.nombre_red}\t{limpio(n.funcion)}\n")
    tabla = alias(nodos, hgnc)
    with open(os.path.join(destino_dir, "alias.tsv"), "w", encoding="utf-8", newline="") as f:
        for a in sorted(tabla):
            f.write(f"{a}\t{tabla[a]}\n")

    with open(os.path.join(destino_dir, "aristas.bin"), "wb") as f:
        f.write(origen.astype("<u2").tobytes())
        f.write(destino.astype("<u2").tobytes())
        f.write(puntaje.astype("<u2").tobytes())
    ruta_ev = os.path.join(destino_dir, "evidencia.bin")
    if ev is not None:
        with open(ruta_ev, "wb") as f:
            for c in ("clases", "fuentes", "experimental", "base_datos", "textmining", "signo", "publicaciones"):
                f.write(ev[c].tobytes())
    elif os.path.exists(ruta_ev):
        os.remove(ruta_ev)

    print(f"[{info['clave']}] {len(nodos):,} proteínas, {len(origen):,} aristas, {len(tabla):,} alias")
    return {**info, "proteinas": int(len(nodos)), "aristas": int(len(origen)),
            "puntaje_min": int(puntaje.min()), "evidencia": ev is not None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sin-wasm", action="store_true")
    args = ap.parse_args()
    if not args.sin_wasm:
        compilar_wasm()
    ruta_json = os.path.join(WEB, "data", "redes.json")
    if not os.path.isdir(DATOS) and os.path.exists(ruta_json):
        # Build de Cloudflare: sin datos/ (ni pandas) se publican tal cual los archivos del repo.
        print("[datos] no existe datos/; se publican los archivos de web/data/ que están en el repo")
        return
    previas = {}
    if os.path.exists(ruta_json):
        with open(ruta_json, encoding="utf-8") as f:
            previas = {r["clave"]: r for r in json.load(f)}
    lectores = {"humana": leer_humana, "tb2": leer_tb2}
    hgnc = None
    disponibles = []
    for info in REDES:
        leido = lectores[info["clave"]]()
        if leido is not None:
            if hgnc is None:
                hgnc = leer_hgnc()
            disponibles.append(escribir(info, leido, hgnc))
        elif info["clave"] in previas and os.path.exists(os.path.join(WEB, "data", info["clave"], "aristas.bin")):
            # datos/ no se sube al repo (p. ej. en el build de Cloudflare): se conservan los ya generados.
            print(f"[{info['clave']}] sin datos de origen; se conservan los archivos ya generados en web/data/")
            disponibles.append(previas[info["clave"]])
        else:
            print(f"[{info['clave']}] sin datos; corre: python -m pipeline todo")
    with open(ruta_json, "w", encoding="utf-8") as f:
        json.dump(disponibles, f, ensure_ascii=False, indent=1)
    print("web/ lista para publicar")


if __name__ == "__main__":
    main()

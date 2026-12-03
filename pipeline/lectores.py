"""Lectores por fuente: convierten cada archivo crudo en una tabla por par de proteínas.

Todas las funciones devuelven un DataFrame con:
    a, b         IDs de nodo (UniProt o, si no hay, ID de STRING), con a < b
    <columnas>   métricas propias de la fuente, ya agregadas por par
Las interacciones son no dirigidas; los autolazos (a == b) se descartan.
"""

import io
import zipfile

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv

from .fuentes import STRING_VERSION, TAXON_HUMANO, ruta_cruda
from .mapeo import Mapeo

CANALES_STRING = [
    "neighborhood",
    "fusion",
    "cooccurence",
    "coexpression",
    "experimental",
    "database",
    "textmining",
]


def _ordenar_par(df: pd.DataFrame) -> pd.DataFrame:
    """Descarta pares sin mapear y autolazos, y deja a < b."""
    df = df.dropna(subset=["a", "b"])
    df = df[df["a"] != df["b"]].copy()
    invertir = df["a"] > df["b"]
    df.loc[invertir, ["a", "b"]] = df.loc[invertir, ["b", "a"]].to_numpy()
    return df


def _unir_textos(serie: pd.Series) -> str:
    vistos = set()
    for v in serie.dropna():
        vistos.update(x for x in str(v).split("|") if x)
    return "|".join(sorted(vistos))


def _unir_uno(valor) -> str:
    if not isinstance(valor, str):
        return ""
    return "|".join(sorted({x for x in valor.split("|") if x}))


def _agregar(df: pd.DataFrame, **spec) -> pd.DataFrame:
    """groupby(a, b).agg(**spec), pero solo sobre los pares repetidos (mucho más rápido)."""
    rep = df.duplicated(["a", "b"], keep=False)
    unicos = df.loc[~rep, ["a", "b"]].copy()
    for nuevo, (col, func) in spec.items():
        v = df.loc[~rep, col]
        if func == "size":
            v = 1
        elif func == "nunique":
            v = v.notna().astype(int)
        elif func == "any":
            v = v.astype(bool)
        elif func is _unir_textos:
            v = v.map(_unir_uno)
        unicos[nuevo] = v
    repetidos = df[rep].groupby(["a", "b"]).agg(**spec).reset_index()
    return pd.concat([unicos, repetidos], ignore_index=True)


# --------------------------------------------------------------------------- STRING


def _leer_string_links(ruta, columnas_int: list, mapeo: Mapeo) -> pd.DataFrame:
    tipos = {"protein1": pa.string(), "protein2": pa.string(), **{c: pa.int16() for c in columnas_int}}
    tabla = pacsv.read_csv(
        ruta,
        parse_options=pacsv.ParseOptions(delimiter=" "),
        convert_options=pacsv.ConvertOptions(column_types=tipos),
    )
    # Cada par aparece dos veces (A-B y B-A): nos quedamos con una.
    tabla = tabla.filter(pc.less(tabla["protein1"], tabla["protein2"]))
    df = tabla.to_pandas()
    for col in ("protein1", "protein2"):
        cat = df[col].astype("category")
        cat = cat.cat.rename_categories([mapeo.desde_string(s) for s in cat.cat.categories])
        df[col] = cat.astype(str)
    df = df.rename(columns={"protein1": "a", "protein2": "b"})
    df = _ordenar_par(df)
    if df.duplicated(["a", "b"]).any():
        # Dos ENSP que mapean al mismo UniProt: nos quedamos con el máximo por canal.
        df = df.groupby(["a", "b"], as_index=False).max()
    return df.reset_index(drop=True)


def leer_string(mapeo: Mapeo, ruta_detallado=None, ruta_fisico=None) -> pd.DataFrame:
    ruta_detallado = ruta_detallado or ruta_cruda(
        "string", f"{TAXON_HUMANO}.protein.links.detailed.v{STRING_VERSION}.txt.gz"
    )
    ruta_fisico = ruta_fisico or ruta_cruda(
        "string", f"{TAXON_HUMANO}.protein.physical.links.detailed.v{STRING_VERSION}.txt.gz"
    )
    det = _leer_string_links(ruta_detallado, CANALES_STRING + ["combined_score"], mapeo)
    det = det.rename(columns={c: f"string_{c}" for c in CANALES_STRING})
    det = det.rename(columns={"combined_score": "string_combined"})

    fis = _leer_string_links(ruta_fisico, ["experimental", "database", "textmining", "combined_score"], mapeo)
    fis = fis[["a", "b", "combined_score"]].rename(columns={"combined_score": "string_fisica"})

    df = det.merge(fis, on=["a", "b"], how="left")
    df["string_fisica"] = df["string_fisica"].fillna(0).astype("int16")
    return df


def leer_info_string(ruta=None) -> pd.DataFrame:
    ruta = ruta or ruta_cruda("string", f"{TAXON_HUMANO}.protein.info.v{STRING_VERSION}.txt.gz")
    df = pd.read_csv(ruta, sep="\t", dtype=str)
    return df.rename(
        columns={
            "#string_protein_id": "string_id",
            "preferred_name": "simbolo_string",
            "protein_size": "longitud",
            "annotation": "anotacion",
        }
    )


# --------------------------------------------------------------------------- BioGRID


_COLS_BIOGRID = {
    "Entrez Gene Interactor A": "entrez_a",
    "Entrez Gene Interactor B": "entrez_b",
    "SWISS-PROT Accessions Interactor A": "sp_a",
    "SWISS-PROT Accessions Interactor B": "sp_b",
    "Experimental System": "metodo",
    "Experimental System Type": "tipo",
    "Publication Source": "publicacion",
    "Organism ID Interactor A": "org_a",
    "Organism ID Interactor B": "org_b",
    "Throughput": "escala",
}


# Interacciones proteína-ARN: no son proteína-proteína.
_METODOS_NO_PPI = {"Affinity Capture-RNA", "Protein-RNA"}


def _abrir_biogrid(ruta):
    """Devuelve un flujo de texto con el/los archivos tab3 humanos dentro del zip."""
    z = zipfile.ZipFile(ruta)
    nombres = [n for n in z.namelist() if n.endswith(".tab3.txt")]
    humanos = [n for n in nombres if "Homo_sapiens" in n]
    return z, (humanos or nombres)


def leer_biogrid(mapeo: Mapeo, ruta=None, prefijo: str = "biogrid") -> pd.DataFrame:
    ruta = ruta or ruta_cruda("biogrid", "BIOGRID-MV-Physical-LATEST.tab3.zip")
    z, nombres = _abrir_biogrid(ruta)
    partes = []
    for nombre in nombres:
        with z.open(nombre) as f:
            for trozo in pd.read_csv(
                f, sep="\t", dtype=str, usecols=list(_COLS_BIOGRID), chunksize=500_000, na_values=["-"]
            ):
                trozo = trozo.rename(columns=_COLS_BIOGRID)
                trozo = trozo[
                    (trozo["org_a"] == str(TAXON_HUMANO))
                    & (trozo["org_b"] == str(TAXON_HUMANO))
                    & (trozo["tipo"] == "physical")
                    & ~trozo["metodo"].isin(_METODOS_NO_PPI)
                ]
                partes.append(trozo)
    df = pd.concat(partes, ignore_index=True)

    def resolver(sp, entrez):
        for ac in str(sp).split("|") if isinstance(sp, str) else []:
            r = mapeo.desde_uniprot(ac)
            if r:
                return r
        return mapeo.desde_entrez(entrez)

    df["a"] = [resolver(s, e) for s, e in zip(df["sp_a"], df["entrez_a"])]
    df["b"] = [resolver(s, e) for s, e in zip(df["sp_b"], df["entrez_b"])]
    df = _ordenar_par(df)
    df["baja_escala"] = df["escala"].fillna("").str.contains("Low Throughput")
    return _agregar(
        df,
        **{
            f"{prefijo}_n": ("metodo", "size"),
            f"{prefijo}_pubs": ("publicacion", "nunique"),
            f"{prefijo}_metodos": ("metodo", _unir_textos),
            f"{prefijo}_baja_escala": ("baja_escala", "any"),
        },
    )


# --------------------------------------------------------------------------- HIPPIE


def leer_hippie(mapeo: Mapeo, ruta=None) -> pd.DataFrame:
    ruta = ruta or ruta_cruda("hippie", "HIPPIE-current.txt.gz")
    df = pd.read_csv(ruta, sep="\t", dtype=str)
    if "uniprot_accession_A" not in df.columns:
        # Formato antiguo sin cabecera: nombre_A, entrez_A, nombre_B, entrez_B, score, info
        df = pd.read_csv(ruta, sep="\t", dtype=str, header=None)
        df.columns = ["uniprot_name_A", "entrez_A", "uniprot_name_B", "entrez_B", "score", "info"]
        df["uniprot_accession_A"] = df["uniprot_name_A"].map(mapeo.nombre_a_uniprot)
        df["uniprot_accession_B"] = df["uniprot_name_B"].map(mapeo.nombre_a_uniprot)

    def resolver(ac, entrez):
        return mapeo.desde_uniprot(ac) or mapeo.desde_entrez(entrez)

    df["a"] = [resolver(x, e) for x, e in zip(df["uniprot_accession_A"], df["entrez_A"])]
    df["b"] = [resolver(x, e) for x, e in zip(df["uniprot_accession_B"], df["entrez_B"])]
    df = _ordenar_par(df)
    df["hippie_score"] = pd.to_numeric(df["score"], errors="coerce")
    df["hippie_fuentes"] = df["info"].str.extract(r"sources:([^;]*)", expand=False).str.replace(",", "|")
    return _agregar(df, hippie_score=("hippie_score", "max"), hippie_fuentes=("hippie_fuentes", _unir_textos))


# --------------------------------------------------------------------------- BioPlex


def leer_bioplex(mapeo: Mapeo, rutas=None) -> pd.DataFrame:
    rutas = rutas or {
        "HEK293T": ruta_cruda("bioplex", "BioPlex_293T_Network_10K_Dec_2019.tsv"),
        "HCT116": ruta_cruda("bioplex", "BioPlex_HCT116_Network_5.5K_Dec_2019.tsv"),
    }
    partes = []
    for linea, ruta in rutas.items():
        df = pd.read_csv(ruta, sep="\t", dtype={"GeneA": str, "GeneB": str})
        df["linea"] = linea
        partes.append(df)
    df = pd.concat(partes, ignore_index=True)

    def resolver(ac, entrez):
        return mapeo.desde_uniprot(ac) or mapeo.desde_entrez(entrez)

    df["a"] = [resolver(x, e) for x, e in zip(df["UniprotA"], df["GeneA"])]
    df["b"] = [resolver(x, e) for x, e in zip(df["UniprotB"], df["GeneB"])]
    df = _ordenar_par(df)
    return _agregar(df, bioplex_pint=("pInt", "max"), bioplex_lineas=("linea", _unir_textos))


# --------------------------------------------------------------------------- OmniPath


def _bool(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin({"true", "1"})


def leer_omnipath(mapeo: Mapeo, ruta=None) -> pd.DataFrame:
    ruta = ruta or ruta_cruda("omnipath", "omnipath_interacciones.tsv")
    df = pd.read_csv(ruta, sep="\t", dtype=str)
    df = df[df["type"] == "post_translational"]
    df = df.assign(a=df["source"].map(mapeo.desde_uniprot), b=df["target"].map(mapeo.desde_uniprot))
    # Conservamos la dirección original antes de ordenar el par.
    dirigida = _bool(df["consensus_direction"]) | _bool(df["is_directed"])
    estim = _bool(df["consensus_stimulation"]) | _bool(df["is_stimulation"])
    inhib = _bool(df["consensus_inhibition"]) | _bool(df["is_inhibition"])
    signo = np.select([estim & ~inhib, inhib & ~estim, estim & inhib], ["+", "-", "+/-"], "")
    df["omnipath_direccion"] = np.where(dirigida, df["a"].astype(str) + ">" + df["b"].astype(str), "")
    df["omnipath_signo"] = np.where(signo != "", df["omnipath_direccion"] + ":" + signo, "")
    df["n_fuentes"] = df["sources"].fillna("").str.count(";") + 1
    df["n_refs"] = df["references"].fillna("").map(lambda r: len({x.split(":")[-1] for x in r.split(";") if x}))
    df = _ordenar_par(df)
    agg = df.groupby(["a", "b"]).agg(
        omnipath_n_fuentes=("n_fuentes", "max"),
        omnipath_n_refs=("n_refs", "max"),
        omnipath_fuentes=("sources", lambda s: _unir_textos(s.str.replace(";", "|"))),
        omnipath_direccion=("omnipath_direccion", _unir_textos),
        omnipath_signo=("omnipath_signo", _unir_textos),
    )
    return agg.reset_index()


# --------------------------------------------------------------------------- IntAct


def _ids_uniprot(campo: str) -> list:
    return [x.split(":", 1)[1] for x in campo.split("|") if x.startswith("uniprotkb:")]


def leer_intact(mapeo: Mapeo, ruta=None) -> pd.DataFrame:
    """Lee el MITAB 2.7 de IntAct en flujo (no hace falta descomprimir el zip de ~1.2 GB)."""
    ruta = ruta or ruta_cruda("intact", "intact_human.zip")
    z = zipfile.ZipFile(ruta)
    nombre = next(n for n in z.namelist() if n.endswith(".txt") and "negative" not in n)
    filas = []
    with z.open(nombre) as crudo:
        f = io.TextIOWrapper(crudo, encoding="utf-8", errors="replace")
        next(f)
        for linea in f:
            c = linea.rstrip("\n").split("\t")
            if len(c) < 15 or "taxid:9606" not in c[9] or "taxid:9606" not in c[10]:
                continue
            a = next((r for r in map(mapeo.desde_uniprot, _ids_uniprot(c[0] + "|" + c[2])) if r), None)
            b = next((r for r in map(mapeo.desde_uniprot, _ids_uniprot(c[1] + "|" + c[3])) if r), None)
            if not a or not b:
                continue
            miscore = next(
                (float(x.split(":", 1)[1]) for x in c[14].split("|") if x.startswith("intact-miscore:")), np.nan
            )
            metodo = c[6].split("(", 1)[-1].rstrip(")") if "(" in c[6] else c[6]
            filas.append((a, b, miscore, metodo, c[13]))
    df = pd.DataFrame(filas, columns=["a", "b", "miscore", "metodo", "id"])
    df = _ordenar_par(df)
    return _agregar(
        df,
        intact_miscore=("miscore", "max"),
        intact_n=("id", "nunique"),
        intact_metodos=("metodo", _unir_textos),
    )


LECTORES = {
    "string": leer_string,
    "biogrid": leer_biogrid,
    "biogrid_completo": lambda m: leer_biogrid(
        m, ruta_cruda("biogrid_completo", "BIOGRID-ORGANISM-LATEST.tab3.zip"), prefijo="biogrid_completo"
    ),
    "hippie": leer_hippie,
    "bioplex": leer_bioplex,
    "omnipath": leer_omnipath,
    "intact": leer_intact,
}

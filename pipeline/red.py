"""Preparación, unión y filtrado de la red."""

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import lectores
from .fuentes import FUENTES, INTERMEDIO, REDES, ruta_cruda
from .mapeo import construir_mapeo, leer_alias_string

# Prior de STRING: probabilidad de que dos proteínas al azar estén asociadas.
PRIOR_STRING = 0.041
FUENTES_FISICAS = {"biogrid", "biogrid_completo", "hippie", "bioplex", "intact"}


# --------------------------------------------------------------------------- preparar


def preparar(fuentes, salida: Path = INTERMEDIO) -> None:
    """Lee los crudos de cada fuente y guarda una tabla por par en datos/intermedio/."""
    salida.mkdir(parents=True, exist_ok=True)
    alias_ruta = ruta_cruda("string", "")
    alias = leer_alias_string() if any(alias_ruta.glob("*.aliases.*")) else None
    mapeo = construir_mapeo(alias=alias)

    proteinas = mapeo.proteinas
    if any(alias_ruta.glob("*.protein.info.*")):
        info = lectores.leer_info_string()
        proteinas = proteinas.merge(
            info[["string_id", "simbolo_string", "anotacion"]], on="string_id", how="left"
        )
        # Proteínas de STRING sin entrada revisada en UniProt: se conservan con su ID de STRING.
        sin_uniprot = info[~info["string_id"].isin(mapeo.string_a_uniprot)]
        extra = pd.DataFrame(
            {
                "uniprot": None,
                "simbolo": sin_uniprot["simbolo_string"],
                "nombre": None,
                "string_id": sin_uniprot["string_id"],
                "simbolo_string": sin_uniprot["simbolo_string"],
                "anotacion": sin_uniprot["anotacion"],
            }
        )
        proteinas = pd.concat([proteinas, extra], ignore_index=True)
    proteinas.insert(0, "id", proteinas["uniprot"].fillna(proteinas["string_id"]))
    proteinas.to_parquet(salida / "proteinas.parquet", index=False)
    print(f"[proteinas] {len(proteinas):,} proteínas en la tabla maestra")

    for clave in fuentes:
        print(f"[{clave}] leyendo…", flush=True)
        df = lectores.LECTORES[clave](mapeo)
        df.to_parquet(salida / f"{clave}.parquet", index=False)
        nodos = pd.unique(df[["a", "b"]].to_numpy().ravel())
        print(f"[{clave}] {len(df):,} pares, {len(nodos):,} proteínas")


# --------------------------------------------------------------------------- construir


@dataclass
class Parametros:
    fuentes: list = field(default_factory=lambda: ["string", "biogrid", "hippie", "bioplex", "omnipath"])
    string_min: int = 700
    canales: list | None = None  # p. ej. ["experimental", "database"]; None = combined_score
    hippie_min: float = 0.73
    bioplex_min: float = 0.75
    intact_min: float = 0.45
    min_fuentes: int = 1
    solo_fisicas: bool = False


def puntaje_canales(df: pd.DataFrame, canales: list) -> pd.Series:
    """Recalcula el puntaje combinado de STRING usando solo algunos canales.

    Es la fórmula de STRING: se quita el prior a cada canal, se combinan como
    probabilidades independientes y se vuelve a sumar el prior. (STRING además corrige
    textmining y cooccurence por homología; aquí no, así que es una aproximación.)
    """
    sin_prior = []
    for c in canales:
        s = df[f"string_{c}"].fillna(0).to_numpy(dtype=float) / 1000
        sin_prior.append(np.clip((s - PRIOR_STRING) / (1 - PRIOR_STRING), 0, 1))
    if not sin_prior:
        return pd.Series(0, index=df.index)
    comb = 1 - np.prod([1 - s for s in sin_prior], axis=0)
    comb = comb + PRIOR_STRING * (1 - comb)
    # Sin evidencia en esos canales el resultado sería solo el prior: lo dejamos en 0.
    comb[np.all([s == 0 for s in sin_prior], axis=0)] = 0
    return pd.Series(np.round(comb * 1000).astype(int), index=df.index)


def unir(fuentes, carpeta: Path = INTERMEDIO) -> pd.DataFrame:
    tabla = None
    for clave in fuentes:
        ruta = carpeta / f"{clave}.parquet"
        if not ruta.exists():
            raise FileNotFoundError(f"Falta {ruta}. Corre primero: python -m pipeline preparar --fuentes {clave}")
        df = pd.read_parquet(ruta)
        tabla = df if tabla is None else tabla.merge(df, on=["a", "b"], how="outer")
    return tabla


def _soportes(df: pd.DataFrame, p: Parametros) -> dict:
    """Máscara booleana por fuente: ¿esta fuente respalda la arista con los umbrales dados?"""
    s = {}
    if "string" in p.fuentes:
        col = "string_fisica" if p.solo_fisicas else "string_puntaje"
        s["string"] = df[col].fillna(0) >= p.string_min
    if "biogrid" in p.fuentes:
        s["biogrid"] = df["biogrid_n"].fillna(0) > 0
    if "biogrid_completo" in p.fuentes:
        s["biogrid_completo"] = df["biogrid_completo_n"].fillna(0) > 0
    if "hippie" in p.fuentes:
        s["hippie"] = df["hippie_score"].fillna(0) >= p.hippie_min
    if "bioplex" in p.fuentes:
        s["bioplex"] = df["bioplex_pint"].fillna(0) >= p.bioplex_min
    if "intact" in p.fuentes:
        s["intact"] = df["intact_miscore"].fillna(0) >= p.intact_min
    if "omnipath" in p.fuentes and not p.solo_fisicas:
        s["omnipath"] = df["omnipath_n_fuentes"].fillna(0) > 0
    return s


def construir(p: Parametros, carpeta: Path = INTERMEDIO):
    """Devuelve (aristas, nodos, resumen) de la red filtrada."""
    df = unir(p.fuentes, carpeta)
    if "string" in p.fuentes:
        df["string_puntaje"] = puntaje_canales(df, p.canales) if p.canales else df["string_combined"].fillna(0)

    soportes = _soportes(df, p)
    claves = list(soportes)
    matriz = np.column_stack([soportes[k].to_numpy() for k in claves])
    n_soporte = matriz.sum(axis=1)
    quedan = n_soporte >= max(p.min_fuentes, 1)
    df = df[quedan].copy()
    matriz = matriz[quedan]
    df["n_fuentes"] = matriz.sum(axis=1)
    df["fuentes"] = ["|".join(k for k, ok in zip(claves, fila) if ok) for fila in matriz]
    fisicas = [i for i, k in enumerate(claves) if k in FUENTES_FISICAS]
    df["n_fuentes_fisicas"] = matriz[:, fisicas].sum(axis=1) if fisicas else 0
    if "string_fisica" in df:
        df["n_fuentes_fisicas"] += (df["string_fisica"].fillna(0) >= p.string_min).astype(int)

    # Puntaje 0-1000 para algoritmos ponderados: el máximo de los puntajes disponibles.
    candidatos = []
    if "string" in claves:
        candidatos.append(df["string_puntaje"].where(df["string_puntaje"] > 0))
    for col in ("hippie_score", "intact_miscore", "bioplex_pint"):
        if col in df:
            candidatos.append(df[col] * 1000)
    puntaje = pd.concat(candidatos, axis=1).max(axis=1) if candidatos else pd.Series(np.nan, index=df.index)
    df["puntaje_imputado"] = puntaje.isna()
    df["puntaje"] = puntaje.fillna(400).round().astype(int)

    proteinas = pd.read_parquet(carpeta / "proteinas.parquet")
    grado = pd.concat([df["a"], df["b"]]).value_counts()
    nodos = proteinas[proteinas["id"].isin(grado.index)].copy()
    nodos["grado"] = nodos["id"].map(grado).astype(int)
    nodos = nodos.sort_values("grado", ascending=False).reset_index(drop=True)
    simbolo = dict(zip(proteinas["id"], proteinas["simbolo"].fillna(proteinas["id"])))
    df.insert(2, "simbolo_a", df["a"].map(simbolo))
    df.insert(3, "simbolo_b", df["b"].map(simbolo))
    df = df.sort_values("puntaje", ascending=False).reset_index(drop=True)

    resumen = {
        "parametros": asdict(p),
        "aristas": int(len(df)),
        "proteinas": int(len(nodos)),
        "proteinas_swissprot_total": int(proteinas["uniprot"].notna().sum()),
        "proteinas_swissprot_en_red": int(nodos["uniprot"].notna().sum()),
        "aporte_por_fuente": _aporte(df, claves),
    }
    return df, nodos, resumen


def _aporte(df: pd.DataFrame, claves: list) -> dict:
    """Aristas y proteínas que aporta cada fuente, y cuántas solo aporta ella."""
    aporte = {}
    fuentes_por_arista = df["fuentes"].str.split("|")
    for k in claves:
        tiene = fuentes_por_arista.map(lambda fs, k=k: k in fs)
        exclusiva = fuentes_por_arista.map(lambda fs, k=k: fs == [k])
        prot_k = set(df.loc[tiene, "a"]) | set(df.loc[tiene, "b"])
        prot_otras = set(df.loc[~exclusiva, "a"]) | set(df.loc[~exclusiva, "b"])
        aporte[k] = {
            "aristas": int(tiene.sum()),
            "aristas_exclusivas": int(exclusiva.sum()),
            "proteinas": len(prot_k),
            "proteinas_exclusivas": len(prot_k - prot_otras),
        }
    return aporte


# --------------------------------------------------------------------------- exportar


def exportar(aristas, nodos, resumen, nombre: str, csv: bool = False, tb2: bool = False) -> Path:
    destino = REDES / nombre
    destino.mkdir(parents=True, exist_ok=True)
    aristas.to_parquet(destino / "aristas.parquet", index=False)
    nodos.to_parquet(destino / "nodos.parquet", index=False)
    if csv:
        aristas.to_csv(destino / "aristas.csv.gz", index=False)
        nodos.to_csv(destino / "nodos.csv.gz", index=False)
    if tb2:
        exportar_tb2(aristas, nodos, destino / "tb2")
    (destino / "resumen.json").write_text(json.dumps(resumen, indent=2, ensure_ascii=False), encoding="utf-8")
    return destino


def exportar_tb2(aristas, nodos, destino: Path) -> None:
    """Escribe nodos.csv / aristas.csv con el formato que lee Código fuente/redes.py (clase Red)."""
    destino.mkdir(parents=True, exist_ok=True)
    simbolo = nodos["simbolo"].fillna(nodos["id"])
    repetido = simbolo.duplicated(keep=False)
    nombre = simbolo.where(~repetido, simbolo + "_" + nodos["id"])
    nombre_de = dict(zip(nodos["id"], nombre))
    pd.DataFrame(
        {
            "id_string": nodos["string_id"].fillna(""),
            "nombre": nombre,
            "tema": "",
            "integrante": "",
            "grado": nodos["grado"],
            "descripcion": nodos["nombre"].fillna(nodos.get("anotacion", "")).fillna(""),
        }
    ).to_csv(destino / "nodos.csv", index=False)
    pd.DataFrame(
        {
            "origen": aristas["a"].map(nombre_de),
            "destino": aristas["b"].map(nombre_de),
            "puntaje": aristas["puntaje"],
            "tipo": aristas["fuentes"],
        }
    ).to_csv(destino / "aristas.csv", index=False)


def fuentes_preparadas(carpeta: Path = INTERMEDIO) -> list:
    return [k for k in FUENTES if (carpeta / f"{k}.parquet").exists()]

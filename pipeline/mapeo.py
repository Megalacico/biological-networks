"""Tabla maestra de identificadores.

El identificador de nodo de la red es el accession de UniProtKB/Swiss-Prot (p. ej. P04637
para TP53). Cada fuente usa IDs distintos (STRING usa Ensembl protein, BioGRID y HIPPIE usan
Entrez Gene, BioPlex y OmniPath usan UniProt), así que aquí se construyen los diccionarios
para traducirlos todos al mismo espacio.

Las proteínas de STRING sin una entrada revisada de UniProt conservan su ID de STRING
(9606.ENSP...) para no perder nodos.
"""

import gzip
from dataclasses import dataclass, field

import pandas as pd

from .fuentes import STRING_VERSION, TAXON_HUMANO, ruta_cruda


def sin_isoforma(ac: str) -> str:
    """P12345-2 -> P12345."""
    return ac.split("-", 1)[0]


def _separar(valor) -> list:
    if not isinstance(valor, str):
        return []
    return [x.strip() for x in valor.split(";") if x.strip()]


@dataclass
class Mapeo:
    proteinas: pd.DataFrame  # una fila por accession revisado
    string_a_uniprot: dict = field(default_factory=dict)
    entrez_a_uniprot: dict = field(default_factory=dict)
    nombre_a_uniprot: dict = field(default_factory=dict)
    simbolo_a_uniprot: dict = field(default_factory=dict)

    @property
    def accessions(self) -> set:
        return set(self.proteinas["uniprot"])

    def desde_uniprot(self, ac) -> str | None:
        if not isinstance(ac, str) or not ac:
            return None
        ac = sin_isoforma(ac.strip())
        return ac if ac in self._acs else None

    def desde_entrez(self, entrez) -> str | None:
        try:
            return self.entrez_a_uniprot.get(int(entrez))
        except (TypeError, ValueError):
            return None

    def desde_string(self, string_id: str) -> str:
        return self.string_a_uniprot.get(string_id, string_id)

    def __post_init__(self):
        self._acs = set(self.proteinas["uniprot"])


def leer_uniprot(ruta=None) -> pd.DataFrame:
    ruta = ruta or ruta_cruda("uniprot", "uniprot_humano.tsv")
    df = pd.read_csv(ruta, sep="\t", dtype=str)
    df = df.rename(
        columns={
            "Entry": "uniprot",
            "Entry Name": "nombre_entrada",
            "Gene Names (primary)": "simbolo",
            "STRING": "string_ids",
            "GeneID": "entrez_ids",
            "Protein names": "nombre",
        }
    )
    return df


def leer_alias_string(ruta=None) -> pd.DataFrame:
    """Alias de STRING útiles para completar el mapeo ENSP -> UniProt / símbolo."""
    ruta = ruta or ruta_cruda("string", f"{TAXON_HUMANO}.protein.aliases.v{STRING_VERSION}.txt.gz")
    utiles = {"UniProt_AC", "Ensembl_HGNC_symbol", "Ensembl_EntrezGene"}
    filas = []
    with gzip.open(ruta, "rt", encoding="utf-8") as f:
        next(f)
        for linea in f:
            sid, alias, fuente = linea.rstrip("\n").split("\t")
            if fuente in utiles:
                filas.append((sid, alias, fuente))
    return pd.DataFrame(filas, columns=["string_id", "alias", "fuente"])


def construir_mapeo(uniprot: pd.DataFrame | None = None, alias: pd.DataFrame | None = None) -> Mapeo:
    uniprot = leer_uniprot() if uniprot is None else uniprot
    acs = set(uniprot["uniprot"])

    string_a_uniprot, entrez_a_uniprot, nombre_a_uniprot, simbolo_a_uniprot = {}, {}, {}, {}
    # Orden estable: primero las entradas con símbolo de gen, que son las canónicas.
    ordenado = uniprot.assign(_sin_simbolo=uniprot["simbolo"].isna()).sort_values(["_sin_simbolo", "uniprot"])
    for fila in ordenado.itertuples(index=False):
        for sid in _separar(fila.string_ids):
            string_a_uniprot.setdefault(sid, fila.uniprot)
        for e in _separar(fila.entrez_ids):
            entrez_a_uniprot.setdefault(int(e), fila.uniprot)
        if isinstance(fila.nombre_entrada, str):
            nombre_a_uniprot[fila.nombre_entrada] = fila.uniprot
        if isinstance(fila.simbolo, str):
            simbolo_a_uniprot.setdefault(fila.simbolo, fila.uniprot)

    if alias is not None and len(alias):
        # Completa con los alias de STRING (solo hacia accessions revisados).
        ac_alias = alias[alias["fuente"] == "UniProt_AC"]
        for sid, ac in zip(ac_alias["string_id"], ac_alias["alias"]):
            if sid not in string_a_uniprot and ac in acs:
                string_a_uniprot[sid] = ac
        ez_alias = alias[alias["fuente"] == "Ensembl_EntrezGene"]
        for sid, e in zip(ez_alias["string_id"], ez_alias["alias"]):
            ac = string_a_uniprot.get(sid)
            if ac and e.isdigit():
                entrez_a_uniprot.setdefault(int(e), ac)

    proteinas = uniprot[["uniprot", "nombre_entrada", "simbolo", "nombre"]].copy()
    primero = lambda v: (_separar(v) or [None])[0]  # noqa: E731
    proteinas["entrez"] = uniprot["entrez_ids"].map(primero)
    inverso = {}
    for sid, ac in string_a_uniprot.items():
        inverso.setdefault(ac, sid)
    proteinas["string_id"] = proteinas["uniprot"].map(inverso)
    return Mapeo(proteinas, string_a_uniprot, entrez_a_uniprot, nombre_a_uniprot, simbolo_a_uniprot)

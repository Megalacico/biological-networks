"""Catálogo de fuentes de datos: URLs, versiones y archivos que se descargan.

Para actualizar una versión basta con cambiar la constante correspondiente.
"""

from dataclasses import dataclass, field
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
DATOS = RAIZ / "datos"
CRUDOS = DATOS / "crudos"
INTERMEDIO = DATOS / "intermedio"
REDES = DATOS / "red"

TAXON_HUMANO = 9606
STRING_VERSION = "12.5"
_STRING = "https://stringdb-downloads.org/download"


@dataclass(frozen=True)
class Archivo:
    url: str
    nombre: str  # nombre local dentro de datos/crudos/<fuente>/


@dataclass(frozen=True)
class Fuente:
    clave: str
    descripcion: str
    archivos: list = field(default_factory=list)
    por_defecto: bool = True


def _string(tipo: str) -> Archivo:
    nombre = f"{TAXON_HUMANO}.{tipo}.v{STRING_VERSION}.txt.gz"
    return Archivo(f"{_STRING}/{tipo}.v{STRING_VERSION}/{nombre}", nombre)


FUENTES = {
    f.clave: f
    for f in [
        Fuente(
            "uniprot",
            "UniProtKB/Swiss-Prot humano (proteoma revisado): tabla maestra de IDs y símbolos",
            [
                Archivo(
                    "https://rest.uniprot.org/uniprotkb/stream?query=%28organism_id%3A9606%29"
                    "+AND+%28reviewed%3Atrue%29&format=tsv"
                    "&fields=accession%2Cid%2Cgene_primary%2Cxref_string%2Cxref_geneid%2Cprotein_name",
                    "uniprot_humano.tsv",
                )
            ],
        ),
        Fuente(
            "string",
            f"STRING v{STRING_VERSION}: red funcional completa con puntaje por canal de evidencia",
            [
                _string("protein.links.detailed"),
                _string("protein.physical.links.detailed"),
                _string("protein.info"),
                _string("protein.aliases"),
            ],
        ),
        Fuente(
            "biogrid",
            "BioGRID multi-validated physical: interacciones físicas curadas con validación múltiple",
            [
                Archivo(
                    "https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/"
                    "BIOGRID-MV-Physical-LATEST.tab3.zip",
                    "BIOGRID-MV-Physical-LATEST.tab3.zip",
                )
            ],
        ),
        Fuente(
            "biogrid_completo",
            "BioGRID completo (todas las interacciones humanas, incluye genéticas y de bajo nivel de validación)",
            [
                Archivo(
                    "https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/"
                    "BIOGRID-ORGANISM-LATEST.tab3.zip",
                    "BIOGRID-ORGANISM-LATEST.tab3.zip",
                )
            ],
            por_defecto=False,
        ),
        Fuente(
            "hippie",
            "HIPPIE: integra IntAct, BioGRID, HPRD, MINT, DIP, HuRI... con un puntaje de confianza por par",
            [
                Archivo(
                    "https://cbdm-01.zdv.uni-mainz.de/hippie/downloads/HIPPIE-current.txt.gz",
                    "HIPPIE-current.txt.gz",
                )
            ],
        ),
        Fuente(
            "bioplex",
            "BioPlex 3.0: interactoma por AP-MS en células HEK293T y HCT116",
            [
                Archivo(
                    "https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv",
                    "BioPlex_293T_Network_10K_Dec_2019.tsv",
                ),
                Archivo(
                    "https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv",
                    "BioPlex_HCT116_Network_5.5K_Dec_2019.tsv",
                ),
            ],
        ),
        Fuente(
            "omnipath",
            "OmniPath: interacciones de señalización curadas, con dirección y signo (activa/inhibe)",
            [
                Archivo(
                    "https://omnipathdb.org/interactions?genesymbols=yes&organisms=9606"
                    "&datasets=omnipath,pathwayextra,kinaseextra,ligrecextra"
                    "&fields=sources,references,curation_effort,type&license=academic",
                    "omnipath_interacciones.tsv",
                )
            ],
        ),
        Fuente(
            "intact",
            "IntAct humano (MITAB 2.7, ~1.2 GB comprimido): evidencia física con MI-score; incluye HuRI",
            [
                Archivo(
                    "https://ftp.ebi.ac.uk/pub/databases/intact/current/psimitab/species/human.zip",
                    "intact_human.zip",
                )
            ],
            por_defecto=False,
        ),
    ]
}

FUENTES_POR_DEFECTO = [k for k, f in FUENTES.items() if f.por_defecto]


def ruta_cruda(fuente: str, nombre: str) -> Path:
    return CRUDOS / fuente / nombre

"""Tests rápidos con datos de juguete (no necesitan descargas)."""

import gzip
import zipfile

import pandas as pd
import pytest

from pipeline import lectores
from pipeline.mapeo import construir_mapeo
from pipeline.red import Parametros, construir, exportar_tb2, puntaje_canales

UNIPROT = pd.DataFrame(
    {
        "uniprot": ["P04637", "Q00987", "P38398", "Q9XXX1"],
        "nombre_entrada": ["P53_HUMAN", "MDM2_HUMAN", "BRCA1_HUMAN", "XXX1_HUMAN"],
        "simbolo": ["TP53", "MDM2", "BRCA1", None],
        "string_ids": ["9606.ENSP1;", "9606.ENSP2;", "9606.ENSP3;", None],
        "entrez_ids": ["7157;", "4193;", "672;", None],
        "nombre": ["p53", "E3 ubiquitin-protein ligase Mdm2", "BRCA1", "?"],
    }
)


@pytest.fixture
def mapeo():
    return construir_mapeo(UNIPROT)


def test_mapeo_basico(mapeo):
    assert mapeo.desde_string("9606.ENSP1") == "P04637"
    assert mapeo.desde_string("9606.ENSP9") == "9606.ENSP9"  # sin UniProt: conserva el ID
    assert mapeo.desde_entrez("4193") == "Q00987"
    assert mapeo.desde_uniprot("P04637-2") == "P04637"  # quita la isoforma
    assert mapeo.desde_uniprot("A00000") is None  # no revisado


def test_puntaje_canales_reproduce_string():
    df = pd.DataFrame({"string_experimental": [999, 0, 300], "string_database": [900, 0, 0]})
    s = puntaje_canales(df, ["experimental", "database"])
    assert s[0] >= 999
    assert s[1] == 0
    assert s[2] == 300  # un solo canal: el puntaje es el del canal


def test_leer_string(tmp_path, mapeo):
    det = tmp_path / "det.txt.gz"
    with gzip.open(det, "wt") as f:
        f.write(
            "protein1 protein2 neighborhood fusion cooccurence coexpression experimental database textmining combined_score\n"
            "9606.ENSP1 9606.ENSP2 0 0 0 100 999 900 900 999\n"
            "9606.ENSP2 9606.ENSP1 0 0 0 100 999 900 900 999\n"
            "9606.ENSP1 9606.ENSP3 0 0 0 0 0 0 400 400\n"
            "9606.ENSP3 9606.ENSP1 0 0 0 0 0 0 400 400\n"
        )
    fis = tmp_path / "fis.txt.gz"
    with gzip.open(fis, "wt") as f:
        f.write(
            "protein1 protein2 experimental database textmining combined_score\n"
            "9606.ENSP1 9606.ENSP2 999 900 900 999\n"
            "9606.ENSP2 9606.ENSP1 999 900 900 999\n"
        )
    df = lectores.leer_string(mapeo, det, fis).set_index(["a", "b"])
    assert len(df) == 2  # cada par una sola vez
    assert df.loc[("P04637", "Q00987"), "string_fisica"] == 999
    assert df.loc[("P04637", "P38398"), "string_fisica"] == 0


def test_leer_biogrid(tmp_path, mapeo):
    cols = list(lectores._COLS_BIOGRID)
    filas = [
        ["7157", "4193", "P04637", "Q00987", "Two-hybrid", "physical", "PUBMED:1", "9606", "9606", "Low Throughput"],
        ["4193", "7157", "-", "-", "Affinity Capture-MS", "physical", "PUBMED:2", "9606", "9606", "High Throughput"],
        ["7157", "672", "P04637", "P38398", "Affinity Capture-RNA", "physical", "PUBMED:3", "9606", "9606", "-"],
        ["7157", "672", "P04637", "P38398", "Synthetic Lethality", "genetic", "PUBMED:4", "9606", "9606", "-"],
    ]
    orden = ["Entrez Gene Interactor A", "Entrez Gene Interactor B", "SWISS-PROT Accessions Interactor A",
             "SWISS-PROT Accessions Interactor B", "Experimental System", "Experimental System Type",
             "Publication Source", "Organism ID Interactor A", "Organism ID Interactor B", "Throughput"]
    tabla = pd.DataFrame(filas, columns=orden)[cols]
    ruta = tmp_path / "bg.zip"
    with zipfile.ZipFile(ruta, "w") as z:
        z.writestr("BIOGRID-MV-Physical-0.tab3.txt", tabla.to_csv(sep="\t", index=False))
    df = lectores.leer_biogrid(mapeo, ruta)
    assert len(df) == 1  # la de ARN y la genética no cuentan
    fila = df.iloc[0]
    assert (fila["a"], fila["b"]) == ("P04637", "Q00987")
    assert fila["biogrid_n"] == 2 and fila["biogrid_pubs"] == 2
    assert fila["biogrid_metodos"] == "Affinity Capture-MS|Two-hybrid"
    assert bool(fila["biogrid_baja_escala"])


def _intermedio(tmp_path):
    pd.DataFrame(
        {"id": ["P04637", "Q00987", "P38398"], "uniprot": ["P04637", "Q00987", "P38398"],
         "simbolo": ["TP53", "MDM2", "BRCA1"], "string_id": ["9606.ENSP1", "9606.ENSP2", "9606.ENSP3"],
         "nombre": ["p53", "MDM2", "BRCA1"]}
    ).to_parquet(tmp_path / "proteinas.parquet")
    s = {c: [0, 0] for c in lectores.CANALES_STRING}
    s.update(experimental=[999, 0], textmining=[0, 800], database=[900, 0])
    pd.DataFrame(
        {"a": ["P04637", "P04637"], "b": ["Q00987", "P38398"],
         **{f"string_{c}": v for c, v in s.items()},
         "string_combined": [999, 800], "string_fisica": [999, 0]}
    ).to_parquet(tmp_path / "string.parquet")
    pd.DataFrame({"a": ["P04637"], "b": ["Q00987"], "biogrid_n": [3]}).to_parquet(tmp_path / "biogrid.parquet")
    pd.DataFrame({"a": ["P38398"], "b": ["Q00987"], "hippie_score": [0.5]}).to_parquet(tmp_path / "hippie.parquet")


def test_construir_filtros(tmp_path):
    _intermedio(tmp_path)
    base = dict(fuentes=["string", "biogrid", "hippie"])

    aristas, nodos, r = construir(Parametros(**base), tmp_path)
    assert r["aristas"] == 2  # la de HIPPIE 0.5 no pasa el umbral 0.73
    assert set(nodos["simbolo"]) == {"TP53", "MDM2", "BRCA1"}

    # Sin textmining la arista TP53-BRCA1 desaparece.
    aristas, _, _ = construir(Parametros(**base, canales=["experimental", "database"]), tmp_path)
    assert list(zip(aristas["simbolo_a"], aristas["simbolo_b"])) == [("TP53", "MDM2")]

    # Exigir dos fuentes deja solo la arista respaldada por STRING y BioGRID.
    aristas, _, r = construir(Parametros(**base, min_fuentes=2), tmp_path)
    assert r["aristas"] == 1 and aristas.loc[0, "fuentes"] == "string|biogrid"

    # Bajando el umbral de HIPPIE entra MDM2-BRCA1.
    aristas, _, r = construir(Parametros(**base, hippie_min=0.4), tmp_path)
    assert r["aristas"] == 3
    assert r["aporte_por_fuente"]["hippie"]["aristas_exclusivas"] == 1

    # Solo físicas: STRING usa string_fisica, así que TP53-BRCA1 (solo textmining) sale.
    aristas, _, r = construir(Parametros(**base, solo_fisicas=True), tmp_path)
    assert r["aristas"] == 1


def test_exportar_tb2(tmp_path):
    _intermedio(tmp_path)
    aristas, nodos, _ = construir(Parametros(fuentes=["string"]), tmp_path)
    exportar_tb2(aristas, nodos, tmp_path / "tb2")
    n = pd.read_csv(tmp_path / "tb2" / "nodos.csv")
    a = pd.read_csv(tmp_path / "tb2" / "aristas.csv")
    assert list(n.columns) == ["id_string", "nombre", "tema", "integrante", "grado", "descripcion"]
    assert list(a.columns) == ["origen", "destino", "puntaje", "tipo"]
    assert set(a["origen"]) | set(a["destino"]) <= set(n["nombre"])


def test_leer_intact(tmp_path, mapeo):
    cab = "\t".join(f"c{i}" for i in range(15))

    def fila(a, b, tax_b, metodo, iid, score):
        c = [f"uniprotkb:{a}", f"uniprotkb:{b}", "-", "-", "-", "-", f'psi-mi:"MI:0096"({metodo})', "-",
             "pubmed:1", "taxid:9606(human)", f"taxid:{tax_b}(x)", "-", "-", f"intact:{iid}", f"intact-miscore:{score}"]
        return "\t".join(c)

    texto = "\n".join([
        cab,
        fila("P04637", "Q00987-1", 9606, "pull down", "EBI-1", 0.8),
        fila("Q00987", "P04637", 9606, "two hybrid", "EBI-2", 0.6),
        fila("P04637", "P38398", 10090, "pull down", "EBI-3", 0.9),  # ratón: fuera
    ]) + "\n"
    ruta = tmp_path / "intact.zip"
    with zipfile.ZipFile(ruta, "w") as z:
        z.writestr("human.txt", texto)
    df = lectores.leer_intact(mapeo, ruta)
    assert len(df) == 1
    fila_ = df.iloc[0]
    assert (fila_["a"], fila_["b"]) == ("P04637", "Q00987")
    assert fila_["intact_miscore"] == 0.8 and fila_["intact_n"] == 2
    assert fila_["intact_metodos"] == "pull down|two hybrid"

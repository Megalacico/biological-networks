# biological-networks

Análisis de la biología humana como red de interacciones entre proteínas.

El repo tiene dos partes:

| Carpeta | Qué es |
|---|---|
| `pipeline/` | Pipeline reproducible que descarga el **proteoma humano completo** desde STRING y otras bases de interacciones, unifica los IDs y construye la red filtrada por umbral y tipo de evidencia. |
| `nucleo/` | **Núcleo de grafos en Rust** (PyO3): BFS, UCS/Dijkstra, A\*, UFDS, Kruskal, módulos, betweenness, PageRank y Louvain. `redes.py` lo usa solo si está instalado. Ver [nucleo/README.md](nucleo/README.md). |
| `Código fuente/web/`, `worker/` | **Web para científicos** ([biological-networks.plkmts62.workers.dev](https://biological-networks.plkmts62.workers.dev/)): pegas una lista de genes y muestra cómo se conectan, con qué evidencia, qué vías comparten y qué fármacos actúan cerca. Ver [La web](#la-web). |
| `Código fuente/`, `Dataset/`, `informe/` | Trabajo TB2 original: red de 1 500 proteínas y algoritmos propios (BFS, UCS, A\*, UFDS, Kruskal). |

## Instalación

Requiere Python 3.10 o superior.

```bash
python -m venv .venv
source .venv/bin/activate        # en Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Para la red completa conviene instalar también el núcleo en Rust (necesita [Rust](https://rustup.rs)):

```bash
pip install ./nucleo
```

En la red completa (19 026 proteínas, 595 375 aristas) Rust es entre 25 y 1 000 veces más rápido que la versión en Python y da los mismos resultados; ver [nucleo/RESULTADOS.md](nucleo/RESULTADOS.md).

## Uso rápido

```bash
python -m pipeline todo            # descarga (~230 MB), prepara y construye la red por defecto
```

Esto deja la red en `datos/red/humana/`. Los datos no se suben al repo (`datos/` está en `.gitignore`): cualquiera los regenera con el mismo comando.

Los pasos también se pueden correr por separado:

```bash
python -m pipeline fuentes         # lista las fuentes disponibles
python -m pipeline descargar       # baja los crudos a datos/crudos/ (con caché y manifiesto sha256)
python -m pipeline preparar        # los normaliza a datos/intermedio/*.parquet (~1 min)
python -m pipeline construir       # une, filtra y exporta (~20 s); se puede repetir con otros filtros
```

`descargar` y `preparar` se corren una vez. `construir` es barato y se repite para probar distintos filtros.

### Ejemplos de filtros

```bash
# Igual que el TB2: solo STRING, puntaje combinado >= 700
python -m pipeline construir --fuentes string --nombre string700

# STRING sin textmining ni coexpresión: solo experimentos y bases de datos curadas
python -m pipeline construir --fuentes string --canales experimental,database --nombre string_exp_db

# Solo interacciones físicas (STRING físico + BioGRID + HIPPIE + BioPlex)
python -m pipeline construir --solo-fisicas --nombre fisica

# Alta confianza: aristas respaldadas por al menos dos fuentes
python -m pipeline construir --min-fuentes 2 --nombre consenso

# Exportar también en el formato que lee Código fuente/redes.py (clase Red)
python -m pipeline construir --tb2 --nombre humana
```

| Opción | Por defecto | Qué hace |
|---|---|---|
| `--fuentes` | `string,biogrid,hippie,bioplex,omnipath` | Fuentes a unir. También: `intact`, `biogrid_completo`. |
| `--string-min` | 700 | Umbral de STRING (0 a 1000). 400 = confianza media, 700 = alta, 900 = muy alta. |
| `--canales` | (combined_score) | Recalcula el puntaje de STRING usando solo estos canales: `neighborhood`, `fusion`, `cooccurence`, `coexpression`, `experimental`, `database`, `textmining`. |
| `--hippie-min` | 0.73 | Umbral de HIPPIE (0.63 = media, 0.73 = alta). |
| `--bioplex-min` | 0.75 | Umbral pInt de BioPlex. |
| `--intact-min` | 0.45 | Umbral MI-score de IntAct. |
| `--min-fuentes` | 1 | Nº mínimo de fuentes que deben respaldar cada arista. |
| `--solo-fisicas` | no | STRING usa su subred física y OmniPath se excluye. |
| `--csv`, `--tb2` | no | Exporta además `.csv.gz` y/o el formato del TB2. |

Una arista entra a la red si **al menos `--min-fuentes` fuentes** la respaldan, cada una con su propio umbral.

## Fuentes

STRING ya cubre casi todo el proteoma (19 649 proteínas con alguna interacción, de 20 429 en Swiss-Prot), así que las otras fuentes **no agregan muchas proteínas nuevas**. Lo que aportan es **evidencia física validada** e información que STRING no tiene (dirección, signo, línea celular).

| Fuente | Qué aporta | Tipo de evidencia | Por defecto |
|---|---|---|---|
| [UniProtKB/Swiss-Prot](https://www.uniprot.org) | Tabla maestra de IDs: accession, símbolo de gen, Entrez, nombre. Es el ID de nodo de la red. | — | sí (siempre) |
| [STRING v12.5](https://string-db.org) | Red funcional completa, con puntaje por canal (experimentos, bases curadas, textmining, coexpresión, vecindad génica, fusión, co-ocurrencia) y subred física aparte. | funcional + física | sí |
| [BioGRID](https://thebiogrid.org) multi-validated | Interacciones físicas curadas de la literatura que pasan criterios de validación múltiple. Incluye método experimental y nº de publicaciones. | física, curada | sí |
| [HIPPIE](https://cbdm-01.zdv.uni-mainz.de/~mschaefer/hippie/) | Integra IntAct, BioGRID, HPRD, MINT, DIP, HuRI, etc. y da un puntaje de confianza por par según técnicas y nº de estudios. | física, integrada | sí |
| [BioPlex 3.0](https://bioplex.hms.harvard.edu) | Interactoma por espectrometría de masas (AP-MS) en HEK293T y HCT116: experimentos sistemáticos, sin sesgo de literatura. | física, experimental | sí |
| [OmniPath](https://omnipathdb.org) | Señalización curada con **dirección y signo** (activa/inhibe). Útil para modelos causales. | señalización, curada | sí |
| [IntAct](https://www.ebi.ac.uk/intact) | Evidencia física con MI-score por interacción. Incluye HuRI. Archivo de ~1.2 GB. | física, curada | no (`--fuentes ...,intact`) |
| BioGRID completo | Todo BioGRID humano (más cobertura, menos validación). | física, curada | no |

**HuRI** (el mapa de referencia por two-hybrid del Center for Cancer Systems Biology) no se baja por separado: su sitio no respondía al armar el pipeline, y ya viene dentro de IntAct, HIPPIE y OmniPath.

### Cuánto aporta cada fuente

Red por defecto (STRING ≥ 700, HIPPIE ≥ 0.73, BioPlex ≥ 0.75, BioGRID MV y OmniPath), corrida del 3 de diciembre de 2026:

| | Aristas | Solo en esta fuente | Proteínas | Proteínas que solo aporta esta fuente |
|---|---:|---:|---:|---:|
| STRING | 282 864 | 194 415 | 17 525 | 1 561 |
| HIPPIE | 202 629 | 79 033 | 15 810 | 267 |
| BioPlex | 164 706 | 95 380 | 14 351 | 266 |
| BioGRID MV | 100 959 | 20 693 | 11 741 | 24 |
| OmniPath | 80 109 | 52 559 | 10 226 | 88 |
| **Red unida** | **595 375** | | **19 026** | |

Comparación de configuraciones:

| Configuración | Aristas | Proteínas |
|---|---:|---:|
| STRING ≥ 700 (como el TB2) | 282 864 | 17 525 |
| STRING ≥ 400 | 1 076 224 | 19 547 |
| STRING completo (≥ 150) | 5 413 027 | 19 649 |
| STRING, solo experimental + database, ≥ 700 | 179 676 | 15 086 |
| STRING físico ≥ 700 | 145 815 | 14 404 |
| Unión por defecto | 595 375 | 19 026 |
| Unión, `--solo-fisicas` | 415 264 | 17 828 |
| Unión, `--min-fuentes 2` | 153 295 | 15 046 |

Con umbrales de alta confianza, las otras fuentes suben la cobertura de 17 525 a 19 026 proteínas (unas 1 500 más) y aportan cientos de miles de interacciones físicas que STRING no tiene por encima de 700.

## Salida

`datos/red/<nombre>/`:

- `aristas.parquet`: una fila por par de proteínas (no dirigido, `a < b`).
- `nodos.parquet`: proteínas de la red con símbolo, IDs y grado.
- `resumen.json`: parámetros usados, totales y aporte por fuente.
- `tb2/nodos.csv`, `tb2/aristas.csv`: con `--tb2`, mismo formato que `Dataset/`.

Columnas principales de `aristas.parquet`:

| Columna | Significado |
|---|---|
| `a`, `b` | Accession UniProt (o ID de STRING si la proteína no está en Swiss-Prot). |
| `simbolo_a`, `simbolo_b` | Símbolo de gen. |
| `string_<canal>`, `string_combined` | Puntajes de STRING por canal y combinado (0 a 1000). |
| `string_fisica` | Puntaje en la subred física de STRING. |
| `string_puntaje` | Puntaje de STRING usado para filtrar (`combined` o el recalculado con `--canales`). |
| `biogrid_n`, `biogrid_pubs`, `biogrid_metodos` | Nº de evidencias, publicaciones y métodos experimentales en BioGRID. |
| `hippie_score`, `hippie_fuentes` | Confianza HIPPIE y bases de origen. |
| `bioplex_pint`, `bioplex_lineas` | Probabilidad de interacción y líneas celulares de BioPlex. |
| `omnipath_direccion`, `omnipath_signo` | Dirección (`A>B`) y signo (`+`, `-`) de OmniPath. |
| `intact_miscore`, `intact_n` | MI-score y nº de interacciones en IntAct. |
| `fuentes`, `n_fuentes` | Fuentes que respaldan la arista con los umbrales usados. |
| `n_fuentes_fisicas` | Cuántas de ellas son evidencia física. |
| `puntaje` | Confianza 0 a 1000 para algoritmos con pesos: el máximo de los puntajes disponibles. Si solo la respaldan fuentes sin puntaje (BioGRID, OmniPath) vale 400 y `puntaje_imputado` es verdadero. |

Para cargarla:

```python
import pandas as pd
import networkx as nx

aristas = pd.read_parquet("datos/red/humana/aristas.parquet")
G = nx.from_pandas_edgelist(aristas, "a", "b", edge_attr=["puntaje", "fuentes"])
```

## Notas

- El puntaje recalculado con `--canales` usa la fórmula de STRING (quitar el prior de 0.041, combinar los canales como probabilidades independientes y volver a sumar el prior). STRING además corrige textmining y co-ocurrencia por homología, así que el valor es una aproximación.
- En BioGRID se descartan las interacciones proteína-ARN (`Affinity Capture-RNA`, `Protein-RNA`) y las genéticas.
- Las isoformas (`P04637-2`) se colapsan a la proteína canónica.
- Licencias: cada base tiene la suya (STRING e IntAct son CC BY 4.0; OmniPath se descarga con `license=academic`). Revísalas antes de redistribuir los datos.

## Tests

```bash
python -m pytest tests
```

Los tests usan datos de juguete y no necesitan descargas.

## La web

La web responde a una pregunta: *"tengo esta lista de genes, ¿qué tienen en común?"*. El flujo es:

1. **Buscar**: se pega una lista de símbolos, nombres antiguos o IDs de UniProt, Ensembl o Entrez (los alias salen de HGNC).
2. **Conectar**: se arma la subred con las interacciones entre esas proteínas, las *conectoras* que unen grupos separados y las *sugeridas* (proteínas que interactúan con varias de la lista más de lo esperado por su grado, prueba hipergeométrica). Se filtra por tipo de evidencia (física, base de datos curada, textmining, predicción) y por confianza. El resumen compara las interacciones observadas con las esperadas al azar (modelo de configuración, prueba de Poisson).
3. **Interpretar**: vías y funciones compartidas (GO, KEGG, Reactome y WikiPathways con [g:Profiler](https://biit.cs.ut.ee/gprofiler/)), papel de cada proteína (intermediación en la subred y percentil de PageRank en el proteoma, calculado con el núcleo en WebAssembly) y fármacos aprobados sobre ellas o sus vecinas directas ([DGIdb](https://dgidb.org)).
4. **Exportar**: figura en SVG o PNG y tablas CSV de interacciones, vías y proteínas. La URL guarda la lista y los filtros.

La red se filtra y recorre en el navegador. El worker (`worker/index.js`) sirve los archivos y hace de intermediario con g:Profiler y DGIdb (`POST /api/enriquecer` y `POST /api/farmacos`), con caché de un día; solo se envía la lista de genes.

Para regenerar los datos de la web después de cambiar la red:

```bash
python -m pipeline todo
python "Código fuente/preparar_web.py"
```

`preparar_web.py` escribe en `Código fuente/web/data/<red>/` los nodos, las aristas en binario, la evidencia de cada interacción (clase, fuentes y canales de STRING), los alias y las funciones. El build de Cloudflare no tiene `datos/` ni Rust, así que esos archivos y el wasm van commiteados.

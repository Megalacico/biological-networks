# redes-nucleo

Núcleo de grafos en Rust para `biological-networks`, expuesto a Python con [PyO3](https://pyo3.rs) y
[maturin](https://www.maturin.rs). Python queda para la parte biológica (descarga de datos,
enriquecimiento, análisis); el cálculo sobre la red lo hace este módulo.

## Instalación

Necesita Rust (<https://rustup.rs>) y Python 3.10 o superior.

```bash
pip install ./nucleo                 # compila en modo release e instala el módulo redes_nucleo
```

Para desarrollo, dentro de un virtualenv: `cd nucleo && maturin develop --release`.

No hace falta cambiar nada en el código que ya existía: `Código fuente/redes.py` lo importa si está
instalado y, si no, usa sus implementaciones en Python (así funciona aunque no tengas Rust).
Para forzar Python aunque Rust esté instalado: `REDES_SIN_RUST=1`.

```python
import redes
red = redes.Red("datos/red/humana/tb2")         # salida de: python -m pipeline construir --tb2
redes.motor()                                    # 'rust'
redes.algoritmo_a_estrella(red.adj, a, b)        # misma API de siempre
redes.betweenness(red, muestras=500)             # nuevas: centralidades y comunidades
redes.comunidades_louvain(red)
red.grafo                                        # el objeto redes_nucleo.Grafo, para usarlo directo
```

## En el navegador (WebAssembly)

La web (`Código fuente/web/`) usa este mismo núcleo compilado a WebAssembly, sin hilos
(`src/web.rs`, feature `wasm`). `python "Código fuente/preparar_web.py"` lo compila (necesita
`rustup target add wasm32-unknown-unknown` y `cargo install wasm-bindgen-cli --version 0.2.130`),
y además genera los datos de cada red en `web/data/`. En la red completa, una ruta UCS tarda unos
9 ms en el navegador y Kruskal unos 8 ms.

## Qué incluye

| Archivo | Algoritmos |
|---|---|
| `src/grafo.rs` | Grafo no dirigido ponderado en formato CSR (vecinos en el mismo orden que `Red.adj`). |
| `src/caminos.rs` | BFS, ruta BFS (corta al encontrar el destino), UCS/Dijkstra y A\*. |
| `src/ufds.rs` | UFDS con unión por rango y compresión de caminos, Kruskal (árbol de máxima confianza), módulos por umbral, componentes conexos. |
| `src/centralidad.rs` | Betweenness de Brandes exacta o por muestreo, por saltos o por costo, en paralelo con rayon; PageRank. |
| `src/comunidades.rs` | Louvain (con semilla) y modularidad. |
| `src/web.rs` | Bindings para el navegador (wasm-bindgen). |

Los recorridos son traducciones directas de la versión en Python, con el mismo orden de vecinos y el
mismo desempate en la cola de prioridad, así que devuelven **exactamente** las mismas rutas, costos y
nodos expandidos. Las centralidades usan la misma escala que NetworkX.

## Dos cambios de comportamiento

- **Heurística de A\***: ahora es saltos BFS × costo mínimo de arista. En la red del TB2 el costo mínimo
  es 1 (puntaje máximo 999), así que da lo mismo que antes. En la red completa hay 37 836 aristas con
  puntaje 1000 (costo 0; casi todas vienen de BioPlex, cuyo pInt redondeado llega a 1.0); ahí la heurística vieja sobreestimaba y A\*
  devolvía rutas que no son las de menor costo (4 de 60 pares al azar, por 1 unidad de costo). Con costo mínimo 0, A\* se comporta como UCS.
  Una heurística mejor para la red completa sería ALT (distancias a nodos de referencia).
- **Betweenness por costo**: usa costo × n + 1, es decir, caminos de menor costo y, a igual costo, los
  de menos saltos. Con aristas de costo 0 el algoritmo de Brandes no es válido (NetworkX devuelve NaN
  en más de la mitad de los nodos de la red completa).

## Pruebas

```bash
cargo test --release --manifest-path nucleo/Cargo.toml   # pruebas en Rust
pytest -q tests                                          # Rust vs Python vs NetworkX en la red del TB2
python "Código fuente/comparar_motores.py" datos/red/humana/tb2 --betweenness-exacta   # red completa
```

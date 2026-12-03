//! Núcleo de grafos de biological-networks.
//!
//! La parte en Rust (`grafo`, `caminos`, `ufds`, `centralidad`, `comunidades`) no depende de
//! Python y se prueba con `cargo test`. Con la feature `python` (la que usa maturin) se compila
//! además el módulo `redes_nucleo` para importarlo desde `Código fuente/redes.py`.

pub mod caminos;
pub mod centralidad;
pub mod comunidades;
pub mod grafo;
pub mod ufds;
#[cfg(feature = "wasm")]
pub mod web;

#[cfg(feature = "python")]
mod python {
    use pyo3::exceptions::{PyIndexError, PyValueError};
    use pyo3::prelude::*;

    use crate::{caminos, centralidad, comunidades, grafo, ufds};

    /// Grafo no dirigido y ponderado (puntajes 0-1000) en formato CSR.
    ///
    /// `Grafo(n, aristas)` recibe el número de nodos y una lista de tuplas
    /// `(origen, destino, puntaje)` con índices 0..n, igual que `Red.edges`.
    #[pyclass(name = "Grafo", module = "redes_nucleo", frozen)]
    struct PyGrafo {
        g: grafo::Grafo,
    }

    impl PyGrafo {
        fn nodo(&self, u: usize) -> PyResult<usize> {
            if u < self.g.n {
                Ok(u)
            } else {
                Err(PyIndexError::new_err(format!(
                    "el nodo {u} no existe (n = {})",
                    self.g.n
                )))
            }
        }
    }

    fn opcional(v: &[i64]) -> Vec<Option<i64>> {
        v.iter().map(|&x| (x >= 0).then_some(x)).collect()
    }

    #[pymethods]
    impl PyGrafo {
        #[new]
        fn nuevo(py: Python<'_>, n: usize, aristas: Vec<(u32, u32, i32)>) -> PyResult<Self> {
            let g = py
                .detach(|| grafo::Grafo::nuevo(n, aristas))
                .map_err(PyValueError::new_err)?;
            Ok(PyGrafo { g })
        }

        #[getter]
        fn n(&self) -> usize {
            self.g.n
        }

        #[getter]
        fn m(&self) -> usize {
            self.g.aristas.len()
        }

        fn __len__(&self) -> usize {
            self.g.n
        }

        fn __repr__(&self) -> String {
            format!("Grafo(n={}, m={})", self.g.n, self.g.aristas.len())
        }

        /// Lista de (vecino, puntaje) de `u`, en el mismo orden que `Red.adj[u]`.
        fn vecinos(&self, u: usize) -> PyResult<Vec<(usize, i32)>> {
            Ok(self.g.vecinos(self.nodo(u)?).collect())
        }

        fn puntaje(&self, u: usize, v: usize) -> PyResult<Option<i32>> {
            Ok(self.g.puntaje(self.nodo(u)?, self.nodo(v)?))
        }

        /// Número de vecinos de cada nodo.
        fn grados(&self) -> Vec<usize> {
            (0..self.g.n).map(|u| self.g.grado(u)).collect()
        }

        /// Suma de puntajes de las aristas de cada nodo (grado ponderado).
        fn fuerzas(&self) -> Vec<i64> {
            (0..self.g.n)
                .map(|u| self.g.vecinos(u).map(|(_, w)| w as i64).sum())
                .collect()
        }

        fn costo_minimo(&self) -> i64 {
            self.g.costo_minimo()
        }

        /// BFS desde `origen`. Devuelve (dist, padre, orden): dist[v] = saltos o None si no se
        /// alcanza, padre[v] = nodo previo o None, orden = nodos en orden de descubrimiento.
        fn bfs(
            &self,
            py: Python<'_>,
            origen: usize,
        ) -> PyResult<(Vec<Option<i32>>, Vec<Option<i64>>, Vec<u32>)> {
            let o = self.nodo(origen)?;
            let r = py.detach(|| caminos::bfs(&self.g, o));
            let dist = r.dist.iter().map(|&d| (d >= 0).then_some(d)).collect();
            Ok((dist, opcional(&r.padre), r.orden))
        }

        fn ruta_bfs(
            &self,
            py: Python<'_>,
            origen: usize,
            destino: usize,
        ) -> PyResult<Option<Vec<u32>>> {
            let (o, d) = (self.nodo(origen)?, self.nodo(destino)?);
            Ok(py.detach(|| caminos::ruta_bfs(&self.g, o, d)))
        }

        /// UCS / A*. Devuelve (ruta o None, costo o inf, nodos expandidos) como la versión en Python.
        #[pyo3(signature = (inicio, objetivo, usar_heuristica = true))]
        fn a_estrella(
            &self,
            py: Python<'_>,
            inicio: usize,
            objetivo: usize,
            usar_heuristica: bool,
        ) -> PyResult<(Option<Vec<u32>>, Py<PyAny>, usize)> {
            let (a, b) = (self.nodo(inicio)?, self.nodo(objetivo)?);
            let r = py.detach(|| caminos::a_estrella(&self.g, a, b, usar_heuristica));
            let costo = match r.costo {
                Some(c) => c.into_pyobject(py)?.into_any().unbind(),
                None => f64::INFINITY.into_pyobject(py)?.into_any().unbind(),
            };
            Ok((r.ruta, costo, r.expandidos))
        }

        /// Dijkstra (costo = 1000 - puntaje) desde `origen` a todos. Devuelve (dist, padre) con None
        /// en los nodos que no se alcanzan.
        fn dijkstra(
            &self,
            py: Python<'_>,
            origen: usize,
        ) -> PyResult<(Vec<Option<i64>>, Vec<Option<i64>>)> {
            let o = self.nodo(origen)?;
            let r = py.detach(|| caminos::dijkstra(&self.g, o));
            Ok((opcional(&r.dist), opcional(&r.padre)))
        }

        /// Árbol de expansión de máxima confianza: (aristas, peso total).
        fn kruskal(&self, py: Python<'_>) -> (Vec<(u32, u32, i32)>, i64) {
            py.detach(|| ufds::kruskal(self.g.n, &self.g.aristas))
        }

        /// Componentes conexos usando solo aristas con puntaje >= umbral.
        fn modulos(&self, py: Python<'_>, umbral: i32) -> Vec<Vec<u32>> {
            py.detach(|| ufds::modulos(self.g.n, &self.g.aristas, umbral))
        }

        fn componentes(&self, py: Python<'_>) -> Vec<Vec<u32>> {
            py.detach(|| ufds::componentes(&self.g))
        }

        /// Betweenness (Brandes, en paralelo). `fuentes=None` es exacta; con una lista de nodos
        /// es la aproximación por muestreo con la misma escala que NetworkX.
        /// `ponderado=True` usa caminos de costo mínimo (1000 - puntaje) en vez de saltos.
        #[pyo3(signature = (fuentes = None, ponderado = false, normalizado = true))]
        fn betweenness(
            &self,
            py: Python<'_>,
            fuentes: Option<Vec<u32>>,
            ponderado: bool,
            normalizado: bool,
        ) -> PyResult<Vec<f64>> {
            if let Some(f) = &fuentes {
                for &s in f {
                    self.nodo(s as usize)?;
                }
            }
            Ok(py.detach(|| {
                centralidad::betweenness(&self.g, fuentes.as_deref(), ponderado, normalizado)
            }))
        }

        /// PageRank como networkx.pagerank. Devuelve (valores, iteraciones, convergió).
        #[pyo3(signature = (alpha = 0.85, tol = 1e-6, max_iter = 100, ponderado = true))]
        fn pagerank(
            &self,
            py: Python<'_>,
            alpha: f64,
            tol: f64,
            max_iter: usize,
            ponderado: bool,
        ) -> (Vec<f64>, usize, bool) {
            py.detach(|| centralidad::pagerank(&self.g, alpha, tol, max_iter, ponderado))
        }

        /// Comunidades de Louvain ordenadas por tamaño.
        #[pyo3(signature = (resolucion = 1.0, umbral = 1e-7, semilla = 0, ponderado = true))]
        fn louvain(
            &self,
            py: Python<'_>,
            resolucion: f64,
            umbral: f64,
            semilla: u64,
            ponderado: bool,
        ) -> Vec<Vec<u32>> {
            py.detach(|| comunidades::louvain(&self.g, resolucion, umbral, semilla, ponderado))
        }

        #[pyo3(signature = (comunidades, resolucion = 1.0, ponderado = true))]
        fn modularidad(
            &self,
            py: Python<'_>,
            comunidades: Vec<Vec<u32>>,
            resolucion: f64,
            ponderado: bool,
        ) -> PyResult<f64> {
            py.detach(|| comunidades::modularidad(&self.g, &comunidades, resolucion, ponderado))
                .map_err(PyValueError::new_err)
        }
    }

    /// Kruskal sobre una lista de aristas cualquiera (sin construir el grafo).
    #[pyfunction]
    fn kruskal(
        py: Python<'_>,
        n: usize,
        aristas: Vec<(u32, u32, i32)>,
    ) -> (Vec<(u32, u32, i32)>, i64) {
        py.detach(|| ufds::kruskal(n, &aristas))
    }

    /// Módulos por umbral sobre una lista de aristas cualquiera.
    #[pyfunction]
    fn modulos(
        py: Python<'_>,
        n: usize,
        aristas: Vec<(u32, u32, i32)>,
        umbral: i32,
    ) -> Vec<Vec<u32>> {
        py.detach(|| ufds::modulos(n, &aristas, umbral))
    }

    #[pyfunction]
    fn hilos() -> usize {
        rayon::current_num_threads()
    }

    #[pymodule]
    fn redes_nucleo(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<PyGrafo>()?;
        m.add_function(wrap_pyfunction!(kruskal, m)?)?;
        m.add_function(wrap_pyfunction!(modulos, m)?)?;
        m.add_function(wrap_pyfunction!(hilos, m)?)?;
        m.add("__version__", env!("CARGO_PKG_VERSION"))?;
        Ok(())
    }
}

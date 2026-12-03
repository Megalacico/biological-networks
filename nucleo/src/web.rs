//! Bindings para el navegador (WebAssembly, sin hilos). Los usa `Código fuente/web/app.js`.
//!
//! Los datos entran como arreglos tipados (Uint32Array / Uint16Array) y los resultados
//! salen igual, para no pasar por JSON en redes grandes.

use wasm_bindgen::prelude::*;

use crate::comunidades::Azar;
use crate::{caminos, centralidad, comunidades, grafo, ufds};

#[wasm_bindgen]
pub struct RedWeb {
    g: grafo::Grafo,
    expandidos: u32,
    costo: f64,
}

/// Rango de cada nodo según el tamaño de su grupo (0 = el grupo más grande).
fn rangos(n: usize, grupos: &[Vec<u32>]) -> Vec<u32> {
    let mut r = vec![0u32; n];
    for (k, g) in grupos.iter().enumerate() {
        for &u in g {
            r[u as usize] = k as u32;
        }
    }
    r
}

#[wasm_bindgen]
impl RedWeb {
    /// `origen`, `destino` y `puntaje` son las aristas en columnas.
    #[wasm_bindgen(constructor)]
    pub fn new(n: usize, origen: &[u32], destino: &[u32], puntaje: &[u16]) -> Result<RedWeb, JsError> {
        if origen.len() != destino.len() || origen.len() != puntaje.len() {
            return Err(JsError::new("las columnas de aristas tienen largos distintos"));
        }
        let aristas = origen
            .iter()
            .zip(destino)
            .zip(puntaje)
            .map(|((&u, &v), &w)| (u, v, w as i32))
            .collect();
        let g = grafo::Grafo::nuevo(n, aristas).map_err(|e| JsError::new(&e))?;
        Ok(RedWeb { g, expandidos: 0, costo: 0.0 })
    }

    #[wasm_bindgen(getter)]
    pub fn n(&self) -> usize {
        self.g.n
    }

    #[wasm_bindgen(getter)]
    pub fn m(&self) -> usize {
        self.g.aristas.len()
    }

    /// Nodos expandidos por la última búsqueda UCS/A* (0 para BFS).
    #[wasm_bindgen(getter)]
    pub fn expandidos(&self) -> u32 {
        self.expandidos
    }

    /// Costo de la última ruta (suma de 1000 - puntaje).
    #[wasm_bindgen(getter)]
    pub fn costo(&self) -> f64 {
        self.costo
    }

    /// Ruta entre `a` y `b` con "ucs", "astar" o "bfs". Vacía si no hay ruta.
    pub fn ruta(&mut self, a: usize, b: usize, algoritmo: &str) -> Result<Vec<u32>, JsError> {
        if a >= self.g.n || b >= self.g.n {
            return Err(JsError::new("proteína fuera de rango"));
        }
        let ruta = match algoritmo {
            "bfs" => {
                self.expandidos = 0;
                caminos::ruta_bfs(&self.g, a, b)
            }
            "ucs" | "astar" => {
                let r = caminos::a_estrella(&self.g, a, b, algoritmo == "astar");
                self.expandidos = r.expandidos as u32;
                r.ruta
            }
            otro => return Err(JsError::new(&format!("algoritmo desconocido: {otro}"))),
        };
        let ruta = ruta.unwrap_or_default();
        self.costo = ruta
            .windows(2)
            .map(|p| grafo::costo(self.g.puntaje(p[0] as usize, p[1] as usize).unwrap_or(0)) as f64)
            .sum();
        Ok(ruta)
    }

    pub fn puntaje(&self, u: usize, v: usize) -> i32 {
        self.g.puntaje(u, v).unwrap_or(-1)
    }

    pub fn grados(&self) -> Vec<u32> {
        (0..self.g.n).map(|u| self.g.grado(u) as u32).collect()
    }

    /// Módulo de cada nodo con aristas de puntaje >= umbral (0 = el módulo más grande).
    pub fn modulos(&self, umbral: i32) -> Vec<u32> {
        rangos(self.g.n, &ufds::modulos(self.g.n, &self.g.aristas, umbral))
    }

    /// Árbol de máxima confianza como [u0, v0, w0, u1, v1, w1, ...].
    pub fn kruskal(&self) -> Vec<u32> {
        let (arbol, _) = ufds::kruskal(self.g.n, &self.g.aristas);
        arbol.into_iter().flat_map(|(u, v, w)| [u, v, w as u32]).collect()
    }

    /// Comunidad de Louvain de cada nodo (0 = la más grande).
    pub fn louvain(&self, semilla: u32) -> Vec<u32> {
        rangos(self.g.n, &comunidades::louvain(&self.g, 1.0, 1e-7, semilla as u64, true))
    }

    /// Betweenness aproximada con `muestras` fuentes al azar (todas si muestras >= n).
    pub fn betweenness(&self, muestras: usize, semilla: u32) -> Vec<f64> {
        let n = self.g.n;
        if muestras >= n {
            return centralidad::betweenness(&self.g, None, false, true);
        }
        let mut todos: Vec<u32> = (0..n as u32).collect();
        Azar(semilla as u64).barajar(&mut todos);
        todos.truncate(muestras.max(2));
        centralidad::betweenness(&self.g, Some(&todos), false, true)
    }

    pub fn pagerank(&self) -> Vec<f64> {
        centralidad::pagerank(&self.g, 0.85, 1e-6, 100, true).0
    }

    /// Por nodo, cuántas de sus aristas van a otro grupo (tema o comunidad).
    pub fn aristas_entre_grupos(&self, grupo: &[u32]) -> Vec<u32> {
        let mut c = vec![0u32; self.g.n];
        for &(u, v, _) in &self.g.aristas {
            if grupo.get(u as usize) != grupo.get(v as usize) {
                c[u as usize] += 1;
                c[v as usize] += 1;
            }
        }
        c
    }
}

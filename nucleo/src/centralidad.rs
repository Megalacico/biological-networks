//! Centralidades: betweenness (Brandes, exacta o por muestreo, en paralelo) y PageRank.
//!
//! La escala de betweenness es la misma que `networkx.betweenness_centrality`
//! (endpoints=False), incluida la corrección de NetworkX 3.5+ cuando se muestrean fuentes,
//! así que con las mismas fuentes los valores coinciden hasta el redondeo.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};

#[cfg(feature = "paralelo")]
use rayon::prelude::*;

use crate::grafo::{costo, Grafo};

/// Costo usado por la betweenness ponderada: (1000 - puntaje) × n + 1. Ordena los caminos por
/// costo y, a igual costo, por número de saltos. Así ninguna arista cuesta 0 (con puntaje 1000
/// el algoritmo de Brandes deja de ser válido y NetworkX devuelve NaN) y los caminos de menor
/// costo siguen siendo los mismos que los de UCS.
#[inline]
fn costo_bc(w: i32, n: i64) -> i64 {
    costo(w) * n + 1
}

struct Estado {
    dist: Vec<i64>,
    sigma: Vec<f64>,
    delta: Vec<f64>,
    pos: Vec<u32>,
    orden: Vec<u32>,
    cola: VecDeque<u32>,
    heap: BinaryHeap<Reverse<(i64, u32)>>,
    bc: Vec<f64>,
}

impl Estado {
    fn nuevo(n: usize) -> Self {
        Estado {
            dist: vec![-1; n],
            sigma: vec![0.0; n],
            delta: vec![0.0; n],
            pos: vec![u32::MAX; n],
            orden: Vec::with_capacity(n),
            cola: VecDeque::new(),
            heap: BinaryHeap::new(),
            bc: vec![0.0; n],
        }
    }

    fn limpiar(&mut self) {
        for &v in &self.orden {
            let v = v as usize;
            self.dist[v] = -1;
            self.sigma[v] = 0.0;
            self.delta[v] = 0.0;
            self.pos[v] = u32::MAX;
        }
        self.orden.clear();
    }

    /// Caminos mínimos en saltos desde `s`: llena `orden`, `dist` y `sigma`.
    fn por_saltos(&mut self, g: &Grafo, s: usize) {
        self.dist[s] = 0;
        self.sigma[s] = 1.0;
        self.cola.push_back(s as u32);
        while let Some(u) = self.cola.pop_front() {
            let u = u as usize;
            self.pos[u] = self.orden.len() as u32;
            self.orden.push(u as u32);
            for (v, _) in g.vecinos(u) {
                if self.dist[v] < 0 {
                    self.dist[v] = self.dist[u] + 1;
                    self.cola.push_back(v as u32);
                }
                if self.dist[v] == self.dist[u] + 1 {
                    self.sigma[v] += self.sigma[u];
                }
            }
        }
    }

    /// Caminos mínimos por costo desde `s` (ver `costo_bc`).
    fn por_costo(&mut self, g: &Grafo, s: usize) {
        let n = g.n as i64;
        self.dist[s] = 0;
        self.sigma[s] = 1.0;
        self.heap.push(Reverse((0, s as u32)));
        while let Some(Reverse((d, u))) = self.heap.pop() {
            let u = u as usize;
            if self.pos[u] != u32::MAX || d > self.dist[u] {
                continue;
            }
            self.pos[u] = self.orden.len() as u32;
            self.orden.push(u as u32);
            // sigma[u] = suma de sigma de sus predecesores ya cerrados.
            if u != s {
                let mut sg = 0.0;
                for (v, w) in g.vecinos(u) {
                    if self.pos[v] < self.pos[u] && self.dist[v] + costo_bc(w, n) == d {
                        sg += self.sigma[v];
                    }
                }
                self.sigma[u] = sg;
            }
            for (v, w) in g.vecinos(u) {
                let nd = d + costo_bc(w, n);
                if self.pos[v] == u32::MAX && (self.dist[v] < 0 || nd < self.dist[v]) {
                    self.dist[v] = nd;
                    self.heap.push(Reverse((nd, v as u32)));
                }
            }
        }
    }

    fn acumular(&mut self, g: &Grafo, s: usize, ponderado: bool) {
        let n = g.n as i64;
        for i in (0..self.orden.len()).rev() {
            let w = self.orden[i] as usize;
            let coef = (1.0 + self.delta[w]) / self.sigma[w];
            for (v, p) in g.vecinos(w) {
                let es_pred = if ponderado {
                    self.pos[v] < self.pos[w] && self.dist[v] + costo_bc(p, n) == self.dist[w]
                } else {
                    self.dist[v] == self.dist[w] - 1
                };
                if es_pred {
                    self.delta[v] += self.sigma[v] * coef;
                }
            }
            if w != s {
                self.bc[w] += self.delta[w];
            }
        }
    }
}

/// Betweenness de todos los nodos. `fuentes = None` es la versión exacta (todas las fuentes);
/// con `Some(lista)` es la aproximación por muestreo de NetworkX (`k = lista.len()`).
pub fn betweenness(
    g: &Grafo,
    fuentes: Option<&[u32]>,
    ponderado: bool,
    normalizado: bool,
) -> Vec<f64> {
    let n = g.n;
    let todas: Vec<u32>;
    let lista = match fuentes {
        Some(f) => f,
        None => {
            todas = (0..n as u32).collect();
            &todas
        }
    };
    let paso = |mut st: Estado, &s: &u32| {
        let s = s as usize;
        if ponderado {
            st.por_costo(g, s);
        } else {
            st.por_saltos(g, s);
        }
        st.acumular(g, s, ponderado);
        st.limpiar();
        st
    };
    #[cfg(feature = "paralelo")]
    let mut bc = lista
        .par_iter()
        .fold(|| Estado::nuevo(n), paso)
        .map(|st| st.bc)
        .reduce(
            || vec![0.0; n],
            |mut a, b| {
                a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
                a
            },
        );
    #[cfg(not(feature = "paralelo"))]
    let mut bc = lista.iter().fold(Estado::nuevo(n), paso).bc;
    reescalar(&mut bc, fuentes, normalizado);
    bc
}

/// Misma escala que `networkx.algorithms.centrality.betweenness._rescale` con endpoints=False.
fn reescalar(bc: &mut [f64], fuentes: Option<&[u32]>, normalizado: bool) {
    let n_pares = bc.len() as f64 - 1.0; // N
    if n_pares < 2.0 {
        return;
    }
    match fuentes {
        None => {
            let escala = if normalizado {
                1.0 / (n_pares * (n_pares - 1.0))
            } else {
                0.5
            };
            bc.iter_mut().for_each(|x| *x *= escala);
        }
        Some(f) => {
            let k = f.len() as f64;
            let (fuente, resto) = if normalizado {
                (
                    1.0 / ((k - 1.0) * (n_pares - 1.0)),
                    1.0 / (k * (n_pares - 1.0)),
                )
            } else {
                (n_pares / ((k - 1.0) * 2.0), n_pares / (k * 2.0))
            };
            let mut es_fuente = vec![false; bc.len()];
            f.iter().for_each(|&s| es_fuente[s as usize] = true);
            for (i, x) in bc.iter_mut().enumerate() {
                *x *= if es_fuente[i] { fuente } else { resto };
            }
        }
    }
}

/// PageRank por iteración de potencias, igual que `networkx.pagerank` (nodos sin aristas
/// reparten su masa de forma uniforme). Devuelve (valores, iteraciones, convergió).
pub fn pagerank(
    g: &Grafo,
    alpha: f64,
    tol: f64,
    max_iter: usize,
    ponderado: bool,
) -> (Vec<f64>, usize, bool) {
    let n = g.n;
    if n == 0 {
        return (Vec::new(), 0, true);
    }
    let peso = |u: usize, v: usize, w: i32| -> f64 {
        let base = if ponderado { w as f64 } else { 1.0 };
        // Un lazo aparece dos veces en la lista de vecinos; NetworkX lo cuenta una vez.
        if u == v {
            base * 0.5
        } else {
            base
        }
    };
    let salida: Vec<f64> = (0..n)
        .map(|u| g.vecinos(u).map(|(v, w)| peso(u, v, w)).sum())
        .collect();
    let nf = n as f64;
    let mut x = vec![1.0 / nf; n];
    for it in 1..=max_iter {
        let colgante: f64 = (0..n).filter(|&u| salida[u] == 0.0).map(|u| x[u]).sum();
        let base = alpha * colgante / nf + (1.0 - alpha) / nf;
        // El grafo es no dirigido: lo que entra a v es lo que sale de sus vecinos hacia v.
        #[cfg(feature = "paralelo")]
        let nodos = (0..n).into_par_iter();
        #[cfg(not(feature = "paralelo"))]
        let nodos = 0..n;
        let nuevo: Vec<f64> = nodos
            .map(|v| {
                let mut s = 0.0;
                for (u, w) in g.vecinos(v) {
                    s += x[u] * peso(u, v, w) / salida[u];
                }
                alpha * s + base
            })
            .collect();
        let err: f64 = nuevo.iter().zip(&x).map(|(a, b)| (a - b).abs()).sum();
        x = nuevo;
        if err < nf * tol {
            let total: f64 = x.iter().sum();
            x.iter_mut().for_each(|v| *v /= total);
            return (x, it, true);
        }
    }
    (x, max_iter, false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn betweenness_camino() {
        // Camino 0-1-2-3: betweenness normalizada = [0, 2/3, 2/3, 0].
        let g = Grafo::nuevo(4, vec![(0, 1, 900), (1, 2, 900), (2, 3, 900)]).unwrap();
        for p in [false, true] {
            let b = betweenness(&g, None, p, true);
            let esperado = [0.0, 2.0 / 3.0, 2.0 / 3.0, 0.0];
            for (a, e) in b.iter().zip(esperado) {
                assert!((a - e).abs() < 1e-12, "{b:?}");
            }
        }
    }

    #[test]
    fn pagerank_suma_uno() {
        let g = Grafo::nuevo(4, vec![(0, 1, 900), (1, 2, 500), (2, 0, 700)]).unwrap();
        let (x, _, ok) = pagerank(&g, 0.85, 1e-10, 200, true);
        assert!(ok);
        assert!((x.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    }
}

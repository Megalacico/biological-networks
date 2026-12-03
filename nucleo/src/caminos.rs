//! BFS, Dijkstra (UCS) y A*.
//!
//! Son traducciones directas de `Código fuente/redes.py`: misma cola, mismo orden de
//! vecinos y mismo desempate en la cola de prioridad (f, g, nodo), así que devuelven
//! las mismas rutas y el mismo número de nodos expandidos que la versión en Python.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};

use crate::grafo::{costo, Grafo};

pub const SIN_PADRE: i64 = -1;

pub struct Bfs {
    /// Distancia en saltos, -1 si no se alcanza.
    pub dist: Vec<i32>,
    pub padre: Vec<i64>,
    /// Nodos en el orden en que se descubrieron.
    pub orden: Vec<u32>,
}

pub fn bfs(g: &Grafo, origen: usize) -> Bfs {
    let mut dist = vec![-1i32; g.n];
    let mut padre = vec![SIN_PADRE; g.n];
    let mut orden = Vec::with_capacity(g.n);
    let mut cola = VecDeque::new();
    dist[origen] = 0;
    orden.push(origen as u32);
    cola.push_back(origen);
    while let Some(u) = cola.pop_front() {
        for (v, _) in g.vecinos(u) {
            if dist[v] < 0 {
                dist[v] = dist[u] + 1;
                padre[v] = u as i64;
                orden.push(v as u32);
                cola.push_back(v);
            }
        }
    }
    Bfs { dist, padre, orden }
}

pub fn reconstruir(padre: &[i64], destino: usize) -> Vec<u32> {
    let mut ruta = vec![destino as u32];
    let mut u = padre[destino];
    while u != SIN_PADRE {
        ruta.push(u as u32);
        u = padre[u as usize];
    }
    ruta.reverse();
    ruta
}

/// Ruta con menos saltos. Corta el BFS apenas descubre el destino: el padre de cada nodo se fija
/// al descubrirlo, así que la ruta es la misma que con el BFS completo.
pub fn ruta_bfs(g: &Grafo, origen: usize, destino: usize) -> Option<Vec<u32>> {
    let mut padre = vec![SIN_PADRE; g.n];
    let mut visto = vec![false; g.n];
    let mut cola = VecDeque::new();
    visto[origen] = true;
    cola.push_back(origen);
    if origen == destino {
        return Some(vec![origen as u32]);
    }
    while let Some(u) = cola.pop_front() {
        for (v, _) in g.vecinos(u) {
            if !visto[v] {
                visto[v] = true;
                padre[v] = u as i64;
                if v == destino {
                    return Some(reconstruir(&padre, destino));
                }
                cola.push_back(v);
            }
        }
    }
    None
}

pub struct Busqueda {
    pub ruta: Option<Vec<u32>>,
    /// Costo total (suma de 1000 - puntaje); `None` si no hay ruta.
    pub costo: Option<i64>,
    pub expandidos: usize,
}

/// UCS (`usar_heuristica = false`) o A* con heurística = saltos BFS hasta el objetivo × costo
/// mínimo de arista. En la red del TB2 el costo mínimo es 1, así que coincide con la original.
pub fn a_estrella(g: &Grafo, inicio: usize, objetivo: usize, usar_heuristica: bool) -> Busqueda {
    let h: Vec<i64> = if usar_heuristica {
        let c = g.costo_minimo();
        bfs(g, objetivo)
            .dist
            .iter()
            .map(|&d| if d < 0 { 0 } else { d as i64 * c })
            .collect()
    } else {
        Vec::new()
    };
    let hval = |v: usize| if usar_heuristica { h[v] } else { 0 };
    let mut mejor_g = vec![i64::MAX; g.n];
    let mut padre = vec![SIN_PADRE; g.n];
    let mut visitado = vec![false; g.n];
    let mut cola = BinaryHeap::new();
    mejor_g[inicio] = 0;
    cola.push(Reverse((hval(inicio), 0i64, inicio as u32)));
    let mut expandidos = 0;
    while let Some(Reverse((_, gact, actual))) = cola.pop() {
        let actual = actual as usize;
        if visitado[actual] {
            continue;
        }
        visitado[actual] = true;
        expandidos += 1;
        if actual == objetivo {
            return Busqueda {
                ruta: Some(reconstruir(&padre, objetivo)),
                costo: Some(gact),
                expandidos,
            };
        }
        for (v, w) in g.vecinos(actual) {
            let nuevo = gact + costo(w);
            if nuevo < mejor_g[v] {
                mejor_g[v] = nuevo;
                padre[v] = actual as i64;
                cola.push(Reverse((nuevo + hval(v), nuevo, v as u32)));
            }
        }
    }
    Busqueda {
        ruta: None,
        costo: None,
        expandidos,
    }
}

pub struct Dijkstra {
    /// Costo mínimo desde el origen, -1 si no se alcanza.
    pub dist: Vec<i64>,
    pub padre: Vec<i64>,
}

/// Dijkstra desde un origen a todos los nodos, con costo = 1000 - puntaje.
pub fn dijkstra(g: &Grafo, origen: usize) -> Dijkstra {
    let mut dist = vec![i64::MAX; g.n];
    let mut padre = vec![SIN_PADRE; g.n];
    let mut hecho = vec![false; g.n];
    let mut cola = BinaryHeap::new();
    dist[origen] = 0;
    cola.push(Reverse((0i64, origen as u32)));
    while let Some(Reverse((d, u))) = cola.pop() {
        let u = u as usize;
        if hecho[u] {
            continue;
        }
        hecho[u] = true;
        for (v, w) in g.vecinos(u) {
            let nd = d + costo(w);
            if nd < dist[v] {
                dist[v] = nd;
                padre[v] = u as i64;
                cola.push(Reverse((nd, v as u32)));
            }
        }
    }
    for d in dist.iter_mut() {
        if *d == i64::MAX {
            *d = -1;
        }
    }
    Dijkstra { dist, padre }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ejemplo() -> Grafo {
        // 0 -900- 1 -900- 3 ; 0 -500- 2 -999- 3 ; 4 aislado
        Grafo::nuevo(5, vec![(0, 1, 900), (1, 3, 900), (0, 2, 500), (2, 3, 999)]).unwrap()
    }

    #[test]
    fn bfs_basico() {
        let r = bfs(&ejemplo(), 0);
        assert_eq!(r.dist, vec![0, 1, 1, 2, -1]);
        assert_eq!(reconstruir(&r.padre, 3), vec![0, 1, 3]);
    }

    #[test]
    fn ucs_y_a_estrella() {
        let g = ejemplo();
        for h in [false, true] {
            let b = a_estrella(&g, 0, 3, h);
            assert_eq!(b.ruta, Some(vec![0, 1, 3]));
            assert_eq!(b.costo, Some(200));
        }
        let b = a_estrella(&g, 0, 4, true);
        assert!(b.ruta.is_none());
        assert_eq!(dijkstra(&g, 0).dist, vec![0, 100, 201, 200, -1]);
    }
}

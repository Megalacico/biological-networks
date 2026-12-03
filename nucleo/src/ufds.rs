//! UFDS (union-find), Kruskal (árbol de máxima confianza) y módulos por umbral.

use crate::grafo::Grafo;

pub struct Ufds {
    padre: Vec<u32>,
    rango: Vec<u8>,
    pub conjuntos: usize,
}

impl Ufds {
    pub fn nuevo(n: usize) -> Self {
        Ufds {
            padre: (0..n as u32).collect(),
            rango: vec![0; n],
            conjuntos: n,
        }
    }

    pub fn find(&mut self, i: usize) -> usize {
        // Compresión de caminos, en forma iterativa.
        let mut raiz = i;
        while self.padre[raiz] as usize != raiz {
            raiz = self.padre[raiz] as usize;
        }
        let mut x = i;
        while self.padre[x] as usize != raiz {
            let sig = self.padre[x] as usize;
            self.padre[x] = raiz as u32;
            x = sig;
        }
        raiz
    }

    pub fn union(&mut self, i: usize, j: usize) -> bool {
        let (ri, rj) = (self.find(i), self.find(j));
        if ri == rj {
            return false;
        }
        match self.rango[ri].cmp(&self.rango[rj]) {
            std::cmp::Ordering::Less => self.padre[ri] = rj as u32,
            std::cmp::Ordering::Greater => self.padre[rj] = ri as u32,
            std::cmp::Ordering::Equal => {
                self.padre[rj] = ri as u32;
                self.rango[ri] += 1;
            }
        }
        self.conjuntos -= 1;
        true
    }
}

/// Árbol (o bosque) de expansión de peso máximo. Ordena por puntaje descendente con un
/// orden estable, igual que `sorted(edges, key=lambda e: -e[2])` en Python.
pub fn kruskal(n: usize, aristas: &[(u32, u32, i32)]) -> (Vec<(u32, u32, i32)>, i64) {
    let mut orden: Vec<usize> = (0..aristas.len()).collect();
    orden.sort_by_key(|&i| std::cmp::Reverse(aristas[i].2));
    let mut dsu = Ufds::nuevo(n);
    let mut arbol = Vec::with_capacity(n.saturating_sub(1));
    let mut total = 0i64;
    for i in orden {
        let (u, v, w) = aristas[i];
        if dsu.union(u as usize, v as usize) {
            arbol.push((u, v, w));
            total += w as i64;
            if dsu.conjuntos == 1 {
                break;
            }
        }
    }
    (arbol, total)
}

/// Agrupa nodos por componentes conexos usando solo aristas con puntaje >= umbral.
/// Los grupos salen en el mismo orden que en Python: por tamaño descendente y, a igual
/// tamaño, por el menor índice del grupo; dentro de cada grupo, índices crecientes.
pub fn modulos(n: usize, aristas: &[(u32, u32, i32)], umbral: i32) -> Vec<Vec<u32>> {
    let mut dsu = Ufds::nuevo(n);
    for &(u, v, w) in aristas {
        if w >= umbral {
            dsu.union(u as usize, v as usize);
        }
    }
    let mut id_grupo = vec![u32::MAX; n];
    let mut grupos: Vec<Vec<u32>> = Vec::new();
    for i in 0..n {
        let r = dsu.find(i);
        if id_grupo[r] == u32::MAX {
            id_grupo[r] = grupos.len() as u32;
            grupos.push(Vec::new());
        }
        grupos[id_grupo[r] as usize].push(i as u32);
    }
    grupos.sort_by_key(|g| std::cmp::Reverse(g.len()));
    grupos
}

pub fn componentes(g: &Grafo) -> Vec<Vec<u32>> {
    modulos(g.n, &g.aristas, i32::MIN)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kruskal_y_modulos() {
        let aristas = vec![(0, 1, 900), (1, 2, 700), (0, 2, 800), (3, 4, 950)];
        let (arbol, total) = kruskal(5, &aristas);
        assert_eq!(arbol, vec![(3, 4, 950), (0, 1, 900), (0, 2, 800)]);
        assert_eq!(total, 2650);
        assert_eq!(
            modulos(5, &aristas, 850),
            vec![vec![0, 1], vec![3, 4], vec![2]]
        );
    }
}

//! Grafo no dirigido y ponderado guardado en formato CSR (compressed sparse row).
//!
//! Los vecinos de cada nodo quedan en el mismo orden en que los agrega la clase
//! `Red` de Python (orden de las aristas en el archivo), así que los recorridos
//! visitan los nodos en el mismo orden y devuelven exactamente las mismas rutas.

/// Costo de recorrer una arista con puntaje `w` (0 a 1000): más confianza, menos costo.
#[inline]
pub fn costo(w: i32) -> i64 {
    1000 - w as i64
}

#[derive(Clone, Debug)]
pub struct Grafo {
    pub n: usize,
    /// `inicio[u]..inicio[u + 1]` son las posiciones de los vecinos de `u`.
    pub inicio: Vec<usize>,
    pub vecino: Vec<u32>,
    pub peso: Vec<i32>,
    /// Aristas en el orden original: (origen, destino, puntaje).
    pub aristas: Vec<(u32, u32, i32)>,
}

impl Grafo {
    pub fn nuevo(n: usize, aristas: Vec<(u32, u32, i32)>) -> Result<Self, String> {
        let mut grado = vec![0usize; n + 1];
        for (i, &(u, v, _)) in aristas.iter().enumerate() {
            if u as usize >= n || v as usize >= n {
                return Err(format!(
                    "la arista {i} ({u}, {v}) usa un nodo fuera de 0..{n}"
                ));
            }
            grado[u as usize] += 1;
            grado[v as usize] += 1;
        }
        let mut inicio = vec![0usize; n + 1];
        for u in 0..n {
            inicio[u + 1] = inicio[u] + grado[u];
        }
        let total = inicio[n];
        let mut vecino = vec![0u32; total];
        let mut peso = vec![0i32; total];
        let mut cursor = inicio.clone();
        for &(u, v, w) in &aristas {
            let (u, v) = (u as usize, v as usize);
            vecino[cursor[u]] = v as u32;
            peso[cursor[u]] = w;
            cursor[u] += 1;
            vecino[cursor[v]] = u as u32;
            peso[cursor[v]] = w;
            cursor[v] += 1;
        }
        Ok(Grafo {
            n,
            inicio,
            vecino,
            peso,
            aristas,
        })
    }

    #[inline]
    pub fn vecinos(&self, u: usize) -> impl Iterator<Item = (usize, i32)> + '_ {
        let r = self.inicio[u]..self.inicio[u + 1];
        self.vecino[r.clone()]
            .iter()
            .map(|&v| v as usize)
            .zip(self.peso[r].iter().copied())
    }

    #[inline]
    pub fn grado(&self, u: usize) -> usize {
        self.inicio[u + 1] - self.inicio[u]
    }

    pub fn puntaje(&self, u: usize, v: usize) -> Option<i32> {
        self.vecinos(u).find(|&(x, _)| x == v).map(|(_, w)| w)
    }

    /// Costo mínimo de una arista. Sirve para que la heurística de A* (saltos × costo mínimo)
    /// nunca sobreestime, aun si hay aristas con puntaje 1000 (costo 0).
    pub fn costo_minimo(&self) -> i64 {
        self.peso
            .iter()
            .map(|&w| costo(w))
            .min()
            .unwrap_or(0)
            .max(0)
    }
}

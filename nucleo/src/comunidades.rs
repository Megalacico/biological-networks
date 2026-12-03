//! Detección de comunidades con Louvain y cálculo de modularidad.
//!
//! Misma definición de modularidad que `networkx.community.modularity`
//! (Q = Σ_c [L_c / m − γ (d_c / 2m)²]) y el mismo esquema que
//! `networkx.community.louvain_communities`: mover nodos en orden aleatorio mientras
//! mejore la modularidad, agregar comunidades en supernodos y repetir mientras la
//! ganancia por nivel supere `umbral`.

use crate::grafo::Grafo;

/// Generador pseudoaleatorio pequeño (SplitMix64) para que el resultado dependa solo de la semilla.
pub(crate) struct Azar(pub(crate) u64);

impl Azar {
    pub(crate) fn siguiente(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub(crate) fn barajar<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = (self.siguiente() % (i as u64 + 1)) as usize;
            v.swap(i, j);
        }
    }
}

/// Grafo ponderado con lazos, para los niveles agregados de Louvain.
struct Nivel {
    inicio: Vec<usize>,
    vecino: Vec<u32>,
    peso: Vec<f64>,
    /// Peso del lazo de cada nodo (contado una vez).
    lazo: Vec<f64>,
}

impl Nivel {
    fn n(&self) -> usize {
        self.lazo.len()
    }

    /// Grado ponderado como en NetworkX: un lazo suma dos veces su peso.
    fn fuerza(&self, u: usize) -> f64 {
        self.peso[self.inicio[u]..self.inicio[u + 1]]
            .iter()
            .sum::<f64>()
            + 2.0 * self.lazo[u]
    }

    fn desde_grafo(g: &Grafo, ponderado: bool) -> Self {
        let n = g.n;
        let mut lazo = vec![0.0; n];
        let mut listas: Vec<Vec<(u32, f64)>> = vec![Vec::new(); n];
        for &(u, v, w) in &g.aristas {
            let p = if ponderado { w as f64 } else { 1.0 };
            if u == v {
                lazo[u as usize] += p;
            } else {
                listas[u as usize].push((v, p));
                listas[v as usize].push((u, p));
            }
        }
        Self::desde_listas(listas, lazo)
    }

    fn desde_listas(listas: Vec<Vec<(u32, f64)>>, lazo: Vec<f64>) -> Self {
        let mut inicio = Vec::with_capacity(listas.len() + 1);
        inicio.push(0);
        let mut vecino = Vec::new();
        let mut peso = Vec::new();
        for l in listas {
            for (v, p) in l {
                vecino.push(v);
                peso.push(p);
            }
            inicio.push(vecino.len());
        }
        Nivel {
            inicio,
            vecino,
            peso,
            lazo,
        }
    }

    /// Une los nodos de cada comunidad en un supernodo.
    fn agregar(&self, com: &[u32], k: usize) -> Self {
        let mut lazo = vec![0.0; k];
        let mut mapas: Vec<std::collections::HashMap<u32, f64>> = vec![Default::default(); k];
        for u in 0..self.n() {
            let cu = com[u];
            lazo[cu as usize] += self.lazo[u];
            for i in self.inicio[u]..self.inicio[u + 1] {
                let v = self.vecino[i] as usize;
                let cv = com[v];
                if cu == cv {
                    // Cada arista interna aparece dos veces (u→v y v→u).
                    lazo[cu as usize] += self.peso[i] / 2.0;
                } else {
                    *mapas[cu as usize].entry(cv).or_insert(0.0) += self.peso[i];
                }
            }
        }
        let listas = mapas
            .into_iter()
            .map(|m| {
                let mut l: Vec<(u32, f64)> = m.into_iter().collect();
                l.sort_unstable_by_key(|x| x.0);
                l
            })
            .collect();
        Self::desde_listas(listas, lazo)
    }
}

/// Una pasada de movimientos locales. Devuelve la comunidad de cada nodo (renumerada 0..k) y k.
fn mover(nivel: &Nivel, m2: f64, resolucion: f64, azar: &mut Azar) -> (Vec<u32>, usize, bool) {
    let n = nivel.n();
    let fuerza: Vec<f64> = (0..n).map(|u| nivel.fuerza(u)).collect();
    let mut com: Vec<u32> = (0..n as u32).collect();
    let mut total = fuerza.clone(); // Σ de fuerzas por comunidad
    let mut orden: Vec<usize> = (0..n).collect();
    azar.barajar(&mut orden);
    let mut peso_a = vec![0.0f64; n];
    let mut tocadas: Vec<u32> = Vec::new();
    let mut hubo_cambio = false;
    loop {
        let mut movidos = 0;
        for &u in &orden {
            let cu = com[u] as usize;
            let ku = fuerza[u];
            for i in nivel.inicio[u]..nivel.inicio[u + 1] {
                let c = com[nivel.vecino[i] as usize];
                if peso_a[c as usize] == 0.0 {
                    tocadas.push(c);
                }
                peso_a[c as usize] += nivel.peso[i];
            }
            total[cu] -= ku;
            // Ganancia de entrar a c: k_u,c / m − γ Σ_c k_u / (2 m²); se compara sin el factor común.
            let ganancia = |c: usize, w: f64| w - resolucion * total[c] * ku / m2;
            let mut mejor = cu;
            let mut mejor_g = ganancia(cu, peso_a[cu]);
            for &c in &tocadas {
                let c = c as usize;
                let gc = ganancia(c, peso_a[c]);
                if gc > mejor_g {
                    mejor_g = gc;
                    mejor = c;
                }
            }
            total[mejor] += ku;
            if mejor != cu {
                com[u] = mejor as u32;
                movidos += 1;
            }
            for &c in &tocadas {
                peso_a[c as usize] = 0.0;
            }
            peso_a[cu] = 0.0;
            tocadas.clear();
        }
        if movidos == 0 {
            break;
        }
        hubo_cambio = true;
    }
    let mut nuevo_id = vec![u32::MAX; n];
    let mut k = 0usize;
    for c in com.iter_mut() {
        if nuevo_id[*c as usize] == u32::MAX {
            nuevo_id[*c as usize] = k as u32;
            k += 1;
        }
        *c = nuevo_id[*c as usize];
    }
    (com, k, hubo_cambio)
}

fn modularidad_nivel(nivel: &Nivel, com: &[u32], k: usize, m2: f64, resolucion: f64) -> f64 {
    let mut interno = vec![0.0; k];
    let mut grado = vec![0.0; k];
    for u in 0..nivel.n() {
        let c = com[u] as usize;
        grado[c] += nivel.fuerza(u);
        interno[c] += 2.0 * nivel.lazo[u];
        for i in nivel.inicio[u]..nivel.inicio[u + 1] {
            if com[nivel.vecino[i] as usize] as usize == c {
                interno[c] += nivel.peso[i];
            }
        }
    }
    (0..k)
        .map(|c| interno[c] / m2 - resolucion * (grado[c] / m2).powi(2))
        .sum()
}

/// Comunidades de Louvain, ordenadas por tamaño descendente (índices crecientes dentro).
pub fn louvain(
    g: &Grafo,
    resolucion: f64,
    umbral: f64,
    semilla: u64,
    ponderado: bool,
) -> Vec<Vec<u32>> {
    let mut nivel = Nivel::desde_grafo(g, ponderado);
    let m2: f64 = (0..nivel.n()).map(|u| nivel.fuerza(u)).sum();
    let mut miembro: Vec<u32> = (0..g.n as u32).collect(); // nodo original → supernodo
    if m2 == 0.0 {
        return agrupar(&miembro, g.n);
    }
    let mut azar = Azar(semilla);
    let identidad: Vec<u32> = (0..g.n as u32).collect();
    let mut q = modularidad_nivel(&nivel, &identidad, g.n, m2, resolucion);
    loop {
        let (com, k, cambio) = mover(&nivel, m2, resolucion, &mut azar);
        if !cambio {
            break;
        }
        let q_nuevo = modularidad_nivel(&nivel, &com, k, m2, resolucion);
        if q_nuevo - q <= umbral {
            // NetworkX se queda con la partición del nivel anterior si la mejora es menor al umbral.
            break;
        }
        q = q_nuevo;
        for x in miembro.iter_mut() {
            *x = com[*x as usize];
        }
        nivel = nivel.agregar(&com, k);
    }
    let k = miembro.iter().map(|&c| c as usize + 1).max().unwrap_or(0);
    agrupar(&miembro, k)
}

fn agrupar(miembro: &[u32], k: usize) -> Vec<Vec<u32>> {
    let mut grupos = vec![Vec::new(); k];
    for (u, &c) in miembro.iter().enumerate() {
        grupos[c as usize].push(u as u32);
    }
    grupos.retain(|g| !g.is_empty());
    grupos.sort_by_key(|g| std::cmp::Reverse(g.len()));
    grupos
}

/// Modularidad de una partición del grafo original (cada nodo en a lo más una comunidad;
/// los nodos que no aparecen cuentan como comunidades de un solo nodo).
pub fn modularidad(
    g: &Grafo,
    comunidades: &[Vec<u32>],
    resolucion: f64,
    ponderado: bool,
) -> Result<f64, String> {
    let nivel = Nivel::desde_grafo(g, ponderado);
    let m2: f64 = (0..nivel.n()).map(|u| nivel.fuerza(u)).sum();
    if m2 == 0.0 {
        return Ok(0.0);
    }
    let mut com = vec![u32::MAX; g.n];
    for (c, grupo) in comunidades.iter().enumerate() {
        for &u in grupo {
            let u = u as usize;
            if u >= g.n {
                return Err(format!("el nodo {u} no existe"));
            }
            if com[u] != u32::MAX {
                return Err(format!("el nodo {u} está en más de una comunidad"));
            }
            com[u] = c as u32;
        }
    }
    let mut k = comunidades.len();
    for c in com.iter_mut() {
        if *c == u32::MAX {
            *c = k as u32;
            k += 1;
        }
    }
    Ok(modularidad_nivel(&nivel, &com, k, m2, resolucion))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dos_triangulos() {
        // Dos triángulos unidos por una arista débil: Louvain debe separarlos.
        let g = Grafo::nuevo(
            6,
            vec![
                (0, 1, 900),
                (1, 2, 900),
                (0, 2, 900),
                (3, 4, 900),
                (4, 5, 900),
                (3, 5, 900),
                (2, 3, 100),
            ],
        )
        .unwrap();
        for semilla in 0..5 {
            let c = louvain(&g, 1.0, 1e-7, semilla, true);
            assert_eq!(c, vec![vec![0, 1, 2], vec![3, 4, 5]]);
        }
        let q = modularidad(&g, &[vec![0, 1, 2], vec![3, 4, 5]], 1.0, false).unwrap();
        assert!((q - 0.357142857142857).abs() < 1e-9, "{q}");
    }
}

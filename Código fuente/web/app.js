// Conexiones entre proteínas: el científico pega su lista de genes y ve cómo se conectan, con qué
// evidencia, qué vías comparten y qué fármacos actúan cerca.
//
// La red se filtra y se recorre en el navegador; el núcleo en Rust compilado a WebAssembly
// (nucleo/src/web.rs) calcula la importancia global de cada proteína (PageRank sobre el proteoma).
// Las vías salen de g:Profiler y los fármacos de DGIdb, a través del worker (worker/index.js).
import init, { RedWeb } from "./wasm/redes_nucleo.js";
import { forceSimulation, forceLink, forceManyBody, forceCenter, forceCollide } from "./vendor/d3-force.js";

// ------------------------------------------------------------------ constantes

const CLASE = { fisica: 1, base: 2, texto: 4, prediccion: 8 };
const NOMBRE_CLASE = { 1: "física", 2: "base de datos", 4: "textmining", 8: "predicción" };
const CSS_CLASE = { 1: "fisica", 2: "base", 4: "texto", 8: "prediccion" };
const FUENTE = { 1: "STRING", 2: "BioGRID", 4: "HIPPIE", 8: "BioPlex", 16: "OmniPath" };
const BAJA_ESCALA = 32;
const ROLES = {
  propia: { nombre: "Tus proteínas", var: "--propia" },
  conectora: { nombre: "Conectoras (unen grupos)", var: "--conectora" },
  sugerida: { nombre: "Sugeridas (interactúan con varias)", var: "--sugerida" },
};
const NIVELES = [[900, "muy alta"], [700, "alta"], [400, "media"]];
const FUENTES_VIA = {
  "GO:BP": "Proceso biológico (GO)", "GO:MF": "Función molecular (GO)", "GO:CC": "Componente celular (GO)",
  KEGG: "KEGG", REAC: "Reactome", WP: "WikiPathways",
};
const GRUPOS_VIA = [
  ["todas", "Todas", null],
  ["vias", "Vías", ["KEGG", "REAC", "WP"]],
  ["procesos", "Procesos", ["GO:BP"]],
  ["funciones", "Funciones", ["GO:MF"]],
  ["componentes", "Componentes", ["GO:CC"]],
];
const CATEGORIAS = {
  "CLINICALLY ACTIONABLE": "Accionable en clínica",
  "TUMOR SUPPRESSOR": "Supresor tumoral",
  "DRUG RESISTANCE": "Resistencia a fármacos",
  "DRUGGABLE GENOME": "Genoma farmacológico",
  "KINASE": "Quinasa",
  "TRANSCRIPTION FACTOR": "Factor de transcripción",
  "TRANSCRIPTION FACTOR BINDING": "Une factores de transcripción",
  "CELL SURFACE": "Superficie celular",
  "G PROTEIN COUPLED RECEPTOR": "Receptor acoplado a proteína G",
  "ION CHANNEL": "Canal iónico",
  "PROTEASE": "Proteasa",
  "PHOSPHATASE": "Fosfatasa",
  "DNA REPAIR": "Reparación del ADN",
  "HISTONE MODIFICATION": "Modificación de histonas",
  "NUCLEAR HORMONE RECEPTOR": "Receptor nuclear",
  "ENZYME": "Enzima",
  "TRANSPORTER": "Transportador",
  "EXTERNAL SIDE OF PLASMA MEMBRANE": "Cara externa de la membrana",
  "B30_2 SPRY DOMAIN": "Dominio B30.2/SPRY",
};
const CATEGORIAS_CANCER = new Set(["CLINICALLY ACTIONABLE", "TUMOR SUPPRESSOR", "DRUG RESISTANCE"]);
const EJEMPLOS = {
  adn: "BRCA1 BRCA2 PALB2 RAD51 ATM CHEK2 TP53 BARD1 RAD51C BRIP1 MRE11 NBN",
  insulina: "INS INSR IRS1 IRS2 PIK3CA PIK3R1 AKT2 SLC2A4 FOXO1 PTPN1 GSK3B",
  inflamacion: "IL6 IL1B TNF IL6R JAK1 STAT3 NFKB1 TLR4 CXCL8 IL10 MYD88",
  parkinson: "SNCA LRRK2 PRKN PINK1 PARK7 GBA VPS35 UCHL1 ATP13A2 DNAJC6",
};
const MAX_PROTEINAS = 500;

// ------------------------------------------------------------------ estado

let listas = [];          // redes.json
let info = null;          // red elegida
let nodos = null;         // {nombre[], grado, ensembl[], uniprot[], entrez[], proteina[]}
let indice = new Map();   // NOMBRE (mayúsculas) -> i
let alias = new Map();    // ALIAS -> nombre
let aristas = null;       // {o, d, w: Uint16Array}
let ev = null;            // {clases, fuentes, exp, db, txt, signo, pubs: Uint8Array} o null
let funciones = null;     // Map nombre -> función (carga diferida)
let pagerankPct = null;   // percentil de PageRank por proteína (0-100)
let filtroCache = null;   // {clave, inicio, vecino, arista, grado, m, red}
let analisis = null;      // resultado del último análisis
let posiciones = null;    // [{x, y}] por nodo mostrado
let vista = { k: 1, x: 0, y: 0 };
let enriquecimiento = null;
let farmacos = null;      // {SIMBOLO: {categorias, farmacos}}
let grupoVia = "todas";
let viaSeleccionada = null;
let orden = {};

const $ = id => document.getElementById(id);
const fmt = x => Number(x).toLocaleString("es");
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
const simbolo = nombre => nombre.split("_")[0];
const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();

function estado(texto, tipo = "") {
  const e = $("estado");
  e.textContent = texto;
  e.className = "estado " + tipo;
}

async function traer(ruta, tipo = "text") {
  const r = await fetch(ruta);
  if (!r.ok) throw new Error("No se pudo cargar " + ruta);
  return tipo === "bin" ? r.arrayBuffer() : tipo === "json" ? r.json() : r.text();
}

// ------------------------------------------------------------------ carga de la red

async function iniciar() {
  try {
    await init();
    listas = await traer("data/redes.json", "json");
    $("red").innerHTML = listas.map(r => `<option value="${r.clave}">${esc(r.titulo)} · ${fmt(r.proteinas)} proteínas</option>`).join("");
    const params = new URLSearchParams(location.hash.slice(1));
    if (params.get("red") && listas.some(r => r.clave === params.get("red"))) $("red").value = params.get("red");
    if (params.get("conf")) $("confianza").value = params.get("conf");
    if (params.get("sug")) $("sugeridas").value = params.get("sug");
    if (params.get("ev")) {
      const bits = +params.get("ev");
      document.querySelectorAll("#evidencias input").forEach(c => c.checked = (bits & +c.value) > 0);
    }
    if (params.get("con") === "0") $("conectoras").checked = false;
    actualizarEtiquetas();
    await cargarRed($("red").value);
    if (params.get("genes")) {
      $("entrada").value = params.get("genes").split(",").join(" ");
      analizar();
    }
  } catch (e) {
    console.error(e);
    estado("Error: " + e.message, "error");
  }
}

async function cargarRed(clave) {
  info = listas.find(r => r.clave === clave);
  $("analizar").disabled = true;
  estado(`Cargando ${fmt(info.proteinas)} proteínas y ${fmt(info.aristas)} interacciones…`);
  const base = `data/${clave}/`;
  const [tsv, bin, evbin, aliasTxt] = await Promise.all([
    traer(base + "nodos.tsv"), traer(base + "aristas.bin", "bin"),
    info.evidencia ? traer(base + "evidencia.bin", "bin") : null,
    traer(base + "alias.tsv").catch(() => ""),
  ]);
  const filas = tsv.trimEnd().split("\n").slice(1).map(l => l.split("\t"));
  nodos = {
    n: filas.length,
    nombre: filas.map(f => f[0]),
    grado: Uint32Array.from(filas, f => +f[1]),
    ensembl: filas.map(f => f[2] || ""),
    uniprot: filas.map(f => f[3] || ""),
    entrez: filas.map(f => f[4] || ""),
    proteina: filas.map(f => f[5] || ""),
  };
  indice = new Map(nodos.nombre.map((n, i) => [n.toUpperCase(), i]));
  alias = new Map(aliasTxt.trimEnd().split("\n").filter(Boolean).map(l => l.split("\t")));
  const m = bin.byteLength / 6;
  aristas = { m, o: new Uint16Array(bin, 0, m), d: new Uint16Array(bin, 2 * m, m), w: new Uint16Array(bin, 4 * m, m) };
  ev = null;
  if (evbin) {
    const col = k => new Uint8Array(evbin, k * m, m);
    ev = { clases: col(0), fuentes: col(1), exp: col(2), db: col(3), txt: col(4), signo: col(5), pubs: col(6) };
  }
  funciones = null;
  pagerankPct = null;
  filtroCache = null;
  $("evidencias").disabled = !ev;
  $("sinEvidencia").hidden = !!ev;
  $("sub").textContent = `${info.fuente} · ${fmt(info.proteinas)} proteínas · ${fmt(info.aristas)} interacciones`;
  estado("Listo", "listo");
  $("analizar").disabled = false;
}

function cargarFunciones() {
  if (!funciones) {
    funciones = traer(`data/${info.clave}/funciones.tsv`).then(t =>
      new Map(t.trimEnd().split("\n").map(l => l.split("\t"))));
  }
  return funciones;
}

// ------------------------------------------------------------------ filtro de interacciones

function clasesElegidas() {
  if (!ev) return 15;
  let bits = 0;
  document.querySelectorAll("#evidencias input:checked").forEach(c => bits |= +c.value);
  return bits;
}

/** Lista de adyacencia (CSR) con las aristas que pasan el filtro de evidencia y confianza. */
function filtro() {
  const clases = clasesElegidas(), umbral = +$("confianza").value;
  const clave = `${info.clave}|${clases}|${umbral}`;
  if (filtroCache?.clave === clave) return filtroCache;
  const { m, o, d, w } = aristas;
  const n = nodos.n;
  const grado = new Uint32Array(n);
  const pasa = new Uint8Array(m);
  let total = 0;
  for (let e = 0; e < m; e++) {
    if (w[e] < umbral || (ev && !(ev.clases[e] & clases))) continue;
    pasa[e] = 1;
    grado[o[e]]++; grado[d[e]]++;
    total++;
  }
  const inicio = new Uint32Array(n + 1);
  for (let i = 0; i < n; i++) inicio[i + 1] = inicio[i] + grado[i];
  const lleno = inicio.slice(0, n);
  const vecino = new Uint32Array(2 * total), arista = new Uint32Array(2 * total);
  for (let e = 0; e < m; e++) {
    if (!pasa[e]) continue;
    const a = o[e], b = d[e];
    vecino[lleno[a]] = b; arista[lleno[a]++] = e;
    vecino[lleno[b]] = a; arista[lleno[b]++] = e;
  }
  filtroCache = { clave, inicio, vecino, arista, grado, m: total };
  return filtroCache;
}

/**
 * Ruta más confiable entre dos proteínas: cada paso cuesta 1 + (1000 − puntaje) / 250, así que
 * se prefieren pocos intermediarios y, entre rutas igual de cortas, las de mayor confianza.
 */
function rutaConfiable(f, a, b) {
  const n = nodos.n;
  const dist = new Float64Array(n).fill(Infinity), padre = new Int32Array(n).fill(-1);
  const heap = [[0, a]];
  dist[a] = 0;
  const subir = () => { let i = heap.length - 1; while (i > 0) { const p = (i - 1) >> 1; if (heap[p][0] <= heap[i][0]) break; [heap[p], heap[i]] = [heap[i], heap[p]]; i = p; } };
  const sacar = () => {
    const top = heap[0], ult = heap.pop();
    if (heap.length) {
      heap[0] = ult;
      let i = 0;
      for (;;) {
        const l = 2 * i + 1, r = l + 1;
        let m = i;
        if (l < heap.length && heap[l][0] < heap[m][0]) m = l;
        if (r < heap.length && heap[r][0] < heap[m][0]) m = r;
        if (m === i) break;
        [heap[m], heap[i]] = [heap[i], heap[m]]; i = m;
      }
    }
    return top;
  };
  while (heap.length) {
    const [d, u] = sacar();
    if (d > dist[u]) continue;
    if (u === b) break;
    for (let k = f.inicio[u]; k < f.inicio[u + 1]; k++) {
      const v = f.vecino[k];
      const nd = d + 1 + (1000 - aristas.w[f.arista[k]]) / 250;
      if (nd < dist[v]) { dist[v] = nd; padre[v] = u; heap.push([nd, v]); subir(); }
    }
  }
  if (padre[b] < 0) return [];
  const ruta = [b];
  while (ruta[ruta.length - 1] !== a) ruta.push(padre[ruta[ruta.length - 1]]);
  return ruta.reverse();
}

function puntajeEntre(f, u, v) {
  for (let k = f.inicio[u]; k < f.inicio[u + 1]; k++) if (f.vecino[k] === v) return aristas.w[f.arista[k]];
  return 0;
}

function calcularPagerank() {
  if (pagerankPct) return pagerankPct;
  const red = new RedWeb(nodos.n, Uint32Array.from(aristas.o), Uint32Array.from(aristas.d), aristas.w);
  const pr = red.pagerank();
  red.free();
  const ordenados = Array.from(pr.keys()).sort((a, b) => pr[a] - pr[b]);
  pagerankPct = new Float32Array(nodos.n);
  ordenados.forEach((i, r) => pagerankPct[i] = 100 * (r + 1) / nodos.n);
  return pagerankPct;
}

// ------------------------------------------------------------------ reconocer la lista

function reconocer(texto) {
  const tokens = texto.split(/[\s,;|]+/).map(t => t.trim().replace(/^["']|["']$/g, "")).filter(Boolean);
  const vistos = new Set(), ids = [], faltan = [], traducidos = [];
  for (const t of tokens) {
    const clave = t.toUpperCase().replace(/^ENTREZ:|^UNIPROT:/, "").replace(/\.\d+$/, "");
    let i = indice.get(clave);
    if (i === undefined && alias.has(clave)) {
      i = indice.get(alias.get(clave).toUpperCase());
      if (i !== undefined) traducidos.push([t, nodos.nombre[i]]);
    }
    if (i === undefined) { faltan.push(t); continue; }
    if (!vistos.has(i)) { vistos.add(i); ids.push(i); }
  }
  return { ids, faltan, traducidos };
}

// ------------------------------------------------------------------ estadística

function lgamma(x) {
  const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155,
    0.1208650973866179e-2, -0.5395239384953e-5];
  let y = x, t = x + 5.5;
  t -= (x + 0.5) * Math.log(t);
  let s = 1.000000000190015;
  for (const ci of c) s += ci / ++y;
  return -t + Math.log(2.5066282746310005 * s / x);
}
const lcomb = (n, k) => lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);

/** P(X >= k) con X ~ hipergeométrica(N población, K éxitos, n extracciones). */
function hipergeometrica(k, N, K, n) {
  let p = 0;
  const base = lcomb(N, n);
  for (let i = k; i <= Math.min(K, n); i++) p += Math.exp(lcomb(K, i) + lcomb(N - K, n - i) - base);
  return Math.min(1, p);
}

/** P(X >= k) con X ~ Poisson(lambda). */
function poisson(k, lambda) {
  if (k <= 0) return 1;
  if (lambda <= 0) return 0;
  let p = 0;
  for (let i = k; i < k + 2000; i++) {
    const t = Math.exp(i * Math.log(lambda) - lambda - lgamma(i + 1));
    p += t;
    if (t < 1e-16 * p && i > lambda) break;
  }
  return Math.min(1, p);
}

const fmtP = p => p < 1e-300 ? "< 1e-300" : p < 0.001 ? p.toExponential(1).replace("e", "×10^").replace(/\^(-?\d+)/, (_, x) => toSup(x)) : p.toFixed(3);
function toSup(x) {
  const s = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
  return String(x).split("").map(c => s[c]).join("");
}

// ------------------------------------------------------------------ análisis

function analizar() {
  if (!nodos) return;
  const { ids, faltan, traducidos } = reconocer($("entrada").value);
  mostrarReconocidas(ids, faltan, traducidos);
  if (!ids.length) {
    analisis = null;
    $("panelResultados").hidden = true;
    $("inicio").hidden = false;
    return;
  }
  if (ids.length > MAX_PROTEINAS) {
    $("reconocidas").innerHTML += `<p class="error">Máximo ${MAX_PROTEINAS} proteínas por análisis.</p>`;
    return;
  }
  $("analizar").disabled = true;
  estado("Conectando…");
  setTimeout(() => {
    try {
      const t0 = performance.now();
      const f = filtro();
      analisis = conectar(ids, f);
      analisis.ms = performance.now() - t0;
      guardarEnUrl(ids);
      viaSeleccionada = null;
      enriquecimiento = null;
      farmacos = null;
      $("colorPor").value = "rol";
      $("inicio").hidden = true;
      $("panelResultados").hidden = false;
      $("ficha").hidden = true;
      calcularPagerank();
      mostrarResumen();
      distribuir();
      dibujarRed();
      mostrarInteracciones();
      mostrarProteinas();
      pedirVias();
      pedirFarmacos();
      estado(`Listo · red calculada en ${Math.round(analisis.ms)} ms`, "listo");
      if (window.innerWidth < 900) $("panelResultados").scrollIntoView({ behavior: "smooth" });
    } catch (e) {
      console.error(e);
      estado("Error: " + e.message, "error");
    } finally {
      $("analizar").disabled = false;
    }
  }, 20);
}

function mostrarReconocidas(ids, faltan, traducidos) {
  let html = "";
  if (ids.length) html += `<b>${ids.length}</b> reconocida${ids.length === 1 ? "" : "s"} en la red. `;
  if (traducidos.length) {
    html += `<span class="alias">Se tradujeron: ${traducidos.slice(0, 8).map(([a, b]) => `${esc(a)} → ${esc(b)}`).join(", ")}` +
      (traducidos.length > 8 ? ` y ${traducidos.length - 8} más` : "") + ". </span>";
  }
  if (faltan.length) {
    html += `<span class="no">No están en la red: ${faltan.slice(0, 12).map(esc).join(", ")}` +
      (faltan.length > 12 ? ` y ${faltan.length - 12} más` : "") + ".</span>";
  }
  if (!ids.length && !faltan.length) html = `<span class="no">Escribe al menos una proteína.</span>`;
  $("reconocidas").innerHTML = html;
}

/** Arma la subred: tus proteínas, las que unen grupos separados y las sugeridas. */
function conectar(semillas, f) {
  const { inicio, vecino, arista, grado } = f;
  const esSemilla = new Set(semillas);
  const miembros = new Set(semillas);
  const rol = new Map(semillas.map(i => [i, "propia"]));
  const padre = new Map(semillas.map(i => [i, i]));
  const raiz = i => { while (padre.get(i) !== i) { padre.set(i, padre.get(padre.get(i))); i = padre.get(i); } return i; };
  const unir = (a, b) => { a = raiz(a); b = raiz(b); if (a !== b) padre.set(a, b); };

  // Interacciones directas entre tus proteínas.
  let directas = 0;
  for (const u of semillas) {
    for (let k = inicio[u]; k < inicio[u + 1]; k++) {
      const v = vecino[k];
      if (esSemilla.has(v)) { unir(u, v); if (u < v) directas++; }
    }
  }
  const gruposIniciales = new Set(semillas.map(raiz)).size;

  // Interacciones esperadas al azar entre tus proteínas, según sus grados (modelo de configuración).
  let sumaGrados = 0, sumaCuad = 0;
  for (const u of semillas) { sumaGrados += grado[u]; sumaCuad += grado[u] ** 2; }
  const esperadas = Math.max(0, (sumaGrados ** 2 - sumaCuad) / (4 * Math.max(1, f.m)));
  const pRed = poisson(directas, esperadas);

  // Conectoras: proteínas que tocan dos o más grupos separados; se elige la que une más grupos
  // y, a igualdad, la más específica (menos probable al azar dado su grado).
  const conectoras = [];
  if ($("conectoras").checked && semillas.length > 1) {
    for (let paso = 0; paso < 30; paso++) {
      if (new Set([...miembros].map(raiz)).size <= 1) break;
      const toca = new Map();
      for (const u of miembros) {
        const r = raiz(u);
        for (let k = inicio[u]; k < inicio[u + 1]; k++) {
          const x = vecino[k];
          if (miembros.has(x)) continue;
          let s = toca.get(x);
          if (!s) toca.set(x, s = new Set());
          s.add(r);
        }
      }
      let mejor = -1, mejorG = 1, mejorP = 2;
      for (const [x, s] of toca) {
        if (s.size < 2) continue;
        const p = hipergeometrica(s.size, nodos.n, semillas.length, grado[x]);
        if (s.size > mejorG || (s.size === mejorG && p < mejorP)) { mejor = x; mejorG = s.size; mejorP = p; }
      }
      if (mejor < 0) break;
      padre.set(mejor, mejor);
      for (const r of toca.get(mejor)) unir(r, mejor);
      miembros.add(mejor);
      rol.set(mejor, "conectora");
      conectoras.push(mejor);
    }
    // Grupos que siguen separados: camino más corto (hasta 3 pasos) hacia el grupo mayor.
    const tam = new Map();
    for (const u of miembros) tam.set(raiz(u), (tam.get(raiz(u)) || 0) + 1);
    const mayor = [...tam].sort((a, b) => b[1] - a[1])[0]?.[0];
    for (const [r] of tam) {
      if (r === mayor || conectoras.length >= 40) continue;
      const origen = [...miembros].filter(u => raiz(u) === r && grado[u] > 0);
      const camino = caminoCorto(origen, u => raiz(u) === mayor && miembros.has(u), f, 3);
      if (!camino) continue;
      for (const x of camino) {
        if (!miembros.has(x)) { miembros.add(x); padre.set(x, x); rol.set(x, "conectora"); conectoras.push(x); }
      }
      for (const x of camino) unir(x, mayor);
    }
  }

  // Sugeridas: proteínas fuera de tu lista que interactúan con varias de tus proteínas, más de lo
  // esperado por su número de interacciones (prueba hipergeométrica). Con una sola proteína, sus
  // vecinas más confiables.
  const nSug = +$("sugeridas").value;
  const sugeridas = [];
  if (nSug > 0) {
    const cuenta = new Map(), mejorPuntaje = new Map();
    for (const u of semillas) {
      for (let k = inicio[u]; k < inicio[u + 1]; k++) {
        const x = vecino[k];
        if (miembros.has(x)) continue;
        cuenta.set(x, (cuenta.get(x) || 0) + 1);
        mejorPuntaje.set(x, Math.max(mejorPuntaje.get(x) || 0, aristas.w[arista[k]]));
      }
    }
    const minimo = semillas.length === 1 ? 1 : 2;
    const candidatos = [...cuenta].filter(([, c]) => c >= minimo).map(([x, c]) => ({
      x, c, p: hipergeometrica(c, nodos.n, semillas.length, grado[x]), w: mejorPuntaje.get(x),
    }));
    candidatos.sort((a, b) => semillas.length === 1 ? b.w - a.w || a.x - b.x : a.p - b.p || b.c - a.c);
    for (const c of candidatos.slice(0, nSug)) {
      miembros.add(c.x); rol.set(c.x, "sugerida");
      sugeridas.push(c);
    }
  }

  // Interacciones entre todas las proteínas mostradas.
  const lista = [...miembros];
  const pos = new Map(lista.map((u, i) => [u, i]));
  const enlaces = [];
  for (const u of lista) {
    for (let k = inicio[u]; k < inicio[u + 1]; k++) {
      const v = vecino[k];
      if (u < v && pos.has(v)) enlaces.push({ e: arista[k], a: pos.get(u), b: pos.get(v) });
    }
  }
  const gradoLocal = new Uint32Array(lista.length);
  for (const l of enlaces) { gradoLocal[l.a]++; gradoLocal[l.b]++; }
  const sueltas = semillas.filter(u => gradoLocal[pos.get(u)] === 0);
  const gruposFinales = new Set(semillas.filter(u => gradoLocal[pos.get(u)] > 0).map(raiz)).size;

  return {
    semillas, lista, pos, rol, enlaces, gradoLocal, conectoras, sugeridas, sueltas,
    directas, esperadas, pRed, gruposIniciales, gruposFinales,
    intermediacion: intermediacion(lista.length, enlaces),
    umbral: +$("confianza").value, clases: clasesElegidas(),
  };
}

/** BFS desde varios orígenes hasta el primer nodo que cumpla `meta`; devuelve los intermedios. */
function caminoCorto(origenes, meta, f, maxPasos) {
  const padre = new Map(origenes.map(u => [u, -1]));
  let frente = origenes;
  for (let paso = 0; paso < maxPasos && frente.length; paso++) {
    const siguiente = [];
    for (const u of frente) {
      for (let k = f.inicio[u]; k < f.inicio[u + 1]; k++) {
        const v = f.vecino[k];
        if (padre.has(v)) continue;
        padre.set(v, u);
        if (meta(v)) {
          const camino = [];
          for (let x = u; padre.get(x) !== -1; x = padre.get(x)) camino.push(x);
          return camino;
        }
        siguiente.push(v);
      }
      if (siguiente.length > 200000) return null;
    }
    frente = siguiente;
  }
  return null;
}

/** Intermediación (Brandes, sin pesos) dentro de la red mostrada, normalizada a 0-1. */
function intermediacion(n, enlaces) {
  const ady = Array.from({ length: n }, () => []);
  for (const { a, b } of enlaces) { ady[a].push(b); ady[b].push(a); }
  const cb = new Float64Array(n);
  for (let s = 0; s < n; s++) {
    const pila = [], pred = Array.from({ length: n }, () => []);
    const sigma = new Float64Array(n), dist = new Int32Array(n).fill(-1), delta = new Float64Array(n);
    sigma[s] = 1; dist[s] = 0;
    const cola = [s];
    for (let q = 0; q < cola.length; q++) {
      const v = cola[q];
      pila.push(v);
      for (const w of ady[v]) {
        if (dist[w] < 0) { dist[w] = dist[v] + 1; cola.push(w); }
        if (dist[w] === dist[v] + 1) { sigma[w] += sigma[v]; pred[w].push(v); }
      }
    }
    while (pila.length) {
      const w = pila.pop();
      for (const v of pred[w]) delta[v] += sigma[v] / sigma[w] * (1 + delta[w]);
      if (w !== s) cb[w] += delta[w];
    }
  }
  const norma = n > 2 ? (n - 1) * (n - 2) : 1;
  return Array.from(cb, x => x / norma);
}

// ------------------------------------------------------------------ evidencia de una arista

function clasesDe(e) {
  if (!ev) return [];
  return [1, 2, 4, 8].filter(b => ev.clases[e] & b);
}
function claseDominante(e) {
  const c = clasesDe(e);
  return c.length ? c[0] : 0;
}
function fuentesDe(e) {
  if (!ev) return ["STRING"];
  return [1, 2, 4, 8, 16].filter(b => ev.fuentes[e] & b).map(b => FUENTE[b]);
}
function regulacion(e) {
  if (!ev) return null;
  const s = ev.signo[e];
  if (!(s & 3)) return null;
  const a = nodos.nombre[aristas.o[e]], b = nodos.nombre[aristas.d[e]];
  const efecto = s & 4 && s & 8 ? "regula" : s & 4 ? "activa" : s & 8 ? "inhibe" : "regula";
  if ((s & 3) === 3) return { texto: `${a} ↔ ${b} (${efecto})`, desde: null, efecto };
  return (s & 1) ? { texto: `${a} ${efecto} a ${b}`, desde: aristas.o[e], efecto }
    : { texto: `${b} ${efecto} a ${a}`, desde: aristas.d[e], efecto };
}
function etiquetasEvidencia(e) {
  if (!ev) return `<span class="etiqueta">STRING combinado</span>`;
  let html = clasesDe(e).map(b => `<span class="etiqueta ${CSS_CLASE[b]}">${NOMBRE_CLASE[b]}</span>`).join("");
  if (ev.fuentes[e] & BAJA_ESCALA) html += `<span class="etiqueta fisica" title="Al menos un experimento de baja escala en BioGRID">baja escala</span>`;
  return html;
}
function nivel(w) {
  for (const [u, t] of NIVELES) if (w >= u) return t;
  return "baja";
}

// ------------------------------------------------------------------ resumen

function mostrarResumen() {
  const a = analisis;
  const n = a.semillas.length;
  const ratio = a.esperadas > 0 ? a.directas / a.esperadas : 0;
  let frase;
  if (n === 1) {
    frase = `<b>${esc(nodos.nombre[a.semillas[0]])}</b> tiene <b>${fmt(filtroCache.grado[a.semillas[0]])}</b> interacciones con los filtros elegidos. Se muestran sus ${a.sugeridas.length} vecinas más confiables.`;
  } else {
    frase = `Tus ${n} proteínas tienen <b>${fmt(a.directas)}</b> interacciones entre sí; al azar se esperarían ${a.esperadas.toFixed(1)}` +
      ` (p = ${fmtP(a.pRed)}). `;
    frase += a.pRed < 0.05 && a.directas > 0
      ? `Están <b>${ratio >= 1.5 ? ratio.toFixed(1) + " veces" : "significativamente"} más conectadas</b> de lo esperado: probablemente participan en un mismo mecanismo.`
      : "No están más conectadas de lo esperado al azar; quizás pertenecen a procesos distintos.";
  }
  const tarjetas = [
    [n, "tus proteínas"],
    [a.directas, "interacciones entre ellas"],
    [a.conectoras.length, "conectoras añadidas"],
    [a.sugeridas.length, "sugeridas"],
    [a.gruposFinales || 0, a.gruposFinales === 1 ? "grupo conectado" : "grupos conectados"],
  ];
  if (a.sueltas.length) tarjetas.push([a.sueltas.length, "sin interacciones"]);
  const filtroTxt = `Confianza ≥ ${a.umbral}` + (ev ? ` · evidencia: ${[1, 2, 4, 8].filter(b => a.clases & b).map(b => NOMBRE_CLASE[b]).join(", ")}` : "");
  $("resumen").innerHTML = `<div class="frase">${frase}</div>
    <div class="tarjetas">${tarjetas.map(([v, t]) => `<div class="tarjeta"><b>${fmt(v)}</b><span>${t}</span></div>`).join("")}</div>
    <div id="resumenVias" class="ayuda">${filtroTxt}${a.sueltas.length ? ` · sin interacciones con estos filtros: ${a.sueltas.slice(0, 10).map(i => esc(nodos.nombre[i])).join(", ")}${a.sueltas.length > 10 ? "…" : ""}` : ""}</div>
    <div id="resumenMecanismo" class="ayuda"></div>`;
  $("nInter").textContent = fmt(a.enlaces.length);
  mostrarMecanismo();
  if (farmacos) mostrarDianas();
}

// ------------------------------------------------------------------ dibujo de la red

function distribuir(semilla = 1, previas = null) {
  const a = analisis;
  let azar = semilla * 9301 + 49297;
  const rnd = () => (azar = (azar * 9301 + 49297) % 233280) / 233280;
  const sim = a.lista.map((_, i) => previas?.[i] ? { ...previas[i] } : { x: (rnd() - 0.5) * 400, y: (rnd() - 0.5) * 400 });
  const links = a.enlaces.map(l => ({ source: l.a, target: l.b, w: aristas.w[l.e] }));
  const n = a.lista.length;
  const simulacion = forceSimulation(sim)
    .force("link", forceLink(links).distance(l => 70 + (1000 - l.w) / 8).strength(0.12))
    .force("carga", forceManyBody().strength(n > 150 ? -260 : -650).distanceMax(900))
    .force("centro", forceCenter(0, 0))
    .force("choque", forceCollide(30).strength(0.9))
    .stop();
  if (previas) {
    // Los nodos nuevos arrancan junto a un vecino ya ubicado y la red solo se reacomoda un poco.
    a.lista.forEach((_, i) => {
      if (previas[i]) return;
      const l = a.enlaces.find(l => (l.a === i && previas[l.b]) || (l.b === i && previas[l.a]));
      if (l) { const r = previas[l.a === i ? l.b : l.a]; sim[i].x = r.x + 30 * (rnd() - 0.5); sim[i].y = r.y + 30 * (rnd() - 0.5); }
    });
    simulacion.alpha(0.3);
  }
  const pasos = previas ? 120 : Math.min(400, Math.max(150, Math.round(30000 / Math.max(1, n))));
  for (let i = 0; i < pasos; i++) simulacion.tick();
  // Proteínas sueltas en una fila abajo, para que no se pierdan.
  const conectadas = sim.filter((_, i) => a.gradoLocal[i] > 0);
  const maxY = conectadas.length ? Math.max(...conectadas.map(p => p.y)) : 0;
  const minX = conectadas.length ? Math.min(...conectadas.map(p => p.x)) : 0;
  let k = 0;
  sim.forEach((p, i) => {
    if (a.gradoLocal[i] === 0 && !previas?.[i]) { p.x = minX + (k % 10) * 60; p.y = maxY + 60 + Math.floor(k / 10) * 36; k++; }
  });
  posiciones = sim.map(p => ({ x: p.x, y: p.y }));
  if (!previas) ajustarVista();
}

function ajustarVista() {
  const svg = $("figura");
  const w = svg.clientWidth || 800, h = svg.clientHeight || 520;
  const xs = posiciones.map(p => p.x), ys = posiciones.map(p => p.y);
  const x0 = Math.min(...xs) - 40, x1 = Math.max(...xs) + 60, y0 = Math.min(...ys) - 30, y1 = Math.max(...ys) + 30;
  const leyenda = (3 + (ev ? 4 : 0)) * 16 + 30;
  const k = Math.min(1.3, Math.min(w / (x1 - x0), (h - leyenda) / (y1 - y0)));
  vista = { k, x: w / 2 - k * (x0 + x1) / 2, y: (h - leyenda) / 2 - k * (y0 + y1) / 2 };
}

function colores() {
  return {
    propia: css("--propia"), conectora: css("--conectora"), sugerida: css("--sugerida"),
    fisica: css("--fisica"), base: css("--base"), texto: css("--texto-ev"), prediccion: css("--prediccion"),
    farmaco: css("--farmaco"), gris: "#b8bfca", textoFig: css("--texto"), fondo: css("--lienzo"), borde: css("--borde"),
  };
}

function estiloArista(e, c) {
  const clase = claseDominante(e);
  const color = !ev ? c.prediccion : clase === 1 ? c.fisica : clase === 2 ? c.base : clase === 4 ? c.texto : c.prediccion;
  const guiones = clase === 2 ? "6 4" : clase === 4 ? "2 3" : clase === 8 ? "1 3" : "";
  const ancho = 0.7 + 2.6 * Math.max(0, (aristas.w[e] - 400) / 600);
  return { color, guiones, ancho };
}

function colorNodo(i, c) {
  const u = analisis.lista[i];
  const modo = $("colorPor").value;
  if (modo === "farmacos") {
    const f = farmacos?.[simbolo(nodos.nombre[u])];
    return f && f.farmacos.some(x => x.aprobado && x.directo) ? c.farmaco : c.gris;
  }
  if (modo === "via") {
    if (!viaSeleccionada) return c[analisis.rol.get(u)];
    return viaSeleccionada.genes.has(u) ? c.propia : c.gris;
  }
  return c[analisis.rol.get(u)];
}

/** Marcado SVG de la red (aristas, nodos, etiquetas y leyenda). Lo usa la pantalla y la exportación. */
function marcadoRed(c, exportar = false) {
  const a = analisis;
  const P = posiciones;
  let lineas = "", circulos = "", textos = "";
  a.invertida = new Uint8Array(a.enlaces.length);
  a.enlaces.forEach((l, k) => {
    const { color, guiones, ancho } = estiloArista(l.e, c);
    const reg = regulacion(l.e);
    let x1 = P[l.a].x, y1 = P[l.a].y, x2 = P[l.b].x, y2 = P[l.b].y;
    let marca = "";
    if (reg && reg.desde !== null) {
      if (a.lista[l.b] === reg.desde) { [x1, y1, x2, y2] = [x2, y2, x1, y1]; a.invertida[k] = 1; }
      marca = reg.efecto === "inhibe" ? "url(#inhibe)" : "url(#activa)";
    }
    lineas += `<line class="arista" data-k="${k}" x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${color}" stroke-width="${ancho.toFixed(2)}"${guiones ? ` stroke-dasharray="${guiones}"` : ""}${marca ? ` marker-end="${marca}"` : ""} stroke-opacity="${a.enlaces.length > 150 ? 0.45 : 0.75}"/>`;
  });
  a.lista.forEach((u, i) => {
    const r = radio(i);
    const propia = a.rol.get(u) === "propia";
    circulos += `<circle class="nodo" data-i="${i}" cx="${P[i].x.toFixed(1)}" cy="${P[i].y.toFixed(1)}" r="${r.toFixed(1)}" fill="${colorNodo(i, c)}" stroke="${propia ? c.textoFig : c.fondo}" stroke-width="${propia ? 1.6 : 1.2}"/>`;
    textos += `<text data-i="${i}" x="${(P[i].x + r + 3).toFixed(1)}" y="${(P[i].y + 4).toFixed(1)}"${exportar ? ` font-family="Helvetica, Arial, sans-serif" font-size="11" font-weight="600" fill="${c.textoFig}" stroke="${c.fondo}" stroke-width="3" paint-order="stroke"` : ""}>${esc(nodos.nombre[u])}</text>`;
  });
  const defs = `<defs>
    <marker id="activa" viewBox="0 0 10 10" refX="16" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse" markerUnits="userSpaceOnUse"><path d="M0,0 L10,5 L0,10 z" fill="${c.base}"/></marker>
    <marker id="inhibe" viewBox="0 0 10 10" refX="14" refY="5" markerWidth="8" markerHeight="8" orient="auto" markerUnits="userSpaceOnUse"><path d="M4,0 L4,10" stroke="${c.texto}" stroke-width="3"/></marker>
  </defs>`;
  return { defs, lineas, circulos, textos };
}

function radio(i) {
  const base = analisis.rol.get(analisis.lista[i]) === "propia" ? 7 : 5.5;
  return base + Math.min(7, 1.1 * Math.sqrt(analisis.gradoLocal[i]));
}

function marcadoLeyenda(c, x, y) {
  const filas = [];
  const modo = $("colorPor").value;
  if (modo === "farmacos") {
    filas.push(["c", c.farmaco, "Diana de fármacos aprobados"], ["c", c.gris, "Sin fármacos aprobados que actúen sobre ella"]);
  } else if (modo === "via" && viaSeleccionada) {
    filas.push(["c", c.propia, viaSeleccionada.nombre.slice(0, 48)], ["c", c.gris, "Fuera de esta vía"]);
  } else {
    for (const [k, r] of Object.entries(ROLES)) if (k === "propia" || analisis.lista.some(u => analisis.rol.get(u) === k)) filas.push(["c", c[k], r.nombre]);
  }
  if (ev) {
    filas.push(["l", c.fisica, "Física comprobada", ""], ["l", c.base, "Base de datos curada", "6 4"],
      ["l", c.texto, "Textmining", "2 3"], ["l", c.prediccion, "Predicción", "1 3"]);
  }
  let s = `<g class="leyenda-svg" transform="translate(${x},${y})" font-family="Helvetica, Arial, sans-serif" font-size="11" fill="${c.textoFig}">`;
  s += `<rect x="-8" y="-14" width="250" height="${filas.length * 16 + 12}" rx="6" fill="${c.fondo}" fill-opacity="0.92" stroke="${c.borde}"/>`;
  filas.forEach(([t, color, texto, guion], k) => {
    const yy = k * 16;
    s += t === "c" ? `<circle cx="6" cy="${yy - 4}" r="5" fill="${color}"/>`
      : `<line x1="0" x2="22" y1="${yy - 4}" y2="${yy - 4}" stroke="${color}" stroke-width="2.5"${guion ? ` stroke-dasharray="${guion}"` : ""}/>`;
    s += `<text x="28" y="${yy}" style="stroke:none;font-weight:400">${esc(texto)}</text>`;
  });
  return s + "</g>";
}

function dibujarRed() {
  const svg = $("figura");
  const c = colores();
  const { defs, lineas, circulos, textos } = marcadoRed(c);
  const alto = svg.clientHeight || 520;
  const nFilas = 3 + (ev ? 4 : 0);
  svg.innerHTML = `${defs}<g id="vista" transform="translate(${vista.x},${vista.y}) scale(${vista.k})">
    <g id="capaAristas">${lineas}</g><g id="capaNodos">${circulos}</g><g id="capaTextos">${textos}</g></g>
    ${marcadoLeyenda(c, 18, alto - nFilas * 16 - 6)}`;
  $("viaActiva").textContent = viaSeleccionada && $("colorPor").value === "via" ? `Resaltando: ${viaSeleccionada.nombre}` : "";
}

function moverVista() {
  const g = $("vista");
  if (g) g.setAttribute("transform", `translate(${vista.x},${vista.y}) scale(${vista.k})`);
}

function moverNodo(i) {
  const svg = $("figura");
  const p = posiciones[i], r = radio(i);
  const circ = svg.querySelector(`circle[data-i="${i}"]`);
  circ.setAttribute("cx", p.x); circ.setAttribute("cy", p.y);
  const t = svg.querySelector(`text[data-i="${i}"]`);
  t.setAttribute("x", p.x + r + 3); t.setAttribute("y", p.y + 4);
  analisis.enlaces.forEach((l, k) => {
    if (l.a !== i && l.b !== i) return;
    const linea = svg.querySelector(`line[data-k="${k}"]`);
    const [o, d] = analisis.invertida?.[k] ? [l.b, l.a] : [l.a, l.b];
    linea.setAttribute("x1", posiciones[o].x); linea.setAttribute("y1", posiciones[o].y);
    linea.setAttribute("x2", posiciones[d].x); linea.setAttribute("y2", posiciones[d].y);
  });
}

function resaltar(i) {
  const svg = $("figura");
  if (i === null) {
    svg.querySelectorAll(".tenue").forEach(e => e.classList.remove("tenue"));
    return;
  }
  const vecinos = new Set([i]);
  analisis.enlaces.forEach(l => { if (l.a === i) vecinos.add(l.b); if (l.b === i) vecinos.add(l.a); });
  svg.querySelectorAll("circle.nodo, #capaTextos text").forEach(e => e.classList.toggle("tenue", !vecinos.has(+e.dataset.i)));
  svg.querySelectorAll("line.arista").forEach(e => {
    const l = analisis.enlaces[+e.dataset.k];
    e.classList.toggle("tenue", l.a !== i && l.b !== i);
  });
}

// Interacción con la figura: arrastrar el fondo mueve la vista, arrastrar un nodo lo mueve,
// la rueda acerca y un clic abre la ficha.
(() => {
  const svg = $("figura");
  let gesto = null;
  const punto = e => {
    const r = svg.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  };
  svg.addEventListener("pointerdown", e => {
    if (!analisis) return;
    const [x, y] = punto(e);
    const nodo = e.target.closest("circle.nodo");
    gesto = { x, y, nodo: nodo ? +nodo.dataset.i : null, arista: e.target.closest("line.arista"), movido: false };
    svg.setPointerCapture(e.pointerId);
    svg.classList.add("arrastrando");
  });
  svg.addEventListener("pointermove", e => {
    if (!gesto) {
      const nodo = e.target.closest?.("circle.nodo");
      if (analisis && !$("ficha").dataset.fija) resaltar(nodo ? +nodo.dataset.i : null);
      return;
    }
    const [x, y] = punto(e);
    const dx = x - gesto.x, dy = y - gesto.y;
    if (Math.abs(dx) + Math.abs(dy) > 3) gesto.movido = true;
    if (!gesto.movido) return;
    if (gesto.nodo !== null) {
      posiciones[gesto.nodo].x += dx / vista.k;
      posiciones[gesto.nodo].y += dy / vista.k;
      moverNodo(gesto.nodo);
    } else {
      vista.x += dx; vista.y += dy;
      moverVista();
    }
    gesto.x = x; gesto.y = y;
  });
  svg.addEventListener("pointerup", () => {
    svg.classList.remove("arrastrando");
    if (gesto && !gesto.movido) {
      if (gesto.nodo !== null) fichaProteina(analisis.lista[gesto.nodo]);
      else if (gesto.arista) fichaInteraccion(analisis.enlaces[+gesto.arista.dataset.k].e);
      else cerrarFicha();
    }
    gesto = null;
  });
  svg.addEventListener("wheel", e => {
    if (!analisis) return;
    e.preventDefault();
    const [x, y] = punto(e);
    const f = e.deltaY < 0 ? 1.15 : 1 / 1.15;
    const k = Math.min(8, Math.max(0.15, vista.k * f));
    vista.x = x - (x - vista.x) * k / vista.k;
    vista.y = y - (y - vista.y) * k / vista.k;
    vista.k = k;
    moverVista();
  }, { passive: false });
})();

// ------------------------------------------------------------------ fichas

function cerrarFicha() {
  $("ficha").hidden = true;
  delete $("ficha").dataset.fija;
  resaltar(null);
}

function abrirFicha(html, nodo = null) {
  const f = $("ficha");
  f.innerHTML = `<button class="cerrar" title="Cerrar">×</button>` + html;
  f.hidden = false;
  f.dataset.fija = "1";
  f.querySelector(".cerrar").onclick = cerrarFicha;
  if (nodo !== null && analisis.pos.has(nodo)) resaltar(analisis.pos.get(nodo));
}

async function fichaProteina(u) {
  const nombre = nodos.nombre[u], sim = simbolo(nombre);
  const rol = analisis.rol.get(u);
  const i = analisis.pos.get(u);
  const f = farmacos?.[sim];
  const aprobados = f ? f.farmacos.filter(x => x.aprobado) : [];
  const sug = analisis.sugeridas.find(s => s.x === u);
  const enlaces = [
    nodos.uniprot[u] && `<a href="https://www.uniprot.org/uniprotkb/${nodos.uniprot[u]}" target="_blank" rel="noopener">UniProt</a>`,
    `<a href="https://www.genecards.org/cgi-bin/carddisp.pl?gene=${encodeURIComponent(sim)}" target="_blank" rel="noopener">GeneCards</a>`,
    `<a href="https://string-db.org/cgi/network?identifiers=${encodeURIComponent(sim)}&species=9606" target="_blank" rel="noopener">STRING</a>`,
    `<a href="https://thebiogrid.org/search.php?search=${encodeURIComponent(sim)}&organism=9606" target="_blank" rel="noopener">BioGRID</a>`,
    `<a href="https://dgidb.org/results?searchType=gene&searchTerms=${encodeURIComponent(sim)}" target="_blank" rel="noopener">DGIdb</a>`,
  ].filter(Boolean).join("");
  const html = () => `<h3>${esc(nombre)} <span class="etiqueta ${rol}">${ROLES[rol].nombre.split(" (")[0].replace("Tus proteínas", "tuya")}</span></h3>
    <div class="ayuda">${esc(nodos.proteina[u])}</div>
    <div class="enlaces">${enlaces}</div>
    <p class="ayuda" id="fichaFuncion">${funcionTexto ?? "Cargando función…"}</p>
    <dl>
      <dt>En esta red</dt><dd>${fmt(analisis.gradoLocal[i])} interacciones</dd>
      <dt>En el proteoma</dt><dd>${fmt(filtroCache.grado[u])} con estos filtros (${fmt(nodos.grado[u])} en total)</dd>
      <dt>Importancia global</dt><dd>${pagerankPct ? `percentil ${Math.round(pagerankPct[u])} de PageRank` : "—"}</dd>
      ${sug ? `<dt>Por qué aparece</dt><dd>Interactúa con ${sug.c} de tus proteínas (p = ${fmtP(sug.p)})</dd>` : ""}
      ${f?.categorias?.length ? `<dt>Categorías</dt><dd>${categoriasHtml(f.categorias)}</dd>` : ""}
      <dt>Fármacos aprobados</dt><dd>${farmacos ? (aprobados.length ? `${aprobados.filter(x => x.directo).length} actúan sobre ella, ${aprobados.filter(x => !x.directo).length} asociados. ` + aprobados.slice(0, 8).map(x => esc(x.farmaco.toLowerCase()) + (x.directo ? ` <span class="ayuda">(${esc(x.tipos.join(", "))})</span>` : "")).join(", ") + (aprobados.length > 8 ? ` y ${aprobados.length - 8} más` : "") : "ninguno conocido") : "consultando…"}</dd>
    </dl>
    <div class="ruta"><input id="rutaHacia" list="sugerenciasRuta" placeholder="Ruta más confiable hacia…" autocomplete="off"><button class="sec" id="btnRuta">Buscar</button></div>
    <datalist id="sugerenciasRuta">${analisis.semillas.filter(x => x !== u).map(x => `<option value="${esc(nodos.nombre[x])}">`).join("")}</datalist>
    <p class="ayuda" id="rutaRes"></p>`;
  let funcionTexto = null;
  abrirFicha(html(), u);
  $("btnRuta").onclick = () => rutaEntre(u, $("rutaHacia").value);
  $("rutaHacia").onkeydown = e => { if (e.key === "Enter") rutaEntre(u, $("rutaHacia").value); };
  const mapa = await cargarFunciones();
  funcionTexto = esc(mapa.get(nombre) || "Sin descripción.");
  if ($("fichaFuncion")) $("fichaFuncion").innerHTML = funcionTexto;
}

/** Busca la ruta más confiable entre dos proteínas y la añade a la red. */
function rutaEntre(u, texto) {
  const { ids } = reconocer(texto);
  const out = $("rutaRes");
  if (!ids.length) { out.textContent = "No reconozco esa proteína."; return; }
  const v = ids[0];
  if (v === u) { out.textContent = "Es la misma proteína."; return; }
  const ruta = rutaConfiable(filtroCache, u, v);
  if (!ruta.length) { out.textContent = "No hay camino con estos filtros."; return; }
  const nuevas = ruta.filter(x => !analisis.rol.has(x));
  for (const x of nuevas) {
    agregarNodo(analisis, x, "conectora");
  }
  if (nuevas.length) distribuir(1, posiciones);
  mostrarResumen(); dibujarRed(); mostrarInteracciones(); mostrarProteinas();
  const pasos = ruta.length - 1;
  const minimo = Math.min(...ruta.slice(1).map((x, k) => puntajeEntre(filtroCache, ruta[k], x)));
  fichaProteina(u).then(() => {
    $("rutaRes").innerHTML = `Ruta de ${pasos} paso${pasos === 1 ? "" : "s"}: ${ruta.map(x => `<b>${esc(nodos.nombre[x])}</b>`).join(" → ")}. Confianza mínima en el camino: ${minimo}.`;
    resaltarRuta(ruta);
  });
}

function agregarNodo(a, x, rol) {
  const i = a.lista.length;
  a.lista.push(x); a.pos.set(x, i); a.rol.set(x, rol);
  if (rol === "conectora") a.conectoras.push(x);
  const g = Array.from(a.gradoLocal); g.push(0);
  const f = filtroCache;
  for (let k = f.inicio[x]; k < f.inicio[x + 1]; k++) {
    const v = f.vecino[k];
    if (a.pos.has(v) && v !== x) { a.enlaces.push({ e: f.arista[k], a: a.pos.get(v), b: i }); g[i]++; g[a.pos.get(v)]++; }
  }
  a.gradoLocal = Uint32Array.from(g);
  a.intermediacion = intermediacion(a.lista.length, a.enlaces);
}

function resaltarRuta(ruta) {
  const svg = $("figura");
  const enRuta = new Set(ruta.map(x => analisis.pos.get(x)));
  const pares = new Set();
  for (let k = 0; k + 1 < ruta.length; k++) {
    const a = analisis.pos.get(ruta[k]), b = analisis.pos.get(ruta[k + 1]);
    pares.add(`${Math.min(a, b)}-${Math.max(a, b)}`);
  }
  svg.querySelectorAll("circle.nodo, #capaTextos text").forEach(e => e.classList.toggle("tenue", !enRuta.has(+e.dataset.i)));
  svg.querySelectorAll("line.arista").forEach(e => {
    const l = analisis.enlaces[+e.dataset.k];
    e.classList.toggle("tenue", !pares.has(`${Math.min(l.a, l.b)}-${Math.max(l.a, l.b)}`));
  });
}

function fichaInteraccion(e) {
  const a = nodos.nombre[aristas.o[e]], b = nodos.nombre[aristas.d[e]];
  const w = aristas.w[e];
  const reg = regulacion(e);
  const detalle = ev ? `
      <dt>Evidencia</dt><dd>${etiquetasEvidencia(e)}</dd>
      <dt>Fuentes</dt><dd>${fuentesDe(e).join(", ")}</dd>
      <dt>Canales de STRING</dt><dd>experimental ${ev.exp[e] * 4} · bases de datos ${ev.db[e] * 4} · textmining ${ev.txt[e] * 4}</dd>
      ${ev.pubs[e] ? `<dt>Publicaciones</dt><dd>${ev.pubs[e] >= 255 ? "255 o más" : ev.pubs[e]}</dd>` : ""}
      ${reg ? `<dt>Regulación</dt><dd>${esc(reg.texto)} (OmniPath)</dd>` : ""}` : `<dt>Fuente</dt><dd>STRING (puntaje combinado)</dd>`;
  const pa = encodeURIComponent(simbolo(a)), pb = encodeURIComponent(simbolo(b));
  abrirFicha(`<h3>${esc(a)} — ${esc(b)}</h3>
    <dl><dt>Confianza</dt><dd><b>${w}</b> / 1000 (${nivel(w)})</dd>${detalle}</dl>
    <div class="enlaces">
      <a href="https://string-db.org/cgi/network?identifiers=${pa}%0d${pb}&species=9606" target="_blank" rel="noopener">Ver en STRING</a>
      <a href="https://thebiogrid.org/search.php?search=${pa}&organism=9606" target="_blank" rel="noopener">BioGRID de ${esc(simbolo(a))}</a>
      <a href="https://pubmed.ncbi.nlm.nih.gov/?term=${pa}+AND+${pb}+AND+interaction" target="_blank" rel="noopener">Buscar en PubMed</a>
    </div>`);
  const ia = analisis.pos.get(aristas.o[e]), ib = analisis.pos.get(aristas.d[e]);
  const svg = $("figura");
  svg.querySelectorAll("circle.nodo, #capaTextos text").forEach(x => x.classList.toggle("tenue", +x.dataset.i !== ia && +x.dataset.i !== ib));
  svg.querySelectorAll("line.arista").forEach(x => x.classList.toggle("tenue", analisis.enlaces[+x.dataset.k].e !== e));
}

function categoriasHtml(cats) {
  return cats.map(c => `<span class="etiqueta ${CATEGORIAS_CANCER.has(c) ? "cancer" : ""}">${esc(CATEGORIAS[c] || c.toLowerCase())}</span>`).join("");
}

// ------------------------------------------------------------------ tablas

function tabla(contenedor, columnas, filas, { clave, alClic } = {}) {
  const o = orden[clave] || { col: null, asc: true };
  if (o.col !== null) {
    const c = columnas[o.col];
    filas = [...filas].sort((x, y) => {
      const a = c.ordenar(x), b = c.ordenar(y);
      return (a < b ? -1 : a > b ? 1 : 0) * (o.asc ? 1 : -1);
    });
  }
  const cab = columnas.map((c, k) => `<th data-k="${k}" title="${esc(c.ayuda || "Ordenar")}">${c.titulo}${o.col === k ? (o.asc ? " ▲" : " ▼") : ""}</th>`).join("");
  const cuerpo = filas.map((f, k) => `<tr data-k="${k}" class="${alClic ? "clic" : ""}">${columnas.map(c => `<td class="${c.num ? "cifra" : ""}">${c.html(f)}</td>`).join("")}</tr>`).join("");
  contenedor.innerHTML = filas.length ? `<table><thead><tr>${cab}</tr></thead><tbody>${cuerpo}</tbody></table>` : `<p class="vacio">Sin resultados.</p>`;
  contenedor.querySelectorAll("th").forEach(th => th.onclick = () => {
    const k = +th.dataset.k;
    orden[clave] = { col: k, asc: o.col === k ? !o.asc : !!columnas[k].asc };
    tabla(contenedor, columnas, filas, { clave, alClic });
  });
  if (alClic) contenedor.querySelectorAll("tbody tr").forEach(tr => tr.onclick = () => alClic(filas[+tr.dataset.k]));
}

function filasInteracciones() {
  return analisis.enlaces.map(l => {
    const e = l.e;
    return {
      e, a: nodos.nombre[analisis.lista[l.a]], b: nodos.nombre[analisis.lista[l.b]], w: aristas.w[e],
      clases: clasesDe(e).map(b => NOMBRE_CLASE[b]), fuentes: fuentesDe(e), reg: regulacion(e),
      exp: ev ? ev.exp[e] * 4 : "", db: ev ? ev.db[e] * 4 : "", txt: ev ? ev.txt[e] * 4 : "", pubs: ev ? ev.pubs[e] : "",
      tipo: analisis.rol.get(analisis.lista[l.a]) === "propia" && analisis.rol.get(analisis.lista[l.b]) === "propia",
    };
  }).sort((x, y) => y.tipo - x.tipo || y.w - x.w);
}

function mostrarInteracciones() {
  const filas = filasInteracciones();
  tabla($("tablaInter"), [
    { titulo: "Proteína A", html: f => `<b>${esc(f.a)}</b>`, ordenar: f => f.a, asc: true },
    { titulo: "Proteína B", html: f => `<b>${esc(f.b)}</b>`, ordenar: f => f.b, asc: true },
    { titulo: "Entre tus proteínas", html: f => f.tipo ? "sí" : "", ordenar: f => f.tipo },
    { titulo: "Confianza", num: true, html: f => `${f.w}`, ordenar: f => f.w },
    { titulo: "Evidencia", html: f => etiquetasEvidencia(f.e), ordenar: f => f.clases.join() },
    { titulo: "Fuentes", html: f => esc(f.fuentes.join(", ")), ordenar: f => f.fuentes.length },
    ...(ev ? [
      { titulo: "Regulación", html: f => f.reg ? esc(f.reg.texto) : "", ordenar: f => f.reg ? f.reg.texto : "" },
      { titulo: "Publicaciones", num: true, html: f => f.pubs || "", ordenar: f => f.pubs, ayuda: "Publicaciones en BioGRID u OmniPath" },
    ] : []),
  ], filas, {
    clave: "inter",
    alClic: f => { activarPestana("red"); fichaInteraccion(f.e); },
  });
}

function filasProteinas() {
  const a = analisis;
  return a.lista.map((u, i) => {
    const f = farmacos?.[simbolo(nodos.nombre[u])];
    const aprobados = f ? f.farmacos.filter(x => x.aprobado) : [];
    return {
      u, nombre: nodos.nombre[u], rol: a.rol.get(u), conexiones: a.gradoLocal[i], inter: a.intermediacion[i],
      pr: pagerankPct ? pagerankPct[u] : 0, grado: filtroCache.grado[u], categorias: f?.categorias || [],
      aprobados, proteina: nodos.proteina[u],
    };
  });
}

function mostrarProteinas() {
  const filas = filasProteinas().sort((x, y) => (x.rol === "propia" ? 0 : 1) - (y.rol === "propia" ? 0 : 1) || y.inter - x.inter || y.conexiones - x.conexiones);
  tabla($("tablaProt"), [
    { titulo: "Proteína", html: f => `<b>${esc(f.nombre)}</b><div class="ayuda">${esc(f.proteina)}</div>`, ordenar: f => f.nombre, asc: true },
    { titulo: "Origen", html: f => `<span class="etiqueta ${f.rol}">${{ propia: "tuya", conectora: "conectora", sugerida: "sugerida" }[f.rol]}</span>`, ordenar: f => f.rol, asc: true },
    { titulo: "Conexiones aquí", num: true, html: f => f.conexiones, ordenar: f => f.conexiones, ayuda: "Interacciones dentro de la red mostrada" },
    { titulo: "Intermediación", num: true, html: f => f.inter.toFixed(2), ordenar: f => f.inter, ayuda: "Qué fracción de los caminos más cortos de esta red pasa por ella: alta = proteína puente" },
    { titulo: "Importancia global", num: true, html: f => `p${Math.round(f.pr)}`, ordenar: f => f.pr, ayuda: "Percentil de PageRank en todo el proteoma: p99 = está entre el 1 % más central" },
    { titulo: "Categorías (DGIdb)", html: f => farmacos ? categoriasHtml(f.categorias) : `<span class="ayuda">…</span>`, ordenar: f => f.categorias.some(c => CATEGORIAS_CANCER.has(c)) * 100 + f.categorias.length },
    { titulo: "Fármacos aprobados", ayuda: "Que actúan sobre la proteína (inhibidor, agonista…) / total vinculados en DGIdb", html: f => farmacos ? (f.aprobados.length ? `<b>${f.aprobados.filter(x => x.directo).length}</b> / ${f.aprobados.length} · ${f.aprobados.slice(0, 4).map(x => esc(x.farmaco.toLowerCase())).join(", ")}${f.aprobados.length > 4 ? "…" : ""}` : "") : `<span class="ayuda">…</span>`, ordenar: f => f.aprobados.filter(x => x.directo).length * 1000 + f.aprobados.length },
  ], filas, { clave: "prot", alClic: f => { activarPestana("red"); fichaProteina(f.u); } });
}

// ------------------------------------------------------------------ vías (g:Profiler)

async function pedirVias() {
  const a = analisis;
  const usar = $("enrAmpliada").checked ? a.lista : a.semillas;
  const caja = $("tablaVias");
  $("nVias").textContent = "";
  if (usar.length < 2) {
    caja.innerHTML = `<p class="vacio">El análisis de vías necesita al menos 2 proteínas.</p>`;
    return;
  }
  caja.innerHTML = `<p class="cargando">Buscando vías y funciones compartidas en g:Profiler…</p>`;
  const deId = new Map();
  const genes = usar.map(u => {
    const id = nodos.ensembl[u] || simbolo(nodos.nombre[u]);
    deId.set(id, u);
    return id;
  });
  const actual = analisis;
  try {
    const r = await fetch("api/enriquecer", { method: "POST", headers: { "content-type": "application/json" }, body: JSON.stringify({ genes }) });
    const datos = await r.json();
    if (actual !== analisis && actual.semillas !== analisis.semillas) return;
    if (!r.ok || datos.error) throw new Error(datos.error || `error ${r.status}`);
    enriquecimiento = datos.terminos.map(t => ({ ...t, genesIdx: t.genes.map(g => deId.get(g)).filter(x => x !== undefined) }))
      .sort((x, y) => x.p - y.p);
    mostrarVias();
    mostrarMecanismo();
  } catch (e) {
    caja.innerHTML = `<p class="vacio">No se pudo consultar g:Profiler (${esc(e.message)}). Inténtalo de nuevo en unos minutos.</p>`;
  }
}

function enlaceTermino(t) {
  const id = encodeURIComponent(t.id);
  if (t.fuente.startsWith("GO:")) return `https://www.ebi.ac.uk/QuickGO/term/${id}`;
  if (t.fuente === "REAC") return `https://reactome.org/content/detail/${encodeURIComponent(t.id.replace("REAC:", ""))}`;
  if (t.fuente === "KEGG") return `https://www.kegg.jp/pathway/hsa${encodeURIComponent(t.id.replace("KEGG:", ""))}`;
  if (t.fuente === "WP") return `https://www.wikipathways.org/pathways/${encodeURIComponent(t.id.replace("WP:", ""))}.html`;
  return "#";
}

function mostrarVias() {
  const grupo = GRUPOS_VIA.find(g => g[0] === grupoVia);
  const filas = (enriquecimiento || []).filter(t => !grupo[2] || grupo[2].includes(t.fuente));
  $("nVias").textContent = enriquecimiento ? fmt(enriquecimiento.length) : "";
  $("filtroFuentes").innerHTML = GRUPOS_VIA.map(([k, t, fuentes]) => {
    const n = (enriquecimiento || []).filter(x => !fuentes || fuentes.includes(x.fuente)).length;
    return `<button data-g="${k}" class="${k === grupoVia ? "activo" : ""}">${t} (${n})</button>`;
  }).join("");
  $("filtroFuentes").querySelectorAll("button").forEach(b => b.onclick = () => { grupoVia = b.dataset.g; mostrarVias(); });
  if (!enriquecimiento) return;
  if (!enriquecimiento.length) {
    $("tablaVias").innerHTML = `<p class="vacio">No hay vías ni funciones significativas (p ajustada &lt; 0,05) para esta lista.</p>`;
    return;
  }
  const maxLog = Math.max(...filas.map(t => -Math.log10(Math.max(t.p, 1e-300))), 1);
  tabla($("tablaVias"), [
    { titulo: "Vía o función", html: t => `<a href="${enlaceTermino(t)}" target="_blank" rel="noopener" onclick="event.stopPropagation()">${esc(t.nombre)}</a><div class="ayuda">${esc(t.id)}</div>`, ordenar: t => t.nombre, asc: true },
    { titulo: "Fuente", html: t => esc(FUENTES_VIA[t.fuente] || t.fuente), ordenar: t => t.fuente, asc: true },
    { titulo: "p ajustada", num: true, html: t => fmtP(t.p), ordenar: t => t.p, asc: true, ayuda: "Corregida por pruebas múltiples (g:SCS de g:Profiler)" },
    { titulo: "", html: t => `<div class="barra-p" style="width:${Math.max(4, 120 * -Math.log10(Math.max(t.p, 1e-300)) / maxLog)}px"></div>`, ordenar: t => t.p, asc: true },
    { titulo: "Genes", num: true, html: t => `${t.n} / ${t.tam_termino}`, ordenar: t => t.n, ayuda: "Genes de tu lista en el término / tamaño del término" },
    { titulo: "Cuáles", html: t => esc(t.genesIdx.map(u => nodos.nombre[u]).join(", ")), ordenar: t => t.n },
  ], filas, {
    clave: "vias",
    alClic: t => {
      viaSeleccionada = { nombre: t.nombre, genes: new Set(t.genesIdx) };
      $("colorPor").value = "via";
      activarPestana("red");
      dibujarRed();
    },
  });
}

function mostrarMecanismo() {
  const caja = $("resumenMecanismo");
  if (!caja || !enriquecimiento?.length) return;
  const vias = enriquecimiento.filter(t => ["KEGG", "REAC", "WP"].includes(t.fuente)).slice(0, 3);
  const procesos = enriquecimiento.filter(t => t.fuente === "GO:BP").slice(0, 2);
  const partes = [...vias, ...procesos].map(t => `<b>${esc(t.nombre)}</b> (${t.n} genes, p = ${fmtP(t.p)})`);
  caja.innerHTML = partes.length ? `Lo que más comparten: ${partes.join(" · ")}` : "";
}

// ------------------------------------------------------------------ fármacos (DGIdb)

async function pedirFarmacos() {
  const a = analisis;
  const f = filtroCache;
  // Las proteínas mostradas y, de cada una de las tuyas, sus 10 vecinas más confiables:
  // así aparecen dianas cercanas aunque no estén en la figura.
  const conjunto = new Set(a.lista);
  for (const u of a.semillas) {
    const vec = [];
    for (let k = f.inicio[u]; k < f.inicio[u + 1]; k++) vec.push([f.vecino[k], aristas.w[f.arista[k]]]);
    vec.sort((x, y) => y[1] - x[1]).slice(0, 10).forEach(([v]) => conjunto.add(v));
    if (conjunto.size >= 600) break;
  }
  const genes = [...new Set([...conjunto].slice(0, 600).map(u => simbolo(nodos.nombre[u])))];
  $("dianas").innerHTML = `<p class="cargando">Buscando fármacos en DGIdb…</p>`;
  const actual = analisis;
  try {
    const r = await fetch("api/farmacos", { method: "POST", headers: { "content-type": "application/json" }, body: JSON.stringify({ genes }) });
    const datos = await r.json();
    if (actual !== analisis && actual.semillas !== analisis.semillas) return;
    if (!r.ok || datos.error) throw new Error(datos.error || `error ${r.status}`);
    farmacos = {};
    for (const [g, d] of Object.entries(datos.genes)) farmacos[g.toUpperCase()] = d;
    // DGIdb devuelve los símbolos en mayúsculas; los nuestros ya lo están salvo casos raros.
    for (const u of conjunto) {
      const s = simbolo(nodos.nombre[u]);
      if (!farmacos[s] && farmacos[s.toUpperCase()]) farmacos[s] = farmacos[s.toUpperCase()];
    }
    // Primero los fármacos aprobados que actúan sobre la proteína (inhibidor, agonista…); los
    // demás vínculos de DGIdb suelen ser asociaciones (biomarcador, farmacogenómica).
    for (const d of Object.values(farmacos)) {
      for (const x of d.farmacos) x.directo = x.tipos.length > 0;
      d.farmacos.sort((x, y) => (y.aprobado - x.aprobado) || (y.directo - x.directo) || (y.puntaje - x.puntaje));
    }
    mostrarDianas(conjunto);
    mostrarProteinas();
    if ($("colorPor").value === "farmacos") dibujarRed();
  } catch (e) {
    farmacos = null;
    $("dianas").innerHTML = `<p class="vacio">No se pudo consultar DGIdb (${esc(e.message)}).</p>`;
  }
}

function mostrarDianas() {
  const a = analisis, f = filtroCache;
  const aprobadosDe = u => (farmacos[simbolo(nodos.nombre[u])]?.farmacos || []).filter(x => x.aprobado && x.directo);
  const propias = a.semillas.filter(u => aprobadosDe(u).length);
  const esSemilla = new Set(a.semillas);
  const cercanas = new Map();
  for (const u of a.semillas) {
    for (let k = f.inicio[u]; k < f.inicio[u + 1]; k++) {
      const v = f.vecino[k];
      if (esSemilla.has(v) || !farmacos[simbolo(nodos.nombre[v])] || !aprobadosDe(v).length) continue;
      const c = cercanas.get(v) || { v, con: [] };
      c.con.push({ u, e: f.arista[k] });
      cercanas.set(v, c);
    }
  }
  const lista = [...cercanas.values()].sort((x, y) => y.con.length - x.con.length ||
    Math.max(...y.con.map(c => aristas.w[c.e])) - Math.max(...x.con.map(c => aristas.w[c.e]))).slice(0, 12);
  const nombresF = u => aprobadosDe(u).slice(0, 3).map(x => esc(x.farmaco.toLowerCase())).join(", ") + (aprobadosDe(u).length > 3 ? ` y ${aprobadosDe(u).length - 3} más` : "");
  let html = `<h3>Dianas con fármacos aprobados</h3><p class="ayuda">Solo se cuentan los fármacos aprobados que actúan sobre la proteína según DGIdb (inhibidor, agonista, anticuerpo…). Las asociaciones sin mecanismo se ven en la tabla.</p>`;
  html += propias.length
    ? `<p class="ayuda">De tu lista: ${propias.map(u => `<b>${esc(nodos.nombre[u])}</b> (${aprobadosDe(u).length})`).join(", ")}.</p>`
    : `<p class="ayuda">Ninguna de tus proteínas tiene fármacos aprobados conocidos en DGIdb.</p>`;
  if (lista.length) {
    html += `<p class="ayuda">Vecinas directas de tus proteínas que sí se pueden atacar con un fármaco aprobado:</p><div class="lista">` +
      lista.map(c => `<div class="diana"><b>${esc(nodos.nombre[c.v])}</b> <span class="ayuda">${esc(nodos.proteina[c.v])}</span>
        <div>Fármacos: ${nombresF(c.v)}</div>
        <div class="ayuda">Interactúa con ${c.con.sort((x, y) => aristas.w[y.e] - aristas.w[x.e]).slice(0, 4).map(x => `${esc(nodos.nombre[x.u])} (${aristas.w[x.e]}${ev ? ", " + clasesDe(x.e).map(b => NOMBRE_CLASE[b]).join("/") : ""})`).join(", ")}</div></div>`).join("") + "</div>";
  }
  $("dianas").innerHTML = html;
  const resumen = $("resumenMecanismo");
  if (resumen && !resumen.dataset.dianas) {
    resumen.dataset.dianas = "1";
    const extra = document.createElement("div");
    extra.textContent = `Fármacos aprobados: ${propias.length} de tus proteínas y ${cercanas.size} vecinas directas son dianas de algún fármaco aprobado.`;
    resumen.after(extra);
    extra.className = "ayuda";
  }
}

// ------------------------------------------------------------------ exportar

function descargar(nombre, contenido, tipo) {
  const blob = contenido instanceof Blob ? contenido : new Blob([contenido], { type: tipo });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = nombre;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
}

function csv(filas) {
  return "﻿" + filas.map(f => f.map(v => {
    const s = String(v ?? "");
    return /[",;\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  }).join(",")).join("\n");
}

function svgExportable() {
  const c = { ...colores(), fondo: "#ffffff", textoFig: "#1c2430", borde: "#dde1e7", gris: "#b8bfca" };
  const { defs, lineas, circulos, textos } = marcadoRed(c, true);
  const xs = posiciones.map(p => p.x), ys = posiciones.map(p => p.y);
  const x0 = Math.min(...xs) - 30, x1 = Math.max(...xs) + 90, y0 = Math.min(...ys) - 30, y1 = Math.max(...ys) + 30;
  const filasLeyenda = 3 + (ev ? 4 : 0);
  const ancho = Math.max(x1 - x0, 300), alto = y1 - y0 + filasLeyenda * 16 + 40;
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${Math.round(ancho)}" height="${Math.round(alto)}" viewBox="${x0} ${y0} ${ancho} ${alto}">
${defs}<rect x="${x0}" y="${y0}" width="${ancho}" height="${alto}" fill="#ffffff"/>
<g>${lineas}</g><g>${circulos}</g><g>${textos}</g>
${marcadoLeyenda(c, x0 + 18, y1 + 26)}
</svg>`;
}

function nombreArchivo(ext) {
  const s = analisis.semillas.slice(0, 3).map(u => simbolo(nodos.nombre[u])).join("-");
  return `red_${s}${analisis.semillas.length > 3 ? "_etc" : ""}.${ext}`;
}

$("descargarSvg").onclick = () => analisis && descargar(nombreArchivo("svg"), svgExportable(), "image/svg+xml");
$("descargarPng").onclick = () => {
  if (!analisis) return;
  const texto = svgExportable();
  const img = new Image();
  const url = URL.createObjectURL(new Blob([texto], { type: "image/svg+xml" }));
  img.onload = () => {
    const escala = 3;
    const lienzo = document.createElement("canvas");
    lienzo.width = img.width * escala; lienzo.height = img.height * escala;
    const ctx = lienzo.getContext("2d");
    ctx.scale(escala, escala);
    ctx.drawImage(img, 0, 0);
    URL.revokeObjectURL(url);
    lienzo.toBlob(b => descargar(nombreArchivo("png"), b), "image/png");
  };
  img.src = url;
};
$("csvInter").onclick = () => analisis && descargar(nombreArchivo("interacciones.csv"), csv([
  ["proteina_a", "proteina_b", "entre_tus_proteinas", "confianza", "evidencia", "fuentes", "string_experimental",
    "string_bases_de_datos", "string_textmining", "regulacion", "publicaciones"],
  ...filasInteracciones().map(f => [f.a, f.b, f.tipo ? "si" : "no", f.w, f.clases.join("|"), f.fuentes.join("|"),
    f.exp, f.db, f.txt, f.reg ? f.reg.texto : "", f.pubs]),
]), "text/csv");
$("csvVias").onclick = () => enriquecimiento && descargar(nombreArchivo("vias.csv"), csv([
  ["fuente", "id", "nombre", "p_ajustada", "genes_en_lista", "tamano_termino", "genes"],
  ...enriquecimiento.map(t => [t.fuente, t.id, t.nombre, t.p, t.n, t.tam_termino, t.genesIdx.map(u => nodos.nombre[u]).join("|")]),
]), "text/csv");
$("csvProt").onclick = () => analisis && descargar(nombreArchivo("proteinas.csv"), csv([
  ["proteina", "nombre", "origen", "conexiones_en_red", "intermediacion", "percentil_pagerank", "uniprot", "ensembl",
    "categorias_dgidb", "farmacos_aprobados"],
  ...filasProteinas().map(f => [f.nombre, f.proteina, f.rol, f.conexiones, f.inter.toFixed(4), Math.round(f.pr),
    nodos.uniprot[f.u], nodos.ensembl[f.u], f.categorias.join("|"), f.aprobados.map(x => x.farmaco).join("|")]),
]), "text/csv");

// ------------------------------------------------------------------ controles

function activarPestana(t) {
  document.querySelectorAll(".pestanas button").forEach(b => b.classList.toggle("activa", b.dataset.tab === t));
  document.querySelectorAll(".panel").forEach(p => p.classList.toggle("activa", p.dataset.panel === t));
  if (t === "red" && analisis) dibujarRed();
}

function actualizarEtiquetas() {
  const v = +$("confianza").value;
  $("valConfianza").textContent = `${nivel(v)} (${v})`;
  $("valSugeridas").textContent = $("sugeridas").value;
}

function guardarEnUrl(ids) {
  const p = new URLSearchParams();
  p.set("genes", ids.map(u => nodos.nombre[u]).join(","));
  p.set("conf", $("confianza").value);
  if (ev) p.set("ev", clasesElegidas());
  p.set("sug", $("sugeridas").value);
  if (!$("conectoras").checked) p.set("con", "0");
  if (info.clave !== listas[0].clave) p.set("red", info.clave);
  history.replaceState(null, "", "#" + p.toString());
}

document.querySelectorAll(".pestanas button").forEach(b => b.onclick = () => activarPestana(b.dataset.tab));
document.querySelectorAll("[data-ejemplo]").forEach(b => b.onclick = () => { $("entrada").value = EJEMPLOS[b.dataset.ejemplo]; analizar(); });
$("analizar").onclick = analizar;
$("entrada").addEventListener("keydown", e => { if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) analizar(); });
$("confianza").oninput = actualizarEtiquetas;
$("sugeridas").oninput = actualizarEtiquetas;
["confianza", "sugeridas"].forEach(id => $(id).onchange = () => analisis && analizar());
$("conectoras").onchange = () => analisis && analizar();
$("enrAmpliada").onchange = () => analisis && pedirVias();
document.querySelectorAll("#evidencias input").forEach(c => c.onchange = () => {
  if (!clasesElegidas()) { c.checked = true; return; }
  if (analisis) analizar();
});
$("red").onchange = async () => {
  const habia = !!analisis;
  analisis = null;
  await cargarRed($("red").value);
  if (habia) analizar();
};
$("colorPor").onchange = () => analisis && dibujarRed();
$("reorganizar").onclick = () => { if (analisis) { distribuir(Math.floor(Math.random() * 1000) + 2); dibujarRed(); } };
window.addEventListener("resize", () => analisis && dibujarRed());
window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => analisis && dibujarRed());

iniciar();

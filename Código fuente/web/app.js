// Interfaz de la red de proteínas. Los algoritmos corren en el navegador con el núcleo en Rust
// compilado a WebAssembly (nucleo/src/web.rs); los datos salen de preparar_web.py.
import init, { RedWeb } from "./wasm/redes_nucleo.js";

const COLORES_TEMA = {
  "Cancer y ciclo celular": "#d1495b",
  "Metabolismo": "#e09f2a",
  "Sistema inmune": "#00798c",
};
const PALETA = ["#e63946", "#2a9d8f", "#f4a261", "#3a86ff", "#9b5de5", "#ff006e", "#8ac926", "#6c757d"];
const PALETA_GRUPOS = ["#d1495b", "#00798c", "#e09f2a", "#3a86ff", "#9b5de5", "#2a9d5c", "#ff7f50", "#8d6e63",
  "#c2185b", "#5c6bc0", "#7cb342", "#00acc1"];
const GRIS = "#9aa3b3";

let red = null;          // RedWeb (WebAssembly)
let info = null;         // entrada de redes.json
let nodos = [];          // {nombre, grado, grupo, descripcion}
let pos = [];
let indice = new Map();
let colorGrupo = [];
let capa = { lineas: [], resaltados: [], colores: null, tenue: false };
let vista = { escala: 1, dx: 0, dy: 0 };
let marco = null;
let seleccion = 0;
let listas = [];

const canvas = document.getElementById("grafo");
const ctx = canvas.getContext("2d");
const tooltip = document.getElementById("tooltip");
const estado = document.getElementById("estado");
const $ = id => document.getElementById(id);
const fmt = x => x.toLocaleString("es");

async function traer(ruta, tipo = "text") {
  const r = await fetch(ruta);
  if (!r.ok) throw new Error("No se pudo cargar " + ruta);
  return tipo === "bin" ? r.arrayBuffer() : tipo === "json" ? r.json() : r.text();
}

async function iniciar() {
  try {
    estado.textContent = "Cargando WebAssembly…";
    await init();
    listas = await traer("data/redes.json", "json");
    $("red").innerHTML = listas.map(r => `<option value="${r.clave}">${r.titulo} (${fmt(r.proteinas)})</option>`).join("");
    const pedida = new URLSearchParams(location.search).get("red");
    if (pedida && listas.some(r => r.clave === pedida)) $("red").value = pedida;
    $("red").onchange = () => cargarRed($("red").value);
    await cargarRed($("red").value);
  } catch (e) {
    estado.textContent = "Error: " + e.message;
    estado.classList.remove("listo");
  }
}

async function cargarRed(clave) {
  info = listas.find(r => r.clave === clave);
  document.querySelectorAll(".primario").forEach(b => b.disabled = true);
  estado.classList.remove("listo");
  estado.textContent = `Cargando ${fmt(info.proteinas)} proteínas…`;
  const base = `data/${clave}/`;
  const [tsv, bin, layout] = await Promise.all([traer(base + "nodos.tsv"), traer(base + "aristas.bin", "bin"),
    traer(base + "layout.csv")]);
  nodos = tsv.trimEnd().split("\n").slice(1).map(l => {
    const [nombre, grado, grupo, descripcion] = l.split("\t");
    return { nombre, grado: +grado, grupo: +grupo, descripcion };
  });
  const m = bin.byteLength / 10;
  const t0 = performance.now();
  if (red) red.free();
  red = new RedWeb(nodos.length, new Uint32Array(bin, 0, m), new Uint32Array(bin, 4 * m, m),
    new Uint16Array(bin.slice(8 * m)));
  const msCarga = performance.now() - t0;
  indice = new Map(nodos.map((n, i) => [n.nombre, i]));
  const xy = new Map();
  layout.trim().split("\n").slice(1).forEach(l => {
    const [n, x, y] = l.split(",");
    xy.set(n, [parseFloat(x), parseFloat(y)]);
  });
  pos = nodos.map(n => xy.get(n.nombre) || [0, 0]);
  marco = null;
  colorGrupo = info.grupos.map((g, k) => info.tipo_grupo === "temas" ? (COLORES_TEMA[g] || PALETA_GRUPOS[k]) :
    (k < PALETA_GRUPOS.length ? PALETA_GRUPOS[k] : GRIS));
  const nombreGrupos = info.tipo_grupo === "temas" ? "temas" : "comunidades";
  document.querySelectorAll(".nombre-grupos").forEach(e => e.textContent = nombreGrupos);
  $("sub").textContent = `${info.fuente} · ${fmt(info.proteinas)} proteínas · ${fmt(info.aristas)} interacciones` +
    (info.tipo_grupo === "temas" ? "" : ` · colores: ${info.grupos.length} comunidades de Louvain`);
  $("lista").innerHTML = nodos.map(n => n.nombre).sort().map(n => `<option value="${n}">`).join("");
  ["origen", "destino"].forEach(id => { if (!indice.has($(id).value)) $(id).value = ""; });
  if (!$("origen").value) $("origen").value = indice.has("TP53") ? "TP53" : nodos[0].nombre;
  if (!$("destino").value) $("destino").value = indice.has("INS") ? "INS" : nodos[1].nombre;
  leyenda();
  capa = { lineas: [], resaltados: [], colores: null, tenue: false };
  vista = { escala: 1, dx: 0, dy: 0 };
  ["resRuta", "resModulos", "resArbol", "resCentralidad"].forEach(id => $(id).innerHTML = "");
  mostrarPuentes();
  document.querySelectorAll(".primario").forEach(b => b.disabled = false);
  estado.textContent = `Listo · WebAssembly · grafo armado en ${Math.round(msCarga)} ms`;
  estado.classList.add("listo");
  dibujar();
}

function leyenda() {
  const k = info.tipo_grupo === "temas" ? info.grupos.length : 8;
  let html = info.grupos.slice(0, k).map((g, i) => `<div><i style="background:${colorGrupo[i]}"></i>${g}</div>`).join("");
  if (info.grupos.length > k) html += `<div><i style="background:${GRIS}"></i>otras ${info.grupos.length - k}</div>`;
  $("leyenda").innerHTML = html;
}

function grupoDe(i) { return info.grupos[nodos[i].grupo]; }
function colorDe(i) { return colorGrupo[nodos[i].grupo] || GRIS; }

function ocupado(boton, texto, tarea) {
  const original = boton.textContent;
  boton.disabled = true;
  boton.textContent = texto;
  setTimeout(() => {
    try { tarea(); } catch (e) {
      console.error(e);
      estado.textContent = "Error: " + e.message;
      estado.classList.remove("listo");
    } finally {
      boton.disabled = false;
      boton.textContent = original;
    }
  }, 30);
}

function metrica(valor, texto) {
  return `<div class="metrica"><b>${valor}</b><span>${texto}</span></div>`;
}

function buscarRuta() {
  const algoritmo = document.querySelector("input[name=algo]:checked").value;
  ocupado($("btnRuta"), "Buscando…", () => {
    const caja = $("resRuta");
    const o = $("origen").value.trim(), d = $("destino").value.trim();
    if (!indice.has(o) || !indice.has(d)) { caja.innerHTML = `<p class="error">Elige proteínas válidas de la lista.</p>`; return; }
    if (o === d) { caja.innerHTML = `<p class="error">Origen y destino son la misma proteína.</p>`; return; }
    const t0 = performance.now();
    const ruta = Array.from(red.ruta(indice.get(o), indice.get(d), algoritmo));
    const ms = performance.now() - t0;
    if (!ruta.length) { caja.innerHTML = `<p class="error">No existe ruta.</p>`; return; }
    const puntajes = [];
    let cruces = 0;
    for (let i = 0; i + 1 < ruta.length; i++) {
      puntajes.push(red.puntaje(ruta[i], ruta[i + 1]));
      if (nodos[ruta[i]].grupo !== nodos[ruta[i + 1]].grupo) cruces++;
    }
    const minimo = Math.min(...puntajes);
    const promedio = Math.round(10 * puntajes.reduce((a, b) => a + b, 0) / puntajes.length) / 10;
    let html = `<div class="metricas">
      ${metrica(puntajes.length, "pasos")}
      ${metrica(fmt(red.costo), "costo (1000 − puntaje)")}
      ${metrica(minimo, "puntaje mínimo")}
      ${metrica(promedio, "puntaje promedio")}
      ${metrica(cruces, info.tipo_grupo === "temas" ? "cruces entre temas" : "cruces entre comunidades")}
      ${metrica(algoritmo === "bfs" ? "—" : fmt(red.expandidos), "nodos expandidos")}
    </div><p class="ayuda">Tiempo: ${ms.toFixed(2)} ms</p><ul class="camino">`;
    ruta.forEach((i, k) => {
      html += `<li><span class="punto" style="background:${colorDe(i)}"></span><b>${nodos[i].nombre}</b>&nbsp;<span class="ayuda">${grupoDe(i)}</span></li>`;
      if (k < puntajes.length) html += `<li class="salto">│ puntaje ${puntajes[k]}</li>`;
    });
    caja.innerHTML = html + "</ul>";
    const lineas = [];
    for (let i = 0; i + 1 < ruta.length; i++) lineas.push([ruta[i], ruta[i + 1], "#111", 3]);
    capa = { lineas, resaltados: ruta, colores: null, tenue: true, etiquetas: ruta };
    centrarEn(ruta);
  });
}

function contar(rango) {
  const tam = [];
  for (const r of rango) tam[r] = (tam[r] || 0) + 1;
  return tam;
}

function calcularModulos() {
  ocupado($("btnModulos"), "Calculando…", () => {
    const t0 = performance.now();
    const rango = red.modulos(parseInt($("umbral").value));
    const ms = performance.now() - t0;
    const tam = contar(rango);
    const colores = new Array(nodos.length).fill(null);
    rango.forEach((r, i) => { if (r < PALETA.length && tam[r] > 1) colores[i] = PALETA[r]; });
    capa = { lineas: [], resaltados: [], colores, tenue: true };
    vista = { escala: 1, dx: 0, dy: 0 };
    const sueltas = tam.filter(t => t === 1).length;
    $("resModulos").innerHTML = `<div class="metricas">
      ${metrica(fmt(tam.length), "módulos")}
      ${metrica(fmt(tam[0]), "tamaño del mayor")}
      ${metrica(fmt(sueltas), "proteínas sueltas")}
    </div><p class="ayuda">Tamaños de los 10 mayores: ${tam.slice(0, 10).map(fmt).join(", ")}<br>Tiempo: ${ms.toFixed(1)} ms</p>`;
    dibujar();
  });
}

function calcularArbol() {
  ocupado($("btnArbol"), "Calculando…", () => {
    const t0 = performance.now();
    const plano = red.kruskal();
    const ms = performance.now() - t0;
    const lineas = [];
    let total = 0, entre = 0;
    for (let k = 0; k < plano.length; k += 3) {
      const u = plano[k], v = plano[k + 1], w = plano[k + 2];
      const puente = nodos[u].grupo !== nodos[v].grupo;
      total += w;
      if (puente) entre++;
      lineas.push([u, v, puente ? "#e63946" : "rgba(120,130,150,.55)", puente ? 1.2 : 0.5]);
    }
    lineas.sort((a, b) => a[3] - b[3]);
    capa = { lineas, resaltados: [], colores: null, tenue: false };
    vista = { escala: 1, dx: 0, dy: 0 };
    const n = plano.length / 3;
    $("resArbol").innerHTML = `<div class="metricas">
      ${metrica(fmt(n), n === nodos.length - 1 ? "aristas (V − 1)" : "aristas (bosque)")}
      ${metrica(fmt(total), "peso total")}
      ${metrica(Math.round(10 * total / n) / 10, "puntaje promedio")}
      ${metrica(fmt(entre), info.tipo_grupo === "temas" ? "aristas entre temas" : "aristas entre comunidades")}
    </div><p class="ayuda">Tiempo: ${ms.toFixed(1)} ms</p>`;
    dibujar();
  });
}

function calcularCentralidad() {
  const medida = document.querySelector("input[name=medida]:checked").value;
  ocupado($("btnCentralidad"), "Calculando…", () => {
    const t0 = performance.now();
    const valores = medida === "pagerank" ? red.pagerank() : medida === "betweenness" ? red.betweenness(128, 2026) : red.grados();
    const ms = performance.now() - t0;
    const orden = Array.from(valores.keys()).sort((a, b) => valores[b] - valores[a]).slice(0, 25);
    const f = medida === "grado" ? (x => fmt(x)) : (x => x.toExponential(2));
    let html = `<p class="ayuda">Tiempo: ${ms.toFixed(1)} ms</p><table><tr><th>#</th><th>Proteína</th><th>Valor</th><th>Grado</th></tr>`;
    orden.forEach((i, k) => {
      html += `<tr><td>${k + 1}</td><td><span class="punto" style="display:inline-block;width:8px;height:8px;border-radius:50%;background:${colorDe(i)}"></span> <b>${nodos[i].nombre}</b></td><td>${f(valores[i])}</td><td>${fmt(nodos[i].grado)}</td></tr>`;
    });
    $("resCentralidad").innerHTML = html + "</table>";
    capa = { lineas: [], resaltados: orden, colores: null, tenue: true, etiquetas: orden.slice(0, 10) };
    dibujar();
  });
}

function mostrarPuentes() {
  const grupo = Uint32Array.from(nodos, n => n.grupo);
  const cuenta = red.aristas_entre_grupos(grupo);
  const orden = Array.from(cuenta.keys()).sort((a, b) => cuenta[b] - cuenta[a]).slice(0, 25);
  const titulo = info.tipo_grupo === "temas" ? "Tema" : "Comunidad";
  let html = `<table><tr><th>Proteína</th><th>${titulo}</th><th>Hacia otros</th><th>Grado</th></tr>`;
  orden.forEach(i => {
    html += `<tr><td><b>${nodos[i].nombre}</b></td><td><span class="punto" style="display:inline-block;width:8px;height:8px;border-radius:50%;background:${colorDe(i)}"></span> ${grupoDe(i)}</td><td>${fmt(cuenta[i])}</td><td>${fmt(nodos[i].grado)}</td></tr>`;
  });
  $("resPuentes").innerHTML = html + "</table>";
}

// ---------------------------------------------------------------- dibujo

function calcularMarco() {
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const [x, y] of pos) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
  return { cx: (x0 + x1) / 2, cy: (y0 + y1) / 2, lado: Math.max(x1 - x0, y1 - y0) || 1 };
}

function aPantalla(i) {
  const w = canvas.clientWidth, h = canvas.clientHeight;
  marco = marco || calcularMarco();
  const s = Math.min(w, h) * 0.9 / marco.lado * vista.escala;
  return [w / 2 + (pos[i][0] - marco.cx) * s + vista.dx, h / 2 - (pos[i][1] - marco.cy) * s + vista.dy];
}

function dibujar() {
  const dpr = window.devicePixelRatio || 1;
  const w = canvas.clientWidth, h = canvas.clientHeight;
  canvas.width = w * dpr;
  canvas.height = h * dpr;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  if (!pos.length) return;
  const grande = nodos.length > 5000;
  const radio = grande ? Math.max(0.9, Math.min(4, 1.1 * Math.sqrt(vista.escala))) : Math.max(1.6, Math.min(5, 2.2 * Math.sqrt(vista.escala)));
  ctx.globalAlpha = capa.tenue ? (grande ? 0.12 : 0.18) : (grande ? 0.55 : 0.75);
  for (let i = 0; i < nodos.length; i++) {
    if (capa.colores && capa.colores[i]) continue;
    const [x, y] = aPantalla(i);
    if (x < -5 || y < -5 || x > w + 5 || y > h + 5) continue;
    ctx.fillStyle = capa.colores ? GRIS : colorDe(i);
    if (radio < 2) ctx.fillRect(x - radio, y - radio, 2 * radio, 2 * radio);
    else { ctx.beginPath(); ctx.arc(x, y, radio, 0, 7); ctx.fill(); }
  }
  ctx.globalAlpha = 1;
  if (capa.colores) {
    for (let i = 0; i < nodos.length; i++) {
      if (!capa.colores[i]) continue;
      const [x, y] = aPantalla(i);
      ctx.fillStyle = capa.colores[i];
      ctx.beginPath(); ctx.arc(x, y, radio + 0.8, 0, 7); ctx.fill();
    }
  }
  for (const [u, v, color, grosor] of capa.lineas) {
    const [x1, y1] = aPantalla(u), [x2, y2] = aPantalla(v);
    ctx.strokeStyle = color; ctx.lineWidth = grosor;
    ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.stroke();
  }
  for (const i of capa.resaltados) {
    const [x, y] = aPantalla(i);
    ctx.fillStyle = colorDe(i);
    ctx.strokeStyle = "#111"; ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.arc(x, y, capa.etiquetas ? 6 : radio + 1.5, 0, 7); ctx.fill(); ctx.stroke();
  }
  if (capa.etiquetas) {
    const estilo = getComputedStyle(document.body);
    ctx.font = "600 12px system-ui, sans-serif";
    for (const i of capa.etiquetas) {
      const [x, y] = aPantalla(i);
      ctx.lineWidth = 3; ctx.strokeStyle = estilo.getPropertyValue("--lienzo") || "#fff";
      ctx.strokeText(nodos[i].nombre, x + 9, y - 8);
      ctx.fillStyle = estilo.getPropertyValue("--texto") || "#111";
      ctx.fillText(nodos[i].nombre, x + 9, y - 8);
    }
  }
}

function centrarEn(ids) {
  if (!ids.length) return dibujar();
  vista = { escala: 1, dx: 0, dy: 0 };
  const pts = ids.map(aPantalla);
  const xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
  const ancho = Math.max(...xs) - Math.min(...xs) + 120, alto = Math.max(...ys) - Math.min(...ys) + 120;
  const esc = Math.min(12, Math.max(1, Math.min(canvas.clientWidth / ancho, canvas.clientHeight / alto)));
  const cx = (Math.max(...xs) + Math.min(...xs)) / 2, cy = (Math.max(...ys) + Math.min(...ys)) / 2;
  vista.escala = esc;
  vista.dx = (canvas.clientWidth / 2 - cx) * esc;
  vista.dy = (canvas.clientHeight / 2 - cy) * esc;
  dibujar();
}

function nodoCercano(mx, my) {
  let mejor = -1, d = 10 * 10;
  for (let i = 0; i < nodos.length; i++) {
    const [x, y] = aPantalla(i);
    const dd = (x - mx) ** 2 + (y - my) ** 2;
    if (dd < d) { d = dd; mejor = i; }
  }
  return mejor;
}

let arrastre = null;
canvas.addEventListener("mousedown", e => { arrastre = { x: e.clientX, y: e.clientY, movido: false }; canvas.classList.add("arrastrando"); });
window.addEventListener("mouseup", e => {
  canvas.classList.remove("arrastrando");
  if (arrastre && !arrastre.movido && red) {
    const r = canvas.getBoundingClientRect();
    const i = nodoCercano(e.clientX - r.left, e.clientY - r.top);
    if (i >= 0) {
      document.querySelector('[data-tab="ruta"]').click();
      $(seleccion === 0 ? "origen" : "destino").value = nodos[i].nombre;
      seleccion = 1 - seleccion;
      if (seleccion === 0) buscarRuta();
    }
  }
  arrastre = null;
});
canvas.addEventListener("mousemove", e => {
  const r = canvas.getBoundingClientRect();
  if (arrastre) {
    const dx = e.clientX - arrastre.x, dy = e.clientY - arrastre.y;
    if (Math.abs(dx) + Math.abs(dy) > 3) arrastre.movido = true;
    vista.dx += dx; vista.dy += dy;
    arrastre.x = e.clientX; arrastre.y = e.clientY;
    dibujar();
    return;
  }
  if (!nodos.length) return;
  const i = nodoCercano(e.clientX - r.left, e.clientY - r.top);
  if (i < 0) { tooltip.style.display = "none"; return; }
  const n = nodos[i];
  tooltip.innerHTML = `<b>${n.nombre}</b><br>${grupoDe(i)} · grado ${fmt(n.grado)}` +
    (n.descripcion ? `<br><span class="ayuda">${n.descripcion}</span>` : "");
  tooltip.style.display = "block";
  tooltip.style.left = (e.clientX - r.left + 14) + "px";
  tooltip.style.top = (e.clientY - r.top + 14) + "px";
});
canvas.addEventListener("mouseleave", () => tooltip.style.display = "none");
canvas.addEventListener("wheel", e => {
  e.preventDefault();
  const r = canvas.getBoundingClientRect();
  zoom(e.deltaY < 0 ? 1.2 : 1 / 1.2, e.clientX - r.left, e.clientY - r.top);
}, { passive: false });

function zoom(f, mx, my) {
  const w = canvas.clientWidth, h = canvas.clientHeight;
  mx = mx ?? w / 2; my = my ?? h / 2;
  const nueva = Math.min(60, Math.max(0.5, vista.escala * f));
  const k = nueva / vista.escala;
  vista.dx = (vista.dx + w / 2 - mx) * k - w / 2 + mx;
  vista.dy = (vista.dy + h / 2 - my) * k - h / 2 + my;
  vista.escala = nueva;
  dibujar();
}

$("zoomMas").onclick = () => zoom(1.4);
$("zoomMenos").onclick = () => zoom(1 / 1.4);
$("zoomReset").onclick = () => { vista = { escala: 1, dx: 0, dy: 0 }; dibujar(); };

document.querySelectorAll("#tabs button").forEach(b => b.onclick = () => {
  document.querySelectorAll("#tabs button").forEach(x => x.classList.toggle("activa", x === b));
  document.querySelectorAll(".panel").forEach(p => p.classList.toggle("activa", p.dataset.panel === b.dataset.tab));
});

$("umbral").oninput = () => $("valUmbral").textContent = $("umbral").value;
$("btnRuta").onclick = buscarRuta;
$("btnModulos").onclick = calcularModulos;
$("btnArbol").onclick = calcularArbol;
$("btnCentralidad").onclick = calcularCentralidad;
["origen", "destino"].forEach(id => $(id).addEventListener("keydown", e => { if (e.key === "Enter") buscarRuta(); }));
window.addEventListener("resize", dibujar);
iniciar();

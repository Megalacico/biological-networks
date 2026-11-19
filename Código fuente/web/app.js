const COLORES = {
  "Cancer y ciclo celular": "#d1495b",
  "Metabolismo": "#e09f2a",
  "Sistema inmune": "#00798c",
};
const PALETA = ["#e63946", "#2a9d8f", "#f4a261", "#3a86ff", "#9b5de5", "#ff006e", "#8ac926", "#6c757d"];

let py = null;
let nodos = [];
let pos = [];
let indice = {};
let capa = { lineas: [], resaltados: [], colores: null, tenue: false };
let vista = { escala: 1, dx: 0, dy: 0 };
let seleccion = 0;

const canvas = document.getElementById("grafo");
const ctx = canvas.getContext("2d");
const tooltip = document.getElementById("tooltip");
const estado = document.getElementById("estado");

function $(id) { return document.getElementById(id); }

async function cargarTexto(ruta) {
  const r = await fetch(ruta);
  if (!r.ok) throw new Error("No se pudo cargar " + ruta);
  return r.text();
}

async function iniciar() {
  try {
    py = await loadPyodide();
    estado.textContent = "Cargando código y datos…";
    py.FS.mkdirTree("/app/Dataset");
    for (const f of ["redes.py", "api_web.py"]) {
      py.FS.writeFile("/app/" + f, await cargarTexto("py/" + f));
    }
    for (const f of ["nodos.csv", "aristas.csv"]) {
      py.FS.writeFile("/app/Dataset/" + f, await cargarTexto("data/" + f));
    }
    const layout = await cargarTexto("data/layout.csv");
    py.runPython("import sys; sys.path.insert(0, '/app'); import api_web");
    const info = JSON.parse(llamar("iniciar", "/app/Dataset"));
    nodos = info.nodos;
    nodos.forEach((n, i) => { indice[n.nombre] = i; });
    const xy = {};
    layout.trim().split("\n").slice(1).forEach(l => {
      const [n, x, y] = l.split(",");
      xy[n] = [parseFloat(x), parseFloat(y)];
    });
    pos = nodos.map(n => xy[n.nombre]);
    $("lista").innerHTML = nodos.map(n => n.nombre).sort().map(n => `<option value="${n}">`).join("");
    const temas = Object.keys(COLORES);
    for (const s of ["tema1", "tema2"]) {
      $(s).innerHTML = temas.map(t => `<option>${t}</option>`).join("");
    }
    $("tema2").selectedIndex = 1;
    document.querySelectorAll(".primario").forEach(b => b.disabled = false);
    estado.textContent = `Listo · ${nodos.length} proteínas · ${info.aristas} interacciones`;
    estado.classList.add("listo");
    mostrarPuentes();
    dibujar();
  } catch (e) {
    estado.textContent = "Error: " + e.message;
  }
}

function llamar(funcion, ...args) {
  return py.globals.get("api_web")[funcion](...args);
}

function ocupado(boton, texto, tarea) {
  const original = boton.textContent;
  boton.disabled = true;
  boton.textContent = texto;
  setTimeout(() => {
    try { tarea(); } finally {
      boton.disabled = false;
      boton.textContent = original;
    }
  }, 30);
}

function buscarRuta() {
  const algoritmo = document.querySelector("input[name=algo]:checked").value;
  ocupado($("btnRuta"), "Buscando…", () => {
    const r = JSON.parse(llamar("buscar_ruta", $("origen").value.trim(), $("destino").value.trim(), algoritmo));
    const caja = $("resRuta");
    if (r.error) { caja.innerHTML = `<p class="error">${r.error}</p>`; return; }
    let html = `<div class="metricas">
      ${metrica(r.puntajes.length, "pasos")}
      ${metrica(r.costo, "costo (1000 − puntaje)")}
      ${metrica(r.minimo, "puntaje mínimo")}
      ${metrica(r.promedio, "puntaje promedio")}
      ${metrica(r.cruces, "cruces entre temas")}
      ${metrica(r.expandidos ?? "—", "nodos expandidos")}
    </div><p class="ayuda">Tiempo: ${r.ms} ms</p><ul class="camino">`;
    r.nombres.forEach((n, i) => {
      html += `<li><span class="punto" style="background:${COLORES[r.temas[i]]}"></span><b>${n}</b>&nbsp;<span class="ayuda">${r.temas[i]}</span></li>`;
      if (i < r.puntajes.length) html += `<li class="salto">│ puntaje ${r.puntajes[i]}</li>`;
    });
    caja.innerHTML = html + "</ul>";
    const lineas = [];
    for (let i = 0; i + 1 < r.ruta.length; i++) lineas.push([r.ruta[i], r.ruta[i + 1], "#111", 3]);
    capa = { lineas, resaltados: r.ruta, colores: null, tenue: true, etiquetas: r.ruta };
    centrarEn(r.ruta);
  });
}

function metrica(valor, texto) {
  return `<div class="metrica"><b>${valor}</b><span>${texto}</span></div>`;
}

function calcularModulos() {
  ocupado($("btnModulos"), "Calculando…", () => {
    const r = JSON.parse(llamar("calcular_modulos", parseInt($("umbral").value)));
    const colores = new Array(nodos.length).fill(null);
    r.grupos.forEach((g, k) => { if (g.length > 1) g.forEach(i => colores[i] = PALETA[k]); });
    capa = { lineas: [], resaltados: [], colores, tenue: true };
    $("resModulos").innerHTML = `<div class="metricas">
      ${metrica(r.total, "módulos")}
      ${metrica(r.tamanos[0], "tamaño del mayor")}
    </div><p class="ayuda">Tamaños de los 10 mayores: ${r.tamanos.join(", ")}<br>Tiempo: ${r.ms} ms</p>`;
    dibujar();
  });
}

function calcularArbol() {
  ocupado($("btnArbol"), "Calculando…", () => {
    const r = JSON.parse(llamar("calcular_arbol"));
    const lineas = r.aristas.map(([u, v, w, puente]) => [u, v, puente ? "#e63946" : "rgba(120,130,150,.55)", puente ? 1.6 : 0.6]);
    lineas.sort((a, b) => a[3] - b[3]);
    capa = { lineas, resaltados: [], colores: null, tenue: false };
    $("resArbol").innerHTML = `<div class="metricas">
      ${metrica(r.aristas.length, "aristas (V − 1)")}
      ${metrica(r.total.toLocaleString("es"), "peso total")}
      ${metrica(r.promedio, "puntaje promedio")}
      ${metrica(r.entre_temas, "aristas entre temas")}
    </div><p class="ayuda">Tiempo: ${r.ms} ms</p>`;
    dibujar();
  });
}

function calcularFlujo() {
  const t1 = $("tema1").value, t2 = $("tema2").value;
  if (t1 === t2) { $("resFlujo").innerHTML = `<p class="error">Elige dos temas distintos.</p>`; return; }
  ocupado($("btnFlujo"), "Calculando… (puede tardar)", () => {
    const r = JSON.parse(llamar("calcular_flujo", t1, t2));
    const lineas = r.corte.map(([u, v]) => [u, v, "rgba(20,20,20,.6)", 0.7]);
    const resaltados = [...new Set(r.corte.flat().filter((_, i) => i % 3 !== 2))];
    capa = { lineas, resaltados, colores: null, tenue: true };
    let html = `<div class="metricas">
      ${metrica(r.flujo.toLocaleString("es"), "flujo máximo")}
      ${metrica(r.corte.length, "interacciones en el corte")}
      ${metrica(r.aumentos, "caminos de aumento")}
      ${metrica((r.ms / 1000).toFixed(1) + " s", "tiempo")}
    </div><p class="ayuda">Proteínas con más interacciones en el corte mínimo:</p>
    <table><tr><th>Proteína</th><th>Tema</th><th>En el corte</th></tr>`;
    r.top.forEach(([n, t, c]) => { html += `<tr><td><b>${n}</b></td><td>${t}</td><td>${c}</td></tr>`; });
    $("resFlujo").innerHTML = html + "</table>";
    dibujar();
  });
}

function mostrarPuentes() {
  const filas = JSON.parse(llamar("calcular_puentes", 25));
  let html = `<table><tr><th>Proteína</th><th>Tema</th><th>Entre temas</th><th>Grado</th></tr>`;
  filas.forEach(([n, t, c, g]) => {
    html += `<tr><td><b>${n}</b></td><td><span class="punto" style="display:inline-block;width:8px;height:8px;border-radius:50%;background:${COLORES[t]}"></span> ${t}</td><td>${c}</td><td>${g}</td></tr>`;
  });
  $("resPuentes").innerHTML = html + "</table>";
}

function limites() {
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const [x, y] of pos) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
  return { x0, x1, y0, y1 };
}

function aPantalla(i) {
  const w = canvas.clientWidth, h = canvas.clientHeight;
  const b = limites.cache || (limites.cache = limites());
  const lado = Math.min(w, h) * 0.9;
  const s = lado / Math.max(b.x1 - b.x0, b.y1 - b.y0);
  const x = (pos[i][0] - (b.x0 + b.x1) / 2) * s;
  const y = -(pos[i][1] - (b.y0 + b.y1) / 2) * s;
  return [w / 2 + (x * vista.escala) + vista.dx, h / 2 + (y * vista.escala) + vista.dy];
}

function dibujar() {
  const dpr = window.devicePixelRatio || 1;
  const w = canvas.clientWidth, h = canvas.clientHeight;
  canvas.width = w * dpr;
  canvas.height = h * dpr;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  if (!pos.length) return;
  const radio = Math.max(1.6, Math.min(5, 2.2 * Math.sqrt(vista.escala)));
  ctx.globalAlpha = capa.tenue ? 0.18 : 0.75;
  for (let i = 0; i < nodos.length; i++) {
    const [x, y] = aPantalla(i);
    ctx.fillStyle = capa.colores ? (capa.colores[i] || "#9aa3b3") : COLORES[nodos[i].tema];
    if (capa.colores && capa.colores[i]) continue;
    ctx.beginPath(); ctx.arc(x, y, radio, 0, 7); ctx.fill();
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
    ctx.fillStyle = COLORES[nodos[i].tema];
    ctx.strokeStyle = "#111"; ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.arc(x, y, capa.etiquetas ? 7 : radio + 1.5, 0, 7); ctx.fill(); ctx.stroke();
  }
  if (capa.etiquetas) {
    ctx.font = "600 12px system-ui, sans-serif";
    for (const i of capa.etiquetas) {
      const [x, y] = aPantalla(i);
      ctx.lineWidth = 3; ctx.strokeStyle = getComputedStyle(document.body).getPropertyValue("--lienzo") || "#fff";
      ctx.strokeText(nodos[i].nombre, x + 9, y - 8);
      ctx.fillStyle = getComputedStyle(document.body).getPropertyValue("--texto") || "#111";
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
  const esc = Math.min(6, Math.max(1, Math.min(canvas.clientWidth / ancho, canvas.clientHeight / alto)));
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
  if (arrastre && !arrastre.movido && py) {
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
  tooltip.innerHTML = `<b>${n.nombre}</b><br>${n.tema}<br>grado ${n.grado}`;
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
  const nueva = Math.min(30, Math.max(0.5, vista.escala * f));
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
$("btnFlujo").onclick = calcularFlujo;
["origen", "destino"].forEach(id => $(id).addEventListener("keydown", e => { if (e.key === "Enter") buscarRuta(); }));

$("leyenda").innerHTML = Object.entries(COLORES).map(([t, c]) => `<div><i style="background:${c}"></i>${t}</div>`).join("");
window.addEventListener("resize", dibujar);
iniciar();

// Worker de la web: sirve los archivos de "Código fuente/web" y hace de intermediario con dos
// servicios públicos para que el navegador no dependa de su CORS:
//   POST /api/enriquecer  {genes: [ENSG...]}   -> g:Profiler (GO, KEGG, Reactome, WikiPathways)
//   POST /api/farmacos    {genes: [SIMBOLO...]} -> DGIdb (fármacos y categorías de cada gen)
// Las respuestas se guardan un día en la caché de Cloudflare.

const GPROFILER = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/";
const DGIDB = "https://dgidb.org/api/graphql";
const MAX_GENES = 600;
const UN_DIA = 86400;

const CONSULTA_DGIDB = `query ($genes: [String!]!) {
  genes(names: $genes) {
    nodes {
      name
      longName
      geneCategories { name }
      interactions {
        interactionScore
        interactionTypes { type directionality }
        drug { name conceptId approved }
        publications { pmid }
      }
    }
  }
}`;

// Versión mínima por si el esquema de DGIdb cambia algún campo opcional.
const CONSULTA_DGIDB_MIN = `query ($genes: [String!]!) {
  genes(names: $genes) {
    nodes {
      name
      geneCategories { name }
      interactions { drug { name approved } interactionTypes { type } }
    }
  }
}`;

function json(datos, estado = 200, extra = {}) {
  return new Response(JSON.stringify(datos), {
    status: estado,
    headers: { "content-type": "application/json; charset=utf-8", ...extra },
  });
}

async function leerGenes(request) {
  let cuerpo;
  try {
    cuerpo = await request.json();
  } catch {
    throw new Error("El cuerpo debe ser JSON");
  }
  const genes = Array.isArray(cuerpo?.genes) ? cuerpo.genes : null;
  if (!genes || !genes.length) throw new Error("Falta la lista de genes");
  if (genes.length > MAX_GENES) throw new Error(`Máximo ${MAX_GENES} genes por consulta`);
  const limpios = [...new Set(genes.map(g => String(g).trim()).filter(g => /^[A-Za-z0-9._@-]{1,40}$/.test(g)))];
  if (!limpios.length) throw new Error("Ningún identificador válido");
  return { genes: limpios.sort(), cuerpo };
}

async function conCache(ctx, clave, producir) {
  const cache = caches.default;
  const url = new URL("https://cache.interno/" + clave);
  const guardada = await cache.match(url);
  if (guardada) return guardada;
  const respuesta = await producir();
  if (respuesta.ok) {
    const copia = new Response(respuesta.clone().body, respuesta);
    copia.headers.set("cache-control", `public, max-age=${UN_DIA}`);
    ctx.waitUntil(cache.put(url, copia));
  }
  return respuesta;
}

async function huella(texto) {
  const buf = await crypto.subtle.digest("SHA-256", new TextEncoder().encode(texto));
  return [...new Uint8Array(buf)].map(b => b.toString(16).padStart(2, "0")).join("");
}

async function enriquecer(request, ctx) {
  const { genes, cuerpo } = await leerGenes(request);
  const fuentes = ["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP"];
  const fondo = Array.isArray(cuerpo.fondo) && cuerpo.fondo.length <= 25000 ? cuerpo.fondo : null;
  const pedido = {
    organism: "hsapiens",
    query: genes,
    sources: fuentes,
    user_threshold: 0.05,
    significance_threshold_method: "g_SCS",
    all_results: false,
    no_evidences: false,
    no_iea: false,
    ...(fondo ? { domain_scope: "custom", background: fondo } : { domain_scope: "annotated" }),
  };
  const clave = "gp/" + (await huella(JSON.stringify(pedido)));
  return conCache(ctx, clave, async () => {
    const r = await fetch(GPROFILER, {
      method: "POST",
      headers: { "content-type": "application/json", "user-agent": "biological-networks-web" },
      body: JSON.stringify(pedido),
    });
    if (!r.ok) return json({ error: `g:Profiler respondió ${r.status}` }, 502);
    const datos = await r.json();
    const mapeo = datos?.meta?.genes_metadata?.query?.query_1 || {};
    const ensgs = mapeo.ensgs || [];
    const deEnsg = {};
    for (const [entrada, lista] of Object.entries(mapeo.mapping || {})) for (const e of lista) deEnsg[e] = entrada;
    const terminos = (datos.result || []).map(t => ({
      fuente: t.source,
      id: t.native,
      nombre: t.name,
      p: t.p_value,
      tam_termino: t.term_size,
      tam_consulta: t.query_size,
      n: t.intersection_size,
      genes: (t.intersections || []).map((ev, i) => (ev && ev.length ? deEnsg[ensgs[i]] || ensgs[i] : null)).filter(Boolean),
    }));
    return json({ terminos, version: datos?.meta?.version || null });
  });
}

async function consultarDgidb(genes, consulta) {
  const r = await fetch(DGIDB, {
    method: "POST",
    headers: { "content-type": "application/json", "user-agent": "biological-networks-web" },
    body: JSON.stringify({ query: consulta, variables: { genes } }),
  });
  if (!r.ok) throw new Error(`DGIdb respondió ${r.status}`);
  const datos = await r.json();
  if (datos.errors?.length) throw new Error(datos.errors[0].message || "error de DGIdb");
  return datos.data.genes.nodes;
}

async function farmacos(request, ctx) {
  const { genes } = await leerGenes(request);
  const clave = "dg/" + (await huella(genes.join(",")));
  return conCache(ctx, clave, async () => {
    let nodos;
    try {
      nodos = await consultarDgidb(genes, CONSULTA_DGIDB);
    } catch {
      try {
        nodos = await consultarDgidb(genes, CONSULTA_DGIDB_MIN);
      } catch (e) {
        return json({ error: e.message }, 502);
      }
    }
    const salida = {};
    for (const g of nodos) {
      const porFarmaco = new Map();
      for (const it of g.interactions || []) {
        const nombre = it.drug?.name;
        if (!nombre) continue;
        const previo = porFarmaco.get(nombre);
        const tipos = (it.interactionTypes || []).map(t => t.type).filter(Boolean);
        if (previo) {
          previo.tipos = [...new Set([...previo.tipos, ...tipos])];
          previo.puntaje = Math.max(previo.puntaje, it.interactionScore || 0);
        } else {
          porFarmaco.set(nombre, {
            farmaco: nombre,
            id: it.drug.conceptId || null,
            aprobado: !!it.drug.approved,
            tipos,
            puntaje: it.interactionScore || 0,
            pmids: (it.publications || []).length,
          });
        }
      }
      salida[g.name] = {
        nombre_largo: g.longName || null,
        categorias: (g.geneCategories || []).map(c => c.name),
        farmacos: [...porFarmaco.values()].sort((a, b) => (b.aprobado - a.aprobado) || (b.puntaje - a.puntaje)),
      };
    }
    return json({ genes: salida });
  });
}

export default {
  async fetch(request, env, ctx) {
    const url = new URL(request.url);
    if (url.pathname.startsWith("/api/")) {
      if (request.method !== "POST") return json({ error: "Usa POST" }, 405);
      try {
        if (url.pathname === "/api/enriquecer") return await enriquecer(request, ctx);
        if (url.pathname === "/api/farmacos") return await farmacos(request, ctx);
        return json({ error: "Ruta desconocida" }, 404);
      } catch (e) {
        return json({ error: e.message }, 400);
      }
    }
    return env.ASSETS.fetch(request);
  },
};

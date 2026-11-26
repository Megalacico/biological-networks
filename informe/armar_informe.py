import copy
import os
import re
import subprocess

import docx
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt

AQUI = os.path.dirname(os.path.abspath(__file__))
PLANTILLA = os.path.join(AQUI, "plantilla.docx")
SALIDA_DIR = os.path.join(AQUI, "salida")
NOMBRE = "TrabajoFinal_1ACC0247_2026-20_Informe_U202510891_Silva.docx"
SALIDA = os.path.join(SALIDA_DIR, NOMBRE)
URL_WEB = "https://biological-networks.plkmts62.workers.dev"
FUENTE = "Times New Roman"
TAM = 10.5
TAM_TABLA = 8.5


def fig(nombre):
    return os.path.join(AQUI, "figuras", nombre)


def quitar_ids(el):
    for e in el.iter():
        for a in list(e.attrib):
            if a.endswith("}paraId") or a.endswith("}textId"):
                del e.attrib[a]


def construir(paginas):
    d = docx.Document(PLANTILLA)
    body = d.element.body
    hijos = list(body)
    sect = hijos[-1]
    plant_h1 = copy.deepcopy(hijos[63])
    plant_h2 = copy.deepcopy(hijos[70])
    plant_h1p = copy.deepcopy(hijos[98])
    sdt = hijos[35]
    for el in hijos[63:-1]:
        body.remove(el)

    for p in d.paragraphs:
        if p.text.startswith("Sección:"):
            for r in p.runs[1:]:
                r.text = ""
            p.runs[0].text = "Sección: 13988"
        elif p.text.startswith("[Nombres y Apellidos del Profesor]"):
            p.runs[0].text = "Robert Ernesto Zubieta Cárdenas"
    integrantes = [("u202511228", "Diego Fernandez"), ("U20251E174", "Joshua Rossel"),
                   ("U202510891", "Matt Silva")]
    for fila, (cod, nom) in zip(d.tables[0].rows[1:], integrantes):
        for celda, txt in zip(fila.cells, (cod, nom)):
            p = celda.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            r = p.add_run(txt)
            r.font.name = FUENTE
            r.font.size = Pt(11)

    estado = {"n": 0, "figs": 0, "tabs": 0}
    indice = []

    def anexar(el):
        sect.addprevious(el)

    def runs(p, texto, size=TAM, italic=False):
        for k, trozo in enumerate(re.split(r"\*\*", texto)):
            if not trozo:
                continue
            r = p.add_run(trozo)
            r.font.name = FUENTE
            r._element.rPr.rFonts.set(qn("w:eastAsia"), FUENTE)
            r.font.size = Pt(size)
            r.bold = (k % 2 == 1)
            r.italic = italic

    def par(texto, size=TAM, align="both", italic=False, despues=4, antes=0, keep=False,
            sangria=None, cuelga=None):
        p = d.add_paragraph()
        sect.addprevious(p._element)
        p.alignment = {"both": WD_ALIGN_PARAGRAPH.JUSTIFY, "center": WD_ALIGN_PARAGRAPH.CENTER,
                       "left": WD_ALIGN_PARAGRAPH.LEFT}[align]
        pf = p.paragraph_format
        pf.space_after = Pt(despues)
        pf.space_before = Pt(antes)
        pf.keep_with_next = keep
        if sangria is not None:
            pf.left_indent = Cm(sangria)
        if cuelga is not None:
            pf.first_line_indent = Cm(-cuelga)
        runs(p, texto, size, italic)
        return p

    def vineta(texto, size=TAM):
        return par("•\t" + texto, size=size, sangria=1.0, cuelga=0.5, despues=2)

    def etiqueta(texto):
        return par("**" + texto + "**", align="left", despues=2, antes=3, keep=True)

    def ecuacion(texto):
        return par(texto, align="center", italic=True, despues=3)

    def heading(nivel, titulo):
        estado["n"] += 1
        n = estado["n"]
        el = copy.deepcopy({1: plant_h1, 2: plant_h2, 0: plant_h1p}[nivel])
        quitar_ids(el)
        for t in el.iter(qn("w:t")):
            t.text = titulo
        bs = el.find(".//" + qn("w:bookmarkStart"))
        be = el.find(".//" + qn("w:bookmarkEnd"))
        nombre = "_Toc9000%02d" % n
        bs.set(qn("w:id"), str(500 + n))
        bs.set(qn("w:name"), nombre)
        be.set(qn("w:id"), str(500 + n))
        pPr = el.find(qn("w:pPr"))
        pPr.insert(1, OxmlElement("w:keepNext"))
        sp = OxmlElement("w:spacing")
        sp.set(qn("w:before"), "120" if nivel == 2 else "200")
        sp.set(qn("w:after"), "60")
        pPr.append(sp)
        anexar(el)
        indice.append((nivel, titulo, nombre))

    def figura(archivo, ancho, pie):
        estado["figs"] += 1
        d.add_picture(fig(archivo), width=Cm(ancho))
        p = d.paragraphs[-1]
        sect.addprevious(p._element)
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.keep_with_next = True
        p.paragraph_format.space_after = Pt(1)
        p.paragraph_format.space_before = Pt(3)
        par("**Figura %d.** %s" % (estado["figs"], pie), size=9, align="center", despues=5)

    def cuadro(filas, anchos, pie=None, tam=TAM_TABLA, cabecera=True):
        if pie:
            estado["tabs"] += 1
            par("**Tabla %d.** %s" % (estado["tabs"], pie), size=9, align="left", despues=2, antes=3,
                keep=True)
        t = d.add_table(rows=len(filas), cols=len(anchos))
        sect.addprevious(t._tbl)
        t.autofit = False
        for j, a in enumerate(anchos):
            t.columns[j].width = Cm(a)
        tblPr = t._tbl.tblPr
        bordes = OxmlElement("w:tblBorders")
        for lado in ("top", "left", "bottom", "right", "insideH", "insideV"):
            b = OxmlElement("w:" + lado)
            b.set(qn("w:val"), "single")
            b.set(qn("w:sz"), "4")
            b.set(qn("w:color"), "7F7F7F")
            bordes.append(b)
        tblPr.append(bordes)
        lay = OxmlElement("w:tblLayout")
        lay.set(qn("w:type"), "fixed")
        tblPr.append(lay)
        for i, fila in enumerate(filas):
            for j, txt in enumerate(fila):
                c = t.cell(i, j)
                c.width = Cm(anchos[j])
                p = c.paragraphs[0]
                p.paragraph_format.space_after = Pt(1)
                p.paragraph_format.space_before = Pt(1)
                p.alignment = WD_ALIGN_PARAGRAPH.LEFT
                runs(p, ("**%s**" % txt) if (cabecera and i == 0) else txt, size=tam)
                if cabecera and i == 0:
                    sh = OxmlElement("w:shd")
                    sh.set(qn("w:val"), "clear")
                    sh.set(qn("w:fill"), "D9D9D9")
                    c._tc.get_or_add_tcPr().append(sh)
            if cabecera and i == 0:
                t.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))
        par("", size=3, despues=3)
        return t

    # ======================= 1. PROBLEMA =======================
    heading(1, "Descripción del problema")
    heading(2, "1.1. Contexto del problema")
    par("Las proteínas casi nunca actúan solas: los procesos de la célula dependen de que unas se unan, "
        "se activen o se regulen entre sí. El conjunto de estas interacciones se estudia como una red, en "
        "la que cada proteína es un nodo y cada interacción una arista (Vidal, Cusick y Barabási, 2011). "
        "Esta mirada es la base de la medicina de redes, que explica enfermedades por la forma en que se "
        "conectan las proteínas y no solo por cada proteína aislada (Barabási, Gulbahce y Loscalzo, 2011).")
    par("STRING es una de las bases públicas más usadas para consultar estas redes. A cada interacción le "
        "asigna un puntaje de confianza de 0 a 1000 que resume la evidencia disponible (experimentos, bases "
        "curadas, minería de literatura, coexpresión, entre otras), y trata como de alta confianza a las de 700 "
        "o más (Szklarczyk et al., 2023). El caso asignado al grupo es el análisis de redes biológicas. "
        "Trabajamos con tres temas de la biología humana, uno por integrante: cáncer y ciclo celular, "
        "metabolismo y sistema inmune. La red resultante tiene 1500 proteínas y 31 031 interacciones, demasiadas "
        "para revisarlas a mano. Tampoco basta con dibujarla: las líneas se amontonan y no se distingue qué "
        "camino entre dos proteínas es más sólido.")
    heading(2, "1.2. Definición del problema")
    par("Dada una red de 1500 proteínas humanas cuyas interacciones tienen un puntaje de confianza, el trabajo "
        "responde tres preguntas:", despues=2, keep=True)
    vineta("**Ruta más confiable.** Dadas dos proteínas cualesquiera, ¿cuál es la cadena de interacciones que "
           "las conecta con mayor confianza? Por ejemplo, entre TP53 (cáncer) e INS (metabolismo).")
    vineta("**Módulos.** ¿Qué grupos de proteínas siguen conectados cuando solo se aceptan interacciones muy "
           "confiables?")
    vineta("**Esqueleto y puentes.** ¿Qué interacciones, las más confiables, bastan para mantener conectadas a "
           "las 1500 proteínas y cuántas de ellas cruzan de un tema a otro? Las proteínas con más interacciones "
           "hacia otros temas se reportan como proteínas puente.")
    par("La confianza de una cadena no se mide con el número de pasos: una ruta corta puede apoyarse en una "
        "interacción débil y otra más larga puede ser mucho más sólida. Por eso el problema es de "
        "optimización sobre un grafo ponderado y no solo de alcanzabilidad.", antes=2)
    heading(2, "1.3. Cómo las técnicas generan la solución")
    par("El problema se modela como un grafo no dirigido ponderado (sección 3) y cada pregunta se resuelve con "
        "una técnica del curso. La ruta más confiable se obtiene con búsquedas en grafos: costo uniforme y A* "
        "devuelven la ruta de menor costo, donde el costo de una interacción es 1000 menos su puntaje, de modo "
        "que sumar costos equivale a penalizar las interacciones débiles. BFS aporta la ruta con menos pasos "
        "como referencia. Los módulos se obtienen con UFDS: se unen las proteínas que comparten una "
        "interacción con puntaje mayor o igual al umbral y cada conjunto final es un módulo. El esqueleto se "
        "obtiene con Kruskal sobre las interacciones ordenadas de mayor a menor puntaje, usando UFDS para no "
        "formar ciclos.")

    # ======================= 2. DATASET =======================
    heading(1, "Descripción del Conjunto de Datos (Dataset)")
    par("El conjunto de datos describe la red de 1500 proteínas humanas (500 por integrante) en tres archivos: "
        "nodos.csv, aristas.csv y layout.csv. Esta sección explica de dónde salen, qué contiene cada atributo y "
        "para qué se usa en los cálculos.")
    heading(2, "2.1. Origen de los Datos:")
    par("Los datos provienen de STRING v12.5 para Homo sapiens (especie 9606), de los archivos protein.links y "
        "protein.info publicados en stringdb-static.org. Se conservaron solo las interacciones con puntaje de "
        "700 o más. Cada integrante eligió un tema y 24 proteínas conocidas del tema como semillas, por ejemplo "
        "TP53, BRCA1 y EGFR en cáncer; INS, INSR y PPARG en metabolismo; IL6, TNF y STAT3 en sistema inmune. El "
        "conjunto se amplió por turnos agregando en cada turno la proteína vecina más conectada al grupo, "
        "ponderada por la raíz de su número de vecinos para que los nodos muy conectados no copen los lugares, "
        "hasta llegar a 500 por tema. Cada proteína pertenece a un solo tema. Se excluyeron histonas, proteínas "
        "ribosomales y ubiquitina porque se conectan con casi todo y llenaban la red de aristas que no distinguen "
        "entre temas.")
    heading(2, "2.2. Motivo del Análisis:")
    par("El enunciado pide al menos 1500 nodos, 500 por integrante. Elegimos tres temas que se tocan en la "
        "práctica: comparten vías de señalización, como PI3K–AKT, que interviene en cáncer y en la señal de la "
        "insulina. Eso hace que existan interacciones entre temas (2195 en la red, 7,1 %) y que tenga sentido "
        "buscar caminos y proteínas puente. Además, 614 proteínas (41 %) tienen al menos una interacción con "
        "otro tema.")
    heading(2, "2.3. Relación con grafos:")
    par("Cada **nodo** es una proteína (1500). Cada **arista** es una interacción de STRING con puntaje de 700 o "
        "más (31 031) y no tiene dirección, porque STRING reporta asociaciones simétricas. El **peso** de la "
        "arista es el puntaje, entre 700 y 999. El grafo es conexo (un solo componente, sin nodos aislados), "
        "tiene densidad 0,0276, grado promedio 41,4 y diámetro 6. Se guarda como **lista de adyacencia**: 62 062 "
        "entradas (cada arista se guarda en ambos sentidos) frente a los 2,25 millones de casillas de una matriz "
        "de 1500 × 1500, de las cuales solo el 2,8 % estaría ocupado. Así, recorrer los vecinos de una proteína "
        "cuesta su grado y no 1500 (Cormen et al., 2022).")
    figura("fig_red.png", 8.4, "Red completa. Cada punto es una proteína, coloreada por tema; las líneas son "
           "interacciones con puntaje de 950 o más.")
    heading(2, "2.4. Atributos y estadísticas del dataset")
    cuadro([
        ["Archivo", "Atributo", "Qué contiene", "Para qué se usa"],
        ["nodos.csv", "id_string", "Identificador de STRING (ENSP…)", "Clave única; permite volver a la fuente"],
        ["", "nombre", "Símbolo de la proteína (TP53, INS…)", "Etiqueta del nodo y lo que escribe el usuario; "
         "se traduce a un índice numérico para los algoritmos"],
        ["", "tema", "Cáncer y ciclo celular, Metabolismo o Sistema inmune", "Colorea el grafo y decide si una "
         "interacción cruza de tema"],
        ["", "integrante", "Responsable del tema", "Garantiza 500 nodos por integrante; no entra en los cálculos"],
        ["", "grado", "Número de interacciones de la proteína", "Identifica proteínas muy conectadas; se muestra "
         "al pasar el cursor"],
        ["", "descripcion", "Anotación de STRING (hasta 120 caracteres)", "Ayuda a interpretar el resultado "
         "biológico; no entra en los cálculos"],
        ["aristas.csv", "origen, destino", "Nombres de las dos proteínas", "Definen la arista; se traducen a "
         "índices"],
        ["", "puntaje", "Confianza de STRING, 700 a 999", "Es el peso: da el costo 1000 − puntaje en las "
         "búsquedas, el orden de Kruskal y el umbral de UFDS"],
        ["", "tipo", "interna o entre_temas", "Marca las interacciones que cruzan de tema; se usa para contar "
         "cruces, proteínas puente y aristas rojas del árbol"],
        ["layout.csv", "nombre, x, y", "Posición de cada nodo en el dibujo", "Solo visual; no entra en los cálculos"],
    ], [1.9, 2.3, 5.0, 6.7], pie="Atributos del dataset y su papel en el modelo.")
    cuadro([
        ["Medida", "Valor"],
        ["Nodos / aristas", "1500 (500 por tema) / 31 031"],
        ["Aristas internas / entre temas", "28 836 (92,9 %) / 2195 (7,1 %): cáncer–metabolismo 217, "
         "cáncer–inmune 1055, metabolismo–inmune 923"],
        ["Grado (promedio, mediana, máximo)", "41,4 · 32 · 244 (IL6). Promedio por tema: cáncer 50,5, "
         "inmune 48,8, metabolismo 24,9"],
        ["Puntaje (Q1, mediana, Q3)", "762 · 854 · 946 (promedio 855)"],
        ["Aristas con puntaje ≥ 800 / 900 / 950 / 990", "19 795 / 12 638 / 7391 / 3712"],
        ["Componentes conexos con umbral 700 / 800 / 900 / 950", "1 / 3 / 36 / 169 (el mayor con 1500 / 1498 / "
         "1461 / 1305 nodos)"],
        ["Diámetro y distancia media", "6 pasos; unos 3 pasos en promedio (muestra de 200 orígenes)"],
    ], [5.8, 10.1], pie="Estadísticas del grafo.")
    figura("fig_dist.png", 10.6, "Distribución del puntaje de las interacciones (izquierda) y del grado de las "
           "proteínas por tema (derecha). Metabolismo es el tema menos conectado.")

    # ======================= 3. PROPUESTA =======================
    heading(1, "Propuesta")
    heading(2, "3.1. Objetivo de la propuesta")
    par("Desarrollar una aplicación web interactiva que, sobre la red de 1500 proteínas, permita encontrar la "
        "ruta de interacción más confiable entre dos proteínas cualesquiera, identificar módulos de proteínas "
        "conectadas con alta confianza según un umbral, y obtener el árbol de máxima confianza junto con las "
        "proteínas puente entre temas.")
    heading(2, "3.2. Grafo implementado y técnicas utilizadas")
    par("El grafo implementado es G = (V, E, w) con |V| = 1500, |E| = 31 031 y w: E → {700, …, 999}. Con él se "
        "definen las tres preguntas del problema:", despues=2, keep=True)
    ecuacion("c(u, v) = 1000 − w(u, v), con 1 ≤ c(u, v) ≤ 300")
    ecuacion("C(P) = Σ c(vᵢ₋₁, vᵢ) para P = (v₀, …, vₖ);    P* = argmin C(P)")
    ecuacion("E_θ = { e ∈ E : w(e) ≥ θ };    módulos = componentes conexos de (V, E_θ)")
    ecuacion("T* = argmax Σ w(e) sobre los árboles de expansión de G;    |T*| = |V| − 1")
    par("La ruta más confiable P* es la de menor costo total, porque una interacción de puntaje 999 cuesta 1 y una "
        "de 700 cuesta 300. Las técnicas elegidas, todas vistas en el curso, son estas:", antes=2, despues=2,
        keep=True)
    cuadro([
        ["Técnica (semana)", "Para qué se usa", "Complejidad"],
        ["BFS (5)", "Distancia en pasos y heurística de A*", "O(V + E)"],
        ["Costo uniforme (5)", "Ruta más confiable; garantiza el costo mínimo", "O((V + E) log V)"],
        ["A* (5)", "Misma ruta que costo uniforme expandiendo menos nodos", "O((V + E) log V)"],
        ["UFDS (6)", "Módulos según umbral; detección de ciclos en Kruskal", "O(E · α(V)) amortizado"],
        ["Kruskal (9)", "Árbol de máxima confianza", "O(E log E)"],
    ], [3.4, 8.5, 4.0], pie="Técnicas de la propuesta.")
    par("En A* la heurística h(n) es la distancia en pasos hasta el destino, calculada con un BFS desde el destino. "
        "Como cada interacción cuesta al menos 1, h(n) nunca supera el costo real que falta, es decir, es "
        "admisible, y por eso A* devuelve la misma ruta óptima que costo uniforme (Hart, Nilsson y Raphael, "
        "1968). Kruskal es el visto en clase, pero ordena las aristas de mayor a menor puntaje para maximizar la "
        "confianza (Kruskal, 1956). UFDS usa compresión de caminos y unión por rango (Tarjan, 1975).")
    par("**Metodología.** (1) Leer nodos.csv y aristas.csv y construir la lista de adyacencia. (2) Aplicar la "
        "técnica pedida por el usuario sobre el grafo. (3) Mostrar las métricas del resultado y dibujarlo sobre la "
        "red. Cada algoritmo se contrasta con su equivalente de NetworkX para comprobar que es correcto.")
    heading(2, "3.3. Alternativas evaluadas")
    cuadro([
        ["Alternativa", "Por qué no se usa"],
        ["Bellman-Ford", "Sirve cuando hay pesos negativos. Aquí todos los costos son de 1 a 300, y costo uniforme "
         "ya es óptimo y más rápido (O(V·E) frente a O((V+E) log V))."],
        ["Floyd-Warshall", "Calcula todos los pares en O(V³), unos 3,4 mil millones de pasos con 1500 proteínas. "
         "La aplicación solo necesita una ruta por consulta."],
        ["DFS", "No garantiza la ruta de menos pasos ni la de menor costo."],
        ["Prim", "Da un árbol de igual peso total que Kruskal. Se eligió Kruskal porque reutiliza el mismo UFDS "
         "de los módulos."],
        ["Flujo máximo (Edmonds-Karp)", "Se probó con el puntaje como capacidad. Entre dos proteínas el flujo fue "
         "siempre la suma de puntajes de la proteína menos conectada (4 de 4 pares), y entre temas el corte "
         "mínimo rodea al tema más pequeño (metabolismo: 1140 interacciones = 217 + 923). No aporta nada que no "
         "se obtenga sumando puntajes, así que se descartó."],
        ["Fuerza bruta y backtracking", "Enumerar rutas crece de forma exponencial: con grado promedio 41, desde "
         "una sola proteína hay del orden de 41⁶ ≈ 4,7 mil millones de caminos de 6 pasos."],
    ], [3.6, 12.3], pie="Alternativas descartadas y motivo.")

    # ======================= 4. DISEÑO =======================
    heading(1, "Diseño de aplicativo")
    par("El diseño sigue las etapas de la ingeniería de software: análisis de requisitos, diseño de la "
        "arquitectura y de las estructuras de datos, implementación en Python y JavaScript, verificación de cada "
        "algoritmo contra NetworkX y despliegue como sitio web estático. El aplicativo está publicado en "
        + URL_WEB + ".")
    etiqueta("Requisitos del aplicativo:")
    etiqueta("Requisitos funcionales:")
    for t in [
        "RF1. Elegir la proteína de origen y la de destino, escribiendo su nombre (con sugerencias de las 1500) "
        "o haciendo clic en el grafo.",
        "RF2. Elegir el algoritmo de búsqueda: costo uniforme, A* o BFS.",
        "RF3. Mostrar la ruta con sus pasos, costo, puntaje mínimo y promedio, cruces entre temas y nodos "
        "expandidos, y dibujarla sobre la red.",
        "RF4. Calcular los módulos para un umbral de puntaje entre 700 y 990 y colorear los más grandes.",
        "RF5. Calcular el árbol de máxima confianza y resaltar las aristas que cruzan de tema.",
        "RF6. Listar las proteínas puente, ordenadas por interacciones hacia otros temas.",
        "RF7. Mostrar nombre, tema y grado de una proteína al pasar el cursor, con zoom y arrastre del grafo.",
    ]:
        vineta(t, size=10)
    etiqueta("Requisitos no funcionales:")
    for t in [
        "RNF1. Ejecutarse en el navegador sin instalar nada: Python corre con Pyodide y los datos no se envían a "
        "ningún servidor de cálculo.",
        "RNF2. Responder cada consulta en menos de un segundo, tras una carga inicial de unos segundos.",
        "RNF3. Mantener los algoritmos separados de la interfaz, para probarlos por separado con NetworkX.",
        "RNF4. Usar los algoritmos y el estilo de código vistos en el curso, de modo que cada integrante pueda "
        "explicarlos.",
        "RNF5. Publicarse como sitio estático en Cloudflare Workers, actualizado desde un repositorio de GitHub.",
    ]:
        vineta(t, size=10)
    etiqueta("Arquitectura:")
    par("La aplicación tiene tres capas. La interfaz (HTML, CSS y JavaScript) dibuja el grafo y recibe los clics. "
        "El puente (api_web.py) recibe cada consulta, llama al algoritmo y devuelve el resultado en JSON. Los "
        "algoritmos (redes.py) están escritos en Python y son los que se prueban fuera del navegador.")
    figura("fig_arq.png", 9.6, "Arquitectura del aplicativo.")
    etiqueta("Estructuras de datos y algoritmos:")
    par("La clase Red guarda la lista de adyacencia adj (una lista de pares (vecino, puntaje) por proteína), la "
        "lista de aristas que ordena Kruskal y los diccionarios v_to_idx e idx_to_v que traducen nombres a "
        "índices, igual que en el notebook de Kruskal del curso. UFDS usa los arreglos parent y rank. Las "
        "búsquedas usan una cola de prioridad (heapq) y BFS una cola doble (deque). La memoria es O(V + E).")
    etiqueta("Diseño de Interfaz de usuario:")
    par("La página tiene cuatro pestañas con el grafo a la derecha: **Ruta más confiable** (formulario y "
        "resultados), **Módulos (UFDS)** (control deslizante del umbral), **Árbol de máxima confianza** y "
        "**Proteínas puente** (tabla). Cada proteína se colorea por tema.", keep=True)
    figura("captura_web.png", 10.4, "Pestaña de ruta más confiable con el resultado de TP53 a INS.")

    # ======================= 5. VALIDACIÓN =======================
    heading(1, "Validación de datos y pruebas")
    par("Se validó cada algoritmo contra la implementación equivalente de NetworkX y se midió su comportamiento "
        "en 200 pares de proteínas elegidos al azar (semilla 2026; 139 pares cruzan de tema). Todo se reproduce "
        "con pruebas.py y experimentos.py.")
    heading(2, "5.1. Entradas y salidas del aplicativo")
    cuadro([
        ["Función", "Entrada", "Salida"],
        ["Ruta más confiable", "Proteína de origen, proteína de destino y algoritmo (costo uniforme, A* o BFS)",
         "Proteínas de la ruta con el puntaje de cada salto; pasos, costo, puntaje mínimo y promedio, cruces "
         "entre temas, nodos expandidos y tiempo; ruta dibujada en la red"],
        ["Módulos", "Umbral de puntaje de 700 a 990", "Número de módulos, tamaño de los diez mayores y los ocho "
         "mayores coloreados"],
        ["Árbol de máxima confianza", "Ninguna", "1499 aristas, peso total, puntaje promedio y aristas entre temas "
         "(en rojo)"],
        ["Proteínas puente", "Ninguna", "Tabla de 25 proteínas con sus interacciones hacia otros temas y su grado"],
        ["Entradas inválidas", "Misma proteína como origen y destino, o un nombre que no está en la lista",
         "Mensajes «Origen y destino son la misma proteína.» y «Elige proteínas válidas de la lista.»; no se "
         "calcula nada"],
    ], [3.0, 5.4, 7.5], pie="Entradas y salidas de cada función.")
    heading(2, "5.2. Pruebas de corrección")
    cuadro([
        ["Algoritmo", "Prueba", "Resultado"],
        ["Costo uniforme y A*", "Costo de la ruta frente al Dijkstra de NetworkX con el mismo costo, en 200 pares",
         "Coinciden en 200 de 200"],
        ["BFS", "Pasos frente a shortest_path_length en 200 pares y todas las distancias desde 5 orígenes",
         "200 de 200 pares; 5 de 5 orígenes iguales"],
        ["UFDS", "Número y tamaño de los componentes frente a NetworkX con umbrales 700, 800, 900 y 950",
         "Iguales en los 4 umbrales (1, 3, 36 y 169 módulos)"],
        ["Kruskal", "Peso del árbol frente a maximum_spanning_tree de NetworkX",
         "1 475 708 en ambos; 1499 aristas"],
    ], [3.0, 8.4, 4.5], pie="Pruebas de corrección frente a NetworkX.")
    heading(2, "5.3. Resultados e interpretación")
    cuadro([
        ["Par", "Ruta más confiable (pasos · costo · mínimo)", "Ruta con menos pasos (pasos · costo · mínimo)",
         "Nodos expandidos UCS / A*"],
        ["TP53 → INS", "3 · 3 · 999", "1 · 177 · 823", "158 / 42"],
        ["BRCA1 → LEP", "6 · 7 · 998", "2 · 183 · 818", "651 / 526"],
        ["IL6 → PPARG", "3 · 4 · 998", "1 · 181 · 819", "32 / 16"],
        ["CD4 → HMGCR", "12 · 47 · 974", "2 · 491 · 712", "1130 / 1121"],
    ], [2.8, 5.0, 5.0, 3.1], pie="Cuatro pares de ejemplo.")
    par("TP53 e INS tienen una interacción directa, pero su puntaje es 823; la ruta más confiable da un rodeo de "
        "tres pasos (TP53, MDM2, IGF1R, INS) por interacciones de 999, con costo 3 frente a 177. El caso extremo "
        "es CD4 a HMGCR: la ruta más confiable usa 12 pasos con interacciones de 974 o más, mientras que la de "
        "menos pasos tiene 2 pero incluye una interacción de 712.")
    par("**Confianza frente a pasos.** En los 200 pares, la ruta con menos pasos tiene un costo promedio de 479,0 "
        "frente a 50,6 de la ruta más confiable (9,5 veces más) y un puntaje mínimo promedio de 761,5 frente a "
        "969,1. En 197 pares la ruta BFS es menos confiable y en 193 la ruta más confiable usa más pasos (7,5 de "
        "media frente a 3,0, hasta 17). Acortar el camino obliga a pasar por interacciones débiles, así que "
        "contar pasos no mide confianza. Las rutas entre temas distintos son más largas (8,2 pasos frente a "
        "6,1) y algo más costosas (53,8 frente a 43,1).")
    par("**A* frente a costo uniforme.** A* devolvió el mismo costo en los 200 pares y nunca expandió más nodos: "
        "612 en promedio frente a 740 (17,3 % menos). Pero no fue más rápido: la mediana fue 13,6 ms frente a "
        "9,9 ms, porque primero debe hacer un BFS desde el destino para construir la heurística. Esa heurística "
        "subestima mucho el costo real (7,5 pasos de media contra un costo de 50,6), por eso el ahorro es "
        "moderado y en muchos pares A* queda casi sobre la diagonal de la Figura 5.")
    figura("fig_validacion.png", 11.0, "Puntaje de la interacción más débil de la ruta (izquierda) y nodos "
           "expandidos por A* frente a costo uniforme (derecha), en 200 pares.")
    par("**Módulos, árbol y puentes.** Con umbral 900 la red se divide en 36 módulos, pero uno concentra 1461 de "
        "las 1500 proteínas (97 %); con 950 hay 169 y el mayor tiene 1305. Los demás tienen 4 proteínas o menos, "
        "así que el umbral separa poco: la red es muy cohesionada. El árbol de máxima confianza pesa 1 475 708, "
        "con puntaje promedio 984,5, pero su arista más débil es de 748: conectar todas las proteínas exige "
        "usar interacciones cercanas al mínimo. De sus 1499 aristas, 88 (5,9 %) cruzan de tema, algo menos que "
        "el 7,1 % de toda la red. Las proteínas puente son PIK3CA (179 de sus 200 interacciones van a otros "
        "temas), EGFR (157 de 179), ERBB2 y AKT1 en cáncer, e INS e INSR en metabolismo.")
    par("**Tiempos.** La mediana por consulta fue 9,9 ms con costo uniforme, 13,6 ms con A* y 6,4 ms con BFS; "
        "los módulos tardaron entre 3 y 9 ms y Kruskal 17 ms en Python. En el navegador con Pyodide se midieron "
        "entre 10 y 30 ms, por lo que se cumple el requisito de responder en menos de un segundo.")
    heading(2, "5.4. Limitaciones")
    par("El costo 1000 − puntaje es lineal y no equivale a una probabilidad: si la confianza de una cadena fuera "
        "el producto de las confianzas de sus interacciones, el costo adecuado sería −log(puntaje/1000) y la ruta "
        "óptima podría cambiar. Además, hay muchos empates (3712 interacciones con 990 o más), por lo que varias "
        "rutas pueden tener el mismo costo y la aplicación muestra solo una, y la red es un subconjunto de la red "
        "humana completa.")

    # ======================= 6. CONCLUSIONES =======================
    heading(1, "Conclusiones")
    par("(1) La ruta más confiable no coincide con la más corta: en 200 pares al azar, la ruta con menos pasos "
        "tuvo un costo 9,5 veces mayor y un puntaje mínimo de 761 frente a 969, de modo que costo uniforme y A* "
        "con costo 1000 − puntaje responden la pregunta de confianza y BFS no. (2) A* devolvió el mismo costo que "
        "costo uniforme en los 200 pares y expandió 17 % menos nodos, aunque con la heurística de pasos no fue "
        "más rápido (13,6 frente a 9,9 ms), así que su ventaja es pequeña en una red de este tamaño. (3) La red "
        "es muy cohesionada: con umbral 900 el 97 % de las proteínas queda en un solo módulo, y el árbol de "
        "máxima confianza usa solo 88 aristas entre temas, con PIK3CA, EGFR, ERBB2 y AKT1 como principales "
        "puentes. Las cinco técnicas (BFS, costo uniforme, A*, UFDS y Kruskal) coincidieron con NetworkX en todas "
        "las pruebas y respondieron en menos de 35 ms. Como trabajo futuro queda usar −log(puntaje/1000) como "
        "costo para tratar la confianza como probabilidad, mejorar la heurística de A* (por ejemplo con "
        "distancias a proteínas de referencia), ampliar la red a más proteínas y buscar módulos con otros "
        "criterios, porque el umbral separa poco.")

    heading(0, "Referencias")
    refs = [
        "Barabási, A.-L., Gulbahce, N. y Loscalzo, J. (2011). Network medicine: a network-based approach to "
        "human disease. Nature Reviews Genetics, 12(1), 56–68.",
        "Cormen, T. H., Leiserson, C. E., Rivest, R. L. y Stein, C. (2022). Introduction to Algorithms (4.ª "
        "ed.). MIT Press.",
        "Hart, P. E., Nilsson, N. J. y Raphael, B. (1968). A formal basis for the heuristic determination of "
        "minimum cost paths. IEEE Transactions on Systems Science and Cybernetics, 4(2), 100–107.",
        "Kruskal, J. B. (1956). On the shortest spanning subtree of a graph and the traveling salesman problem. "
        "Proceedings of the American Mathematical Society, 7(1), 48–50.",
        "Pyodide Development Team (2024). Pyodide (v0.26) [Software]. https://pyodide.org",
        "Szklarczyk, D., Kirsch, R., Koutrouli, M., et al. (2023). The STRING database in 2023: protein–protein "
        "association networks and functional enrichment analyses for any sequenced genome of interest. Nucleic "
        "Acids Research, 51(D1), D638–D646.",
        "Tarjan, R. E. (1975). Efficiency of a good but not linear set union algorithm. Journal of the ACM, "
        "22(2), 215–225.",
        "Universidad Peruana de Ciencias Aplicadas (2026). Notebooks y scripts de las semanas 4, 5, 6 y 9 "
        "[Material de clase]. 1ACC0247 Complejidad Algorítmica, Aula Virtual.",
        "Vidal, M., Cusick, M. E. y Barabási, A.-L. (2011). Interactome networks and human disease. Cell, "
        "144(6), 986–998.",
    ]
    for r in refs:
        par(r, size=9.5, despues=2, sangria=1.0, cuelga=1.0)

    sdt_content = sdt.find(qn("w:sdtContent"))
    ps = list(sdt.iter(qn("w:p")))
    t_primero = copy.deepcopy(ps[0])
    t_l1 = copy.deepcopy(ps[1])
    t_l2 = copy.deepcopy(ps[2])
    t_plano = copy.deepcopy(ps[10])
    ultimo = ps[-1]
    for p in ps[:-1]:
        p.getparent().remove(p)
    n1 = 0
    primero = True
    for nivel, titulo, ancla in indice:
        pag = str(paginas.get(titulo, 3)) if paginas else "3"
        if nivel == 1:
            n1 += 1
            plantilla = t_primero if primero else t_l1
        elif nivel == 2:
            plantilla = t_l2
        else:
            plantilla = t_plano
        primero = False
        el = copy.deepcopy(plantilla)
        quitar_ids(el)
        h = el.find(qn("w:hyperlink"))
        h.set(qn("w:anchor"), ancla)
        ts = list(h.iter(qn("w:t")))
        if nivel == 1:
            ts[0].text = "%d." % n1
            ts[1].text = titulo
        else:
            ts[0].text = titulo
        ts[-1].text = pag
        for it in el.iter(qn("w:instrText")):
            if "PAGEREF" in (it.text or ""):
                it.text = " PAGEREF %s \\h " % ancla
        ultimo.addprevious(el)
    return d, indice


def paginas_de(pdf, indice):
    info = subprocess.run(["pdfinfo", pdf], capture_output=True, text=True).stdout
    n = int(re.search(r"Pages:\s+(\d+)", info).group(1))
    textos = [subprocess.run(["pdftotext", "-f", str(i), "-l", str(i), "-layout", pdf, "-"],
                             capture_output=True, text=True).stdout for i in range(1, n + 1)]
    res = {}
    for nivel, titulo, _ in indice:
        patron = re.compile(r"^\s*(\d+\.\s+)?" + re.escape(titulo) + r"\s*$", re.M | re.I)
        for i in range(2, n):
            if patron.search(textos[i]):
                res[titulo] = i + 1
                break
    return res, n


def render(docx_path, salida):
    subprocess.run(["soffice", "--headless", "--convert-to", "pdf", "--outdir", salida, docx_path],
                   capture_output=True)
    return os.path.join(salida, os.path.basename(docx_path).replace(".docx", ".pdf"))


if __name__ == "__main__":
    import sys
    tmp = sys.argv[1] if len(sys.argv) > 1 else AQUI
    os.makedirs(SALIDA_DIR, exist_ok=True)
    d, indice = construir(None)
    d.save(SALIDA)
    pdf = render(SALIDA, tmp)
    paginas, n = paginas_de(pdf, indice)
    d, indice = construir(paginas)
    d.save(SALIDA)
    pdf = render(SALIDA, tmp)
    paginas2, n = paginas_de(pdf, indice)
    print("paginas totales", n, "| indice estable:", paginas == paginas2)
    print(paginas2)

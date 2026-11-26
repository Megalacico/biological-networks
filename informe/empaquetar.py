import os
import shutil
import subprocess
import sys

BASE = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(BASE, ".."))
CODIGO = "U202510891"
APELLIDO = "Silva"
NOMBRE = "TrabajoFinal_1ACC0247_2026-20_%s_%s" % (CODIGO, APELLIDO)
DESTINO = os.path.join(RAIZ, "Entrega_Hito3")
CARPETA = os.path.join(DESTINO, NOMBRE)

subprocess.run([sys.executable, os.path.join(RAIZ, "Código fuente", "preparar_web.py")], check=True)

shutil.rmtree(DESTINO, ignore_errors=True)
os.makedirs(CARPETA)
shutil.copytree(os.path.join(RAIZ, "Código fuente"), os.path.join(CARPETA, "Código fuente"),
                ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".ipynb_checkpoints", "*.ipynb"))
shutil.copytree(os.path.join(RAIZ, "Dataset"), os.path.join(CARPETA, "Dataset"))
shutil.copy(os.path.join(BASE, "salida", "TrabajoFinal_1ACC0247_2026-20_Informe_%s_%s.docx" % (CODIGO, APELLIDO)),
            CARPETA)
with open(os.path.join(CARPETA, "Link_Video_Exposicion.txt"), "w", encoding="utf-8") as f:
    f.write("PENDIENTE: reemplazar esta línea por el link del video de la exposición "
            "(12 minutos, 4 por integrante).\n")
with open(os.path.join(CARPETA, "Código fuente", "LEEME.txt"), "w", encoding="utf-8") as f:
    f.write("""Red de interacción de proteínas humanas (STRING v12.5) - Complejidad Algorítmica 2026-20

Aplicativo (interfaz gráfica): página web publicada en
  https://biological-networks.plkmts62.workers.dev

Para abrirla en el computador (necesita Python 3):
  python3 -m http.server 8765 --directory web
  y abrir http://localhost:8765 en el navegador. Necesita internet para cargar Pyodide.

Archivos:
  redes.py            algoritmos: lista de adyacencia, BFS, costo uniforme y A*, UFDS, Kruskal
  api_web.py          puente entre la página y los algoritmos
  web/                interfaz (index.html, style.css, app.js) y copia de redes.py, api_web.py y los datos
  pruebas.py          compara los algoritmos con NetworkX (pip install networkx)
  experimentos.py     200 pares al azar: validación y tiempos (pip install networkx)
  generar_layout.py   calcula las posiciones del dibujo (layout.csv)
  preparar_web.py     copia el código y los datos a web/ después de cualquier cambio

Los datos están en la carpeta Dataset, al mismo nivel que Código fuente.
""")
shutil.make_archive(os.path.join(DESTINO, NOMBRE), "zip", DESTINO, NOMBRE)
print("listo:", os.path.join(DESTINO, NOMBRE + ".zip"))

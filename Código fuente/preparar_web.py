import os
import shutil

BASE = os.path.dirname(os.path.abspath(__file__))
WEB = os.path.join(BASE, "web")
DATASET = os.path.join(BASE, "..", "Dataset")

os.makedirs(os.path.join(WEB, "py"), exist_ok=True)
os.makedirs(os.path.join(WEB, "data"), exist_ok=True)
for f in ("redes.py", "api_web.py"):
    shutil.copy(os.path.join(BASE, f), os.path.join(WEB, "py", f))
for f in ("nodos.csv", "aristas.csv", "layout.csv"):
    shutil.copy(os.path.join(DATASET, f), os.path.join(WEB, "data", f))
print("web/ lista para publicar")

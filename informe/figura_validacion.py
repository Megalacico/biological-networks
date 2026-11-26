import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AQUI = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False})
filas = list(csv.DictReader(open(os.path.join(AQUI, "pares.csv"), encoding="utf-8")))
f = lambda k: [float(x[k]) for x in filas]

fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7))
bins = range(700, 1001, 20)
axs[0].hist(f("min_bfs"), bins=bins, color="#e09f2a", alpha=0.85, label="Ruta con menos pasos (BFS)")
axs[0].hist(f("min_ucs"), bins=bins, color="#2f5bd3", alpha=0.85, label="Ruta más confiable (UCS)")
axs[0].set_xlabel("Puntaje de la interacción más débil de la ruta")
axs[0].set_ylabel("Pares de proteínas")
axs[0].set_title("Confianza de la ruta (200 pares)", fontsize=9)
axs[0].legend(fontsize=7, frameon=False, loc="upper left")

axs[1].scatter(f("e1"), f("e2"), s=9, c="#2f5bd3", alpha=0.6, linewidths=0)
m = max(f("e1"))
axs[1].plot([0, m], [0, m], color="#7f7f7f", lw=1, ls="--")
axs[1].set_xlabel("Nodos expandidos por costo uniforme")
axs[1].set_ylabel("Nodos expandidos por A*")
axs[1].set_title("A* frente a costo uniforme", fontsize=9)
axs[1].text(m * 0.52, m * 0.08, "debajo de la línea:\nA* expande menos", fontsize=7, color="#555")
fig.tight_layout()
fig.savefig(os.path.join(AQUI, "figuras", "fig_validacion.png"), dpi=200)
print("ok")

import csv
import os

import networkx as nx

from redes import Red, CARPETA_DATASET

red = Red()
G = nx.Graph()
G.add_nodes_from(range(red.n))
for u, v, w in red.edges:
    G.add_edge(u, v, weight=(w - 600) / 400)
pos = nx.spring_layout(G, k=0.25, iterations=80, seed=7, weight="weight")
with open(os.path.join(CARPETA_DATASET, "layout.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["nombre", "x", "y"])
    for i in range(red.n):
        w.writerow([red.idx_to_v[i], round(float(pos[i][0]), 5), round(float(pos[i][1]), 5)])
print("layout.csv listo")

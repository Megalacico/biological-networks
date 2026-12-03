# Resultados: Rust vs Python vs NetworkX

Red completa del pipeline (`python -m pipeline todo --tb2`, fuentes por defecto), 2026-12-03, contenedor Linux con 4 hilos.
Generado con `python "Código fuente/comparar_motores.py" datos/red/humana/tb2 --betweenness-exacta`. Rutas: 200 pares al azar (semilla 2026), 20 de ellos también en Python puro.

Red: 19,026 proteínas, 595,375 aristas | carga 1.3 s | hilos Rust: 4 | costo mínimo de arista: 0

| Operación | Rust | Python | NetworkX | Rust vs Python | Rust vs NetworkX | Igual a NetworkX |
|---|---|---|---|---|---|---|
| UCS / Dijkstra (por consulta, mediana) | 4.63 ms | 363.30 ms | 373.29 ms | 78× | 81× | sí |
| A* (por consulta, mediana) | 9.86 ms | 988.39 ms | 376.86 ms | 100× | 38× | sí |
| BFS ruta (por consulta, mediana) | 0.16 ms | 164.77 ms | 0.02 ms | 1060× | 0.1× | sí |
| BFS desde un origen a todos | 5.78 ms | 162.95 ms | 42.28 ms | 28× | 7.3× | sí |
| Kruskal (árbol de máxima confianza) | 8.08 ms | 203.44 ms | 2.08 s | 25× | 257× | sí |
| Módulos UFDS, umbral 700 (134 módulos) | 2.12 ms | 128.35 ms | 86.09 ms | 61× | 41× | sí |
| Módulos UFDS, umbral 900 (1,937 módulos) | 3.10 ms | 105.28 ms | 23.87 ms | 34× | 7.7× | sí |
| Centralidad de grado | 0.49 ms | — | 7.55 ms | — | 15× | sí |
| Betweenness aprox. (200 fuentes) | 479.10 ms | — | 46.32 s | — | 97× | sí |
| Betweenness aprox. por costo (200 fuentes) | 1.09 s | — | 257.47 s | — | 236× | sí |
| Betweenness exacta (todas las fuentes) | 36.05 s | — | — | — | — | — |
| PageRank ponderado | 4.54 ms | — | 1.46 s | — | 322× | sí |
| Louvain ponderado (Rust Q=0.4606, 47 com. / NetworkX Q=0.4602, 45 com.) | 188.10 ms | — | 7.31 s | — | 39× | sí |

Rust da exactamente lo mismo que la versión en Python (rutas, costos, nodos expandidos, árbol y módulos): True {'ucs': True, 'astar': True, 'bfs': True, 'kruskal': True, 'modulos700': True, 'modulos900': True}
Error máximo vs NetworkX: betweenness 8.7e-18, betweenness por costo 1.7e-17, PageRank 3.0e-18
La columna 'Igual a NetworkX' de Louvain compara la modularidad calculada en Rust con la de NetworkX para la misma partición (las particiones de Louvain dependen del orden aleatorio).

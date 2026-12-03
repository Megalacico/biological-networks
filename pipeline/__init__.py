"""Pipeline reproducible para construir la red de interacciones del proteoma humano.

Pasos:
    1. descargar  -> baja los archivos crudos de cada fuente a datos/crudos/
    2. preparar   -> los normaliza a tablas por par de proteínas (datos/intermedio/*.parquet)
    3. construir  -> une las fuentes, filtra por umbral / tipo de evidencia y exporta la red

Uso: python -m pipeline --help
"""

__version__ = "0.1.0"

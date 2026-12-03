"""Descarga de archivos crudos con caché, reintentos y un manifiesto de lo bajado."""

import hashlib
import json
import time
from datetime import datetime, timezone

import requests

from .fuentes import CRUDOS, FUENTES, ruta_cruda

MANIFIESTO = CRUDOS / "manifiesto.json"
_BLOQUE = 1 << 20


def _leer_manifiesto() -> dict:
    if MANIFIESTO.exists():
        return json.loads(MANIFIESTO.read_text(encoding="utf-8"))
    return {}


def _bajar(url: str, destino, reintentos: int = 4) -> str:
    """Baja url a destino (vía archivo .part) y devuelve su sha256."""
    destino.parent.mkdir(parents=True, exist_ok=True)
    parcial = destino.with_name(destino.name + ".part")
    for intento in range(1, reintentos + 1):
        try:
            with requests.get(url, stream=True, timeout=(30, 300)) as r:
                r.raise_for_status()
                total = int(r.headers.get("Content-Length") or 0)
                h = hashlib.sha256()
                bajado = 0
                ultimo = time.monotonic()
                with open(parcial, "wb") as f:
                    for bloque in r.iter_content(_BLOQUE):
                        f.write(bloque)
                        h.update(bloque)
                        bajado += len(bloque)
                        if time.monotonic() - ultimo > 5:
                            ultimo = time.monotonic()
                            pct = f" ({100 * bajado / total:.0f}%)" if total else ""
                            print(f"    {bajado / 1e6:,.0f} MB{pct}", flush=True)
                if total and bajado != total:
                    raise IOError(f"descarga incompleta: {bajado} de {total} bytes")
            parcial.replace(destino)
            return h.hexdigest()
        except (requests.RequestException, IOError) as e:
            if intento == reintentos:
                raise
            espera = 2**intento
            print(f"    error ({e}); reintento {intento}/{reintentos - 1} en {espera}s")
            time.sleep(espera)


def descargar(fuentes, forzar: bool = False) -> None:
    manifiesto = _leer_manifiesto()
    for clave in fuentes:
        fuente = FUENTES[clave]
        print(f"[{clave}] {fuente.descripcion}")
        for archivo in fuente.archivos:
            destino = ruta_cruda(clave, archivo.nombre)
            if destino.exists() and not forzar:
                print(f"  ya existe {destino.relative_to(CRUDOS)} (usa --forzar para volver a bajarlo)")
                continue
            print(f"  bajando {archivo.nombre}")
            sha = _bajar(archivo.url, destino)
            manifiesto[f"{clave}/{archivo.nombre}"] = {
                "url": archivo.url,
                "bytes": destino.stat().st_size,
                "sha256": sha,
                "fecha": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            }
            MANIFIESTO.parent.mkdir(parents=True, exist_ok=True)
            MANIFIESTO.write_text(json.dumps(manifiesto, indent=2, ensure_ascii=False), encoding="utf-8")

"""Línea de comandos: python -m pipeline {fuentes,descargar,preparar,construir,todo}."""

import argparse
import json

from .fuentes import FUENTES, FUENTES_POR_DEFECTO


def _lista(texto: str) -> list:
    return [x.strip() for x in texto.split(",") if x.strip()]


def _validar(fuentes: list) -> list:
    desconocidas = [f for f in fuentes if f not in FUENTES]
    if desconocidas:
        raise SystemExit(f"Fuentes desconocidas: {desconocidas}. Opciones: {', '.join(FUENTES)}")
    return fuentes


def _args_construir(p: argparse.ArgumentParser) -> None:
    p.add_argument("--nombre", default="humana", help="carpeta de salida en datos/red/ (por defecto: humana)")
    p.add_argument("--string-min", type=int, default=700, help="umbral de STRING 0-1000 (por defecto 700)")
    p.add_argument(
        "--canales",
        type=_lista,
        default=None,
        help="canales de STRING a usar, p. ej. experimental,database. Se recalcula el puntaje "
        "combinado solo con ellos. Opciones: neighborhood,fusion,cooccurence,coexpression,"
        "experimental,database,textmining",
    )
    p.add_argument("--hippie-min", type=float, default=0.73, help="umbral HIPPIE (0.63 media, 0.73 alta)")
    p.add_argument("--bioplex-min", type=float, default=0.75, help="umbral pInt de BioPlex")
    p.add_argument("--intact-min", type=float, default=0.45, help="umbral MI-score de IntAct")
    p.add_argument("--min-fuentes", type=int, default=1, help="nº mínimo de fuentes que respaldan la arista")
    p.add_argument(
        "--solo-fisicas",
        action="store_true",
        help="solo interacciones físicas: STRING usa su subred física y OmniPath se excluye",
    )
    p.add_argument("--csv", action="store_true", help="además de parquet, escribe aristas/nodos en .csv.gz")
    p.add_argument("--tb2", action="store_true", help="exporta también nodos.csv/aristas.csv para Código fuente/redes.py")


def _construir(args, fuentes) -> None:
    from .red import Parametros, construir, exportar, fuentes_preparadas

    disponibles = fuentes_preparadas()
    fuentes = [f for f in fuentes if f in disponibles] if args.fuentes is None else fuentes
    if not fuentes:
        raise SystemExit("No hay fuentes preparadas. Corre primero: python -m pipeline preparar")
    p = Parametros(
        fuentes=fuentes,
        string_min=args.string_min,
        canales=args.canales,
        hippie_min=args.hippie_min,
        bioplex_min=args.bioplex_min,
        intact_min=args.intact_min,
        min_fuentes=args.min_fuentes,
        solo_fisicas=args.solo_fisicas,
    )
    aristas, nodos, resumen = construir(p)
    destino = exportar(aristas, nodos, resumen, args.nombre, csv=args.csv, tb2=args.tb2)
    print(json.dumps({k: v for k, v in resumen.items() if k != "parametros"}, indent=2, ensure_ascii=False))
    print(f"Red guardada en {destino}")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="python -m pipeline", description=__doc__)
    sub = ap.add_subparsers(dest="orden", required=True)

    sub.add_parser("fuentes", help="lista las fuentes disponibles")

    for nombre, ayuda in [
        ("descargar", "baja los archivos crudos a datos/crudos/"),
        ("preparar", "normaliza los crudos a datos/intermedio/*.parquet"),
        ("construir", "une y filtra las fuentes preparadas y exporta la red a datos/red/<nombre>/"),
        ("todo", "descargar + preparar + construir"),
    ]:
        p = sub.add_parser(nombre, help=ayuda)
        p.add_argument(
            "--fuentes",
            type=_lista,
            default=None,
            help=f"lista separada por comas (por defecto: {','.join(FUENTES_POR_DEFECTO)})",
        )
        if nombre in ("descargar", "todo"):
            p.add_argument("--forzar", action="store_true", help="vuelve a bajar aunque el archivo exista")
        if nombre in ("construir", "todo"):
            _args_construir(p)

    args = ap.parse_args(argv)

    if args.orden == "fuentes":
        for clave, f in FUENTES.items():
            marca = "*" if f.por_defecto else " "
            print(f"{marca} {clave:17s} {f.descripcion}")
        print("\n* = incluida por defecto")
        return

    fuentes = _validar(args.fuentes or list(FUENTES_POR_DEFECTO))
    if args.orden in ("descargar", "todo"):
        from .descargar import descargar

        # uniprot y string son necesarios para el mapeo de IDs.
        necesarias = [f for f in ("uniprot", "string") if f not in fuentes]
        descargar(necesarias + fuentes, forzar=args.forzar)
    if args.orden in ("preparar", "todo"):
        from .red import preparar

        preparar([f for f in fuentes if f != "uniprot"])
    if args.orden in ("construir", "todo"):
        _construir(args, [f for f in fuentes if f != "uniprot"])


if __name__ == "__main__":
    main()

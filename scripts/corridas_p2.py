"""Ejecuta los XML archivados de ID y RRA en copias de las caminatas."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np

from apoyo_simple import storage


def id_setup(trial, condition):
    xml = trial / f"ID_{condition}.xml"
    configuration = ET.parse(xml)
    return xml, configuration.findtext(".//coordinates_file").strip()


def ajustar_grilla(trial):
    rra = storage(trial / "RRA_1/pilot_Kinematics_q.sto", ordenar_tiempos=True)
    _, name = id_setup(trial, "despues")
    motion = trial / name
    archived = storage(motion)
    grid = archived["time"]
    if grid[0] < rra["time"][0] - 1e-8 or grid[-1] > rra["time"][-1] + 1e-8:
        raise ValueError(f"El RRA no cubre la grilla de ID: {trial}")
    names = list(archived)
    data = np.column_stack([grid, *(np.interp(grid, rra["time"], rra[k]) for k in names[1:])])
    with motion.open("w", encoding="ascii") as f:
        f.write(f"Coordinates\nnRows={len(grid)}\nnColumns={len(names)}\ninDegrees=yes\nendheader\n")
        f.write("\t".join(names) + "\n")
        np.savetxt(f, data, delimiter="\t", fmt="%.9f")


def ejecutar_xml_api(filename):
    import opensim

    kind = next(iter(ET.parse(filename).getroot())).tag
    tool_type = {"InverseDynamicsTool": opensim.InverseDynamicsTool, "RRATool": opensim.RRATool}[kind]
    if not tool_type(filename).run():
        raise RuntimeError(f"OpenSim devolvió error al ejecutar {filename}")


def run(command, trial, xml, expected):
    expected.unlink(missing_ok=True)
    subprocess.run([*command, xml], cwd=trial, check=True)
    if not expected.is_file() or expected.stat().st_size == 0:
        raise RuntimeError(f"OpenSim no generó {expected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corridas", type=Path)
    parser.add_argument("salida", type=Path)
    parser.add_argument("--opensim", default="opensim-cmd")
    parser.add_argument("--motor", choices=["cli", "api"], default="cli")
    parser.add_argument("--ensayo", action="append", help="Ejemplo: LLJ_092/walk_07. Se puede repetir.")
    parser.add_argument("--etapa", choices=["id", "rra", "ambas"], default="ambas")
    parser.add_argument("--listar", action="store_true", help="Lista corridas y comprueba los XML sin ejecutar.")
    args = parser.parse_args()
    setups = sorted(args.corridas.glob("*/*/ID_antes.xml"))
    trials = {x.parent.relative_to(args.corridas).as_posix(): x.parent for x in setups}
    keys = args.ensayo or list(trials)
    if not keys or len(set(keys)) != len(keys) or set(keys) - trials.keys():
        parser.error("La selección de ensayos está vacía, repetida o contiene ensayos inexistentes")
    if not args.listar:
        if args.motor == "api":
            command = [sys.executable, str(Path(__file__).resolve()), "--ejecutar-xml"]
        else:
            executable = shutil.which(args.opensim)
            if not executable:
                parser.error("No se encontró opensim-cmd. Indicá su ruta con --opensim o usá --motor api.")
            command = [str(Path(executable).resolve()), "run-tool"]
        source, output = args.corridas.resolve(), args.salida.resolve()
        if output == source or output.is_relative_to(source) or source.is_relative_to(output):
            parser.error("Usá una carpeta de salida separada")
        if any((output / key).exists() for key in keys):
            parser.error("La carpeta de salida ya contiene ensayos seleccionados. Usá una carpeta nueva.")
    for key in keys:
        source_trial = trials[key]
        for filename in ("ID_antes.xml", "RRA_1.xml", "ID_despues.xml"):
            ET.parse(source_trial / filename)
        print(key, flush=True)
        if args.listar:
            continue
        trial = output / key
        shutil.copytree(source_trial, trial)
        if args.etapa in ("id", "ambas"):
            run(command, trial, "ID_antes.xml", trial / "ID/antes.sto")
        if args.etapa in ("rra", "ambas"):
            run(command, trial, "RRA_1.xml", trial / "RRA_1/pilot_Kinematics_q.sto")
        if args.etapa in ("id", "ambas"):
            if args.etapa == "ambas":
                ajustar_grilla(trial)
            run(command, trial, "ID_despues.xml", trial / "ID/despues.sto")
    print(f"{len(keys)} ensayos")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--ejecutar-xml":
        ejecutar_xml_api(sys.argv[2])
    else:
        main()

"""Regenera los CSV a partir de los intervalos auditados y las salidas de ID."""
import argparse
import csv
from pathlib import Path

import numpy as np


COORDENADAS = {
    "flexion_cadera_Nm_kg": "hip_flexion",
    "aduccion_cadera_Nm_kg": "hip_adduction",
    "rotacion_cadera_Nm_kg": "hip_rotation",
    "rodilla_Nm_kg": "knee_angle",
    "tobillo_Nm_kg": "ankle_angle",
}
CLAVE = ("sujeto", "ensayo", "lado", "grupo")
TOL = 1e-8


def storage(path, ordenar_tiempos=False):
    with path.open(encoding="utf-8-sig") as f:
        for line in f:
            if line.strip().lower() == "endheader":
                break
        else:
            raise ValueError(f"Falta endheader en {path}")
        columns = next(line.split() for line in f if line.strip())
        values = np.loadtxt(f, ndmin=2)
    if len(columns) != values.shape[1] or not np.isfinite(values).all():
        raise ValueError(f"Tabla inválida en {path}")
    if ordenar_tiempos:
        _, first = np.unique(values[:, columns.index("time")], return_index=True)
        values = values[first]
    result = dict(zip(columns, values.T))
    if np.any(np.diff(result["time"]) <= 0):
        raise ValueError(f"Tiempos no crecientes en {path}")
    return result


def mask(time, start, end):
    if start < time[0] - TOL or end > time[-1] + TOL or end <= start:
        raise ValueError(f"Intervalo {start}–{end} sin cobertura")
    included = (time >= start - TOL) & (time <= end + TOL)
    if not included.any():
        raise ValueError("Intervalo sin muestras")
    return included


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def procesar(corridas, intervalos, salida):
    with intervalos.open(encoding="utf-8-sig", newline="") as f:
        intervals = list(csv.DictReader(f))
    moments, residuals, peaks = [], [], []
    for row in intervals:
        key = {column: row[column] for column in CLAVE}
        trial = corridas / row["sujeto"] / row["ensayo"]
        side = row["lado"].lower()
        other = {"r": "l", "l": "r"}[side]
        start, end = float(row["inicio_s"]), float(row["fin_s"])
        mass = float(row["masa_kg"])
        if mass <= 0:
            raise ValueError(f"Masa inválida: {key}")
        if not np.allclose(
            [start, end],
            [float(row["despegue_opuesto_s"]) + .030, float(row["contacto_opuesto_s"]) - .030],
            atol=1e-6, rtol=0,
        ):
            raise ValueError(f"Los márgenes no coinciden: {key}")
        grf = storage(trial / f'{row["ensayo"]}_grf.mot')
        sample = mask(grf["time"], start, end)
        if np.any(grf[f"ground_force_{side}_vy"][sample] < 20) or np.any(
            grf[f"ground_force_{other}_vy"][sample] >= 20
        ):
            raise ValueError(f"El intervalo no cumple el criterio de carga: {key}")
        grid = np.linspace(start, end, 101)
        comparisons = [("principal", "antes")]
        if row["sensibilidad_RRA"] == "mismo_intervalo_verificado":
            comparisons.extend([("sensibilidad", "antes"), ("sensibilidad", "despues")])
        pair = {}
        for analysis, condition in comparisons:
            id_data = storage(trial / "ID" / f"{condition}.sto")
            t = id_data["time"]
            sample = mask(t, start, end)
            context = {**key, "condicion": f"{condition}_RRA"}
            curves = {
                label: np.interp(grid, t, id_data[f"{coord}_{side}_moment"]) / mass
                for label, coord in COORDENADAS.items()
            }
            for i, time in enumerate(grid):
                moments.append({
                    **context, "porcentaje_apoyo_simple": i, "tiempo_s": round(time, 9),
                    **{label: round(values[i], 9) for label, values in curves.items()},
                    "analisis": analysis,
                })
            xyz = np.array([id_data[f"pelvis_t{axis}_force"][sample] for axis in "xyz"])
            resultant = np.linalg.norm(xyz, axis=0)
            measures = {
                "pico_resultante_N": np.max(resultant), "media_resultante_N": np.mean(resultant)
            }
            for axis, component in zip("xyz", np.abs(xyz)):
                measures[f"F{axis}_pico_abs_N"] = np.max(component)
                measures[f"F{axis}_media_abs_N"] = np.mean(component)
            residuals.append({
                **context, "analisis": analysis, "inicio_s": start, "fin_s": end,
                "n_muestras": int(sample.sum()),
                **{k: round(v, 3) for k, v in measures.items()},
            })
            if analysis == "sensibilidad":
                pair[condition] = {label: np.max(np.abs(values)) for label, values in curves.items()}
        if pair:
            before, after = pair["antes"], pair["despues"]
            peaks.append({
                **key,
                **{f"{k}_antes": round(v, 9) for k, v in before.items()},
                **{f"{k}_despues": round(v, 9) for k, v in after.items()},
                **{f"{k}_diferencia_absoluta": round(abs(round(v, 9) - round(after[k], 9)), 9) for k, v in before.items()},
            })
    salida.mkdir(parents=True, exist_ok=True)
    write_csv(salida / "Momentos_apoyo_simple.csv", moments)
    write_csv(salida / "Momentos_10_pacientes.csv", [{k: v for k, v in r.items() if k != "analisis"} for r in moments if r["analisis"] == "principal"])
    write_csv(salida / "Sensibilidad_RRA_mismos_tramos.csv", [{k: v for k, v in r.items() if k != "analisis"} for r in moments if r["analisis"] == "sensibilidad"])
    write_csv(salida / "Residuos_por_apoyo.csv", residuals)
    write_csv(salida / "Picos_sensibilidad_RRA.csv", peaks)
    print(f"{len(intervals)} intervalos, {len(peaks)} tramos pareados, {len(moments)} filas de momentos")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corridas", type=Path)
    parser.add_argument("intervalos", type=Path)
    parser.add_argument("salida", type=Path)
    args = parser.parse_args()
    procesar(args.corridas, args.intervalos, args.salida)

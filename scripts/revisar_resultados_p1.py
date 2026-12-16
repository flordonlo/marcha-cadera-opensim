# -*- coding: utf-8 -*-
"""
revisar_resultados_p1.py
Proyecto final Biomecanica Computacional - Cadera post-ATC. Control de calidad de P1.

COMO USARLO
  1. Haber corrido el escalado y la IK en OpenSim (correr_scale_ik_en_opensim.py).
  2. Copiar todo el texto de la ventana Messages de OpenSim (Ctrl+A, Ctrl+C) y guardarlo como
     Final/OpenSim_archivos/messages_scale.txt  (de ahi salen los errores del estatico).
  3. Guardar este archivo en "Final" y correrlo en Spyder con F5.

QUE GENERA en Final/OpenSim_archivos/
  tabla_errores_escalado.csv   por paciente: masa, factores de escala por segmento y error del
                               estatico (RMS y maximo, con el marcador del maximo)
  tabla_errores_ik.csv         por ciclo valido (de ciclos_marcha.csv): error RMS medio y maximo,
                               error maximo, % de cuadros con error maximo > 4 cm, marcador mas
                               frecuente en esos cuadros, y si cumple la guia
  revision_cinematica.csv      por ciclo: rango de pelvis, cadera, rodilla y tobillo y salto maximo
                               entre cuadros (para detectar curvas con saltos o rangos imposibles)
  tabla_eventos_ciclo.csv      los ciclos que se usan (contacto, despegue, % de apoyo), para P2 y P3

GUIAS (documento de division de tareas, OpenSim Best Practices)
  Escalado: maximo < 2 cm en referencias oseas, RMS cercano a 1 cm.
  IK: maximo < 2-4 cm, RMS < 2 cm.
"""
import collections
import csv
import os
import re
import xml.etree.ElementTree as ET

import numpy as np

try:
    CARPETA_FINAL = os.path.dirname(os.path.abspath(__file__))
except NameError:
    CARPETA_FINAL = os.getcwd()
OS = os.path.join(CARPETA_FINAL, "OpenSim_archivos")

SELECCION = {
    "LLJ_116": ["walk_04", "walk_06", "walk_07"],
    "LLJ_058": ["walk_01", "walk_02", "walk_03"],
    "LLJ_063": ["walk_03", "walk_05", "walk_07", "walk_12", "walk_14"],
    "LLJ_071": ["walk_03", "walk_04", "walk_05"],
    "LLJ_072": ["walk_05", "walk_06", "walk_07"],
    "LLJ_078": ["walk_03", "walk_06", "walk_09", "walk_10"],
    "LLJ_079": ["walk_01", "walk_05", "walk_06", "walk_11", "walk_17"],
    "LLJ_081": ["walk_05", "walk_07", "walk_08"],
    "LLJ_092": ["walk_07", "walk_08", "walk_10"],
    "LLJ_093": ["walk_03", "walk_04", "walk_06"],
    "LLJ_099": ["walk_05", "walk_06", "walk_07"],
}
COORDS = ["pelvis_tilt", "pelvis_list", "pelvis_rotation",
          "hip_flexion_r", "hip_adduction_r", "hip_rotation_r",
          "hip_flexion_l", "hip_adduction_l", "hip_rotation_l",
          "knee_angle_r", "knee_angle_l", "ankle_angle_r", "ankle_angle_l", "lumbar_extension"]
# rangos fisiologicos amplios para marcha (grados); fuera de esto se marca para revisar
RANGOS = {"pelvis_tilt": (-30, 40), "pelvis_list": (-20, 20), "pelvis_rotation": (-30, 30),
          "hip_flexion": (-35, 60), "hip_adduction": (-30, 30), "hip_rotation": (-40, 40),
          "knee_angle": (-10, 90), "ankle_angle": (-35, 35), "lumbar_extension": (-50, 30)}
SALTO_MAX = 10.0   # grados entre cuadros consecutivos (a 100 Hz) que se consideran salto


def leer_sto(path):
    with open(path) as f:
        L = f.read().splitlines()
    i = [k for k, l in enumerate(L) if l.strip() == "endheader"][0]
    h = L[i + 1].split("\t")
    d = np.array([[float(x) for x in l.split("\t")] for l in L[i + 2:] if l.strip()])
    return h, d


def escribir(nombre, filas, campos):
    with open(os.path.join(OS, nombre), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=campos, delimiter=";", extrasaction="ignore")
        w.writeheader()
        for r in filas:
            w.writerow(r)


def leer_messages():
    """Errores del estatico (ultimo por paciente) y, para la IK, el marcador con error maximo
    de cada cuadro (bloques 'Frame 0 ...')."""
    path = os.path.join(OS, "messages_scale.txt")
    estatico, bloques = {}, []
    if not os.path.isfile(path):
        print("AVISO: no esta messages_scale.txt; la tabla del escalado sale sin el error del estatico")
        return estatico, bloques
    actual, blk = None, None
    with open(path, encoding="utf-8", errors="ignore") as f:
        for l in f:
            m = re.match(r"Processing subject (\S+)\.\.\.", l)
            if m:
                actual = m.group(1)
            m = re.search(r"Frame at \(t = [\d.]+\):.*RMS = ([\d.eE-]+), max = ([\d.eE-]+) \((\S+)\)", l)
            if m and actual:
                estatico[actual] = (float(m.group(1)) * 1000, float(m.group(2)) * 1000, m.group(3))
            m = re.match(r"Frame (\d+) \(t = ([\d.]+)\):.*RMS = ([\d.eE-]+), max = ([\d.eE-]+) \((\S+)\)", l)
            if m:
                if m.group(1) == "0":
                    blk = []
                    bloques.append(blk)
                if blk is not None:
                    blk.append((float(m.group(2)), float(m.group(3)) * 1000, m.group(5)))
    return estatico, bloques


def main():
    estatico, bloques = leer_messages()
    masas = {}
    with open(os.path.join(OS, "estaticos.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter=";"):
            masas[r["sujeto"]] = r["masa_plataformas_kg"]

    # ---------------------------------------------------------- escalado
    filas_esc = []
    for s in SELECCION:
        p = os.path.join(OS, s, s + "_factores_escala.xml")
        if not os.path.isfile(p):
            print("  falta", p)
            continue
        fac = {}
        for e in ET.parse(p).getroot().iter("Scale"):
            fac[e.find("segment").text] = float(e.find("scales").text.split()[0])
        rms, mx, mk = estatico.get(s, (np.nan, np.nan, ""))
        filas_esc.append(dict(
            sujeto=s, masa_kg=masas.get(s, ""),
            pelvis=round(fac.get("pelvis", np.nan), 3),
            femur_r=round(fac.get("femur_r", np.nan), 3), femur_l=round(fac.get("femur_l", np.nan), 3),
            tibia_r=round(fac.get("tibia_r", np.nan), 3), tibia_l=round(fac.get("tibia_l", np.nan), 3),
            pie_r=round(fac.get("calcn_r", np.nan), 3), pie_l=round(fac.get("calcn_l", np.nan), 3),
            torso=round(fac.get("torso", np.nan), 3),
            estatico_RMS_mm=round(rms, 1), estatico_max_mm=round(mx, 1), marcador_max=mk,
            cumple_guia=("si" if mx < 20 and rms < 15 else "no") if not np.isnan(mx) else ""))
    escribir("tabla_errores_escalado.csv", filas_esc,
             ["sujeto", "masa_kg", "pelvis", "femur_r", "femur_l", "tibia_r", "tibia_l", "pie_r", "pie_l",
              "torso", "estatico_RMS_mm", "estatico_max_mm", "marcador_max", "cumple_guia"])

    # ---------------------------------------------------------- IK y cinematica
    with open(os.path.join(OS, "ciclos_marcha.csv"), encoding="utf-8-sig") as f:
        ciclos = [r for r in csv.DictReader(f, delimiter=";") if r["cinetica_valida"] == "si"]
    filas_ik, filas_kin, filas_ev = [], [], []
    peores = collections.Counter()
    for s, walks in SELECCION.items():
        for w in walks:
            pe = os.path.join(OS, s, w + "_ik_marker_errors.sto")
            pm = os.path.join(OS, s, "ik_" + w + ".mot")
            if not (os.path.isfile(pe) and os.path.isfile(pm)):
                print("  falta la IK de", s, w)
                continue
            _, d = leer_sto(pe)
            t, rms, mx = d[:, 0], d[:, 2] * 1000, d[:, 3] * 1000
            nombres = None
            for b in bloques:
                if len(b) == len(t) and abs(b[0][0] - t[0]) < 1e-6 and abs(b[0][1] - rms[0]) < 1e-3:
                    nombres = [x[2] for x in b]
            hk, dk = leer_sto(pm)
            for c in [c for c in ciclos if c["sujeto"] == s and c["archivo"] == w]:
                a, b = float(c["t_contacto"]), float(c["t_contacto_sig"])
                m = (t >= a - 1e-6) & (t <= b + 1e-6)
                if not m.any():
                    continue
                malos = collections.Counter(nombres[i] for i in np.where(m & (mx > 40))[0]) if nombres else {}
                peores.update(malos)
                cumple = rms[m].mean() < 20 and np.percentile(mx[m], 95) < 40
                filas_ik.append(dict(
                    sujeto=s, archivo=w, lado=c["lado"], t_contacto=a, t_contacto_sig=b,
                    RMS_medio_mm=round(rms[m].mean(), 1), RMS_max_mm=round(rms[m].max(), 1),
                    error_max_mm=round(mx[m].max(), 1), error_max_p95_mm=round(np.percentile(mx[m], 95), 1),
                    pct_cuadros_mayor_4cm=round(100 * (mx[m] > 40).mean(), 1),
                    marcador_frecuente_mayor_4cm=(malos.most_common(1)[0][0] if malos else ""),
                    cumple_guia="si" if cumple else "revisar"))
                filas_ev.append(dict(sujeto=s, archivo=w, lado=c["lado"], t_contacto=c["t_contacto"],
                                     t_despegue=c["t_despegue"], t_contacto_sig=c["t_contacto_sig"],
                                     duracion_s=c["duracion"], apoyo_pct=c["apoyo_pct"]))
                mk = (dk[:, 0] >= a - 1e-6) & (dk[:, 0] <= b + 1e-6)
                fila = dict(sujeto=s, archivo=w, lado=c["lado"], observaciones="")
                obs = []
                for co in COORDS:
                    if co not in hk:
                        continue
                    x = dk[mk, hk.index(co)]
                    salto = np.abs(np.diff(x)).max() if len(x) > 1 else 0
                    fila[co + "_min"] = round(x.min(), 1)
                    fila[co + "_max"] = round(x.max(), 1)
                    base = co[:-2] if co.endswith(("_r", "_l")) else co
                    lo, hi = RANGOS.get(base, (-180, 180))
                    if x.min() < lo or x.max() > hi:
                        obs.append("%s fuera de rango" % co)
                    if salto > SALTO_MAX:
                        obs.append("%s salto %.0f grados" % (co, salto))
                fila["observaciones"] = "; ".join(obs)
                filas_kin.append(fila)

    escribir("tabla_errores_ik.csv", filas_ik,
             ["sujeto", "archivo", "lado", "t_contacto", "t_contacto_sig", "RMS_medio_mm", "RMS_max_mm",
              "error_max_mm", "error_max_p95_mm", "pct_cuadros_mayor_4cm", "marcador_frecuente_mayor_4cm",
              "cumple_guia"])
    campos = ["sujeto", "archivo", "lado"] + [c + s for c in COORDS for s in ("_min", "_max")] + ["observaciones"]
    escribir("revision_cinematica.csv", filas_kin, campos)
    escribir("tabla_eventos_ciclo.csv", filas_ev,
             ["sujeto", "archivo", "lado", "t_contacto", "t_despegue", "t_contacto_sig", "duracion_s", "apoyo_pct"])

    # ---------------------------------------------------------- resumen en consola
    print("\n=== ESCALADO (guia: max < 20 mm, RMS ~10 mm) ===")
    for r in filas_esc:
        print("  %s  RMS %5.1f mm  max %5.1f mm (%s)  factores: pelvis %.2f femur %.2f/%.2f tibia %.2f/%.2f"
              % (r["sujeto"], r["estatico_RMS_mm"], r["estatico_max_mm"], r["marcador_max"], r["pelvis"],
                 r["femur_r"], r["femur_l"], r["tibia_r"], r["tibia_l"]))
    if filas_ik:
        rm = np.array([r["RMS_medio_mm"] for r in filas_ik])
        print("\n=== IK en los %d ciclos validos (guia: RMS < 20 mm, max < 20-40 mm) ===" % len(filas_ik))
        print("  RMS medio: %.1f mm (rango %.1f-%.1f)" % (rm.mean(), rm.min(), rm.max()))
        print("  ciclos que cumplen: %d de %d" % (sum(r["cumple_guia"] == "si" for r in filas_ik), len(filas_ik)))
        for r in filas_ik:
            if r["cumple_guia"] != "si":
                print("  REVISAR %s %s %s: RMS %.1f, max p95 %.1f, max %.1f mm (%s)" % (
                    r["sujeto"], r["archivo"], r["lado"], r["RMS_medio_mm"], r["error_max_p95_mm"],
                    r["error_max_mm"], r["marcador_frecuente_mayor_4cm"]))
        print("  marcadores con mas cuadros > 4 cm:", ", ".join("%s (%d)" % kv for kv in peores.most_common(5)))
    malos = [r for r in filas_kin if r["observaciones"]]
    print("\n=== CINEMATICA: %d de %d ciclos con observaciones ===" % (len(malos), len(filas_kin)))
    for r in malos:
        print("  %s %s %s: %s" % (r["sujeto"], r["archivo"], r["lado"], r["observaciones"]))
    print("\nListo. Tablas en", OS)


if __name__ == "__main__":
    main()

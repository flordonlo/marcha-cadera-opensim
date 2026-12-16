# -*- coding: utf-8 -*-
"""
armar_escalado_ik.py
Proyecto final Biomecanica Computacional - Cadera post-ATC (dataset Lunn et al. 2025, Leeds)
Paso P1 (2da parte): prepara el ESCALADO (Scale) y la CINEMATICA INVERSA (IK) en OpenSim
para los 11 pacientes, con el modelo Rajagopal (2016).

COMO USARLO
  1. Antes, haber corrido convertir_c3d_a_opensim.py (crea Final/OpenSim_archivos).
  2. Guardar este archivo en la carpeta "Final" y correrlo en Spyder con F5.
     No corre OpenSim: arma los archivos de configuracion (.xml) y el modelo base.
  3. Abrir OpenSim 4.x -> Scripts -> Run... -> elegir Final/correr_scale_ik_en_opensim.py
     (ese archivo lo genera este script). Ahi OpenSim escala a los 11 pacientes y corre la IK.

QUE GENERA
  Final/OpenSim_archivos/modelo/Rajagopal_Leeds.osim
      Rajagopal2016 con los 50 marcadores del dataset (en lugar de los originales) y los
      brazos bloqueados (el dataset no tiene marcadores en los brazos).
  Final/OpenSim_archivos/LLJ_xxx/setup_scale.xml        Scale del paciente
  Final/OpenSim_archivos/LLJ_xxx/setup_ik_walk_XX.xml   IK de cada caminata elegida
  Final/correr_scale_ik_en_opensim.py                   script para correr todo desde OpenSim

CRITERIO (mismo esquema que el ejemplo oficial del Rajagopal para marcha y que el TP2):
  - Marcadores ANATOMICOS (ASIS, PSIS, epicondilos, maleolos, calcaneo, 5to metatarsiano,
    acromion, C7, clavicula): arrancan donde el modelo ya tiene esos puntos. Con ellos se escala
    cada segmento y se calcula la postura del estatico; despues se reubican sobre la piel.
    (Prueba LLJ_116: error del estatico antes de reubicar RMS 3,6 cm, max 6,1 cm en RASIS,
    por el tejido blando sobre las ASIS. En el TP2 este mismo error era 5,7 cm.)
  - Marcadores de CLUSTER (muslo THI_1-4, pierna LEG_1-4, sacro PEL_L/PEL_U) y los demas
    (cresta iliaca "HJC", trocanter, MT1, MT2, esternon, T10): quedan LIBRES y el Scale los
    reubica sobre el modelo segun donde estaban en el estatico de cada paciente.
    Asi la IK de las caminatas (que solo tienen clusters) puede seguir muslo y pierna.
  - Cada segmento se escala con LONGITUDES entre marcadores (muslo: ASIS-epicondilo lateral;
    pierna: epicondilos-maleolos; pie: calcaneo-5to metatarsiano; tronco: PSIS-acromion).
    No se usan anchos: con marcadores de piel salen inflados (ver MEDICIONES).
  - Masa del modelo = masa medida en las plataformas en el estatico (coincide con la planilla
    del dataset en menos de 1 kg, salvo LLJ_058 con 1,9 kg).
"""
import csv
import os
import re
import xml.etree.ElementTree as ET

import numpy as np

# ============================================================== CONFIGURACION
try:
    CARPETA_FINAL = os.path.dirname(os.path.abspath(__file__))
except NameError:
    CARPETA_FINAL = os.getcwd()
MODELO_ORIGINAL = os.path.join(CARPETA_FINAL, "Rajagopal_copia", "Rajagopal2016.osim")
CARPETA_OS = os.path.join(CARPETA_FINAL, "OpenSim_archivos")
CARPETA_MODELO = os.path.join(CARPETA_OS, "modelo")
NOMBRE_MODELO = "Rajagopal_Leeds.osim"
PACIENTE_REFERENCIA = "LLJ_116"    # su estatico se usa para la ubicacion inicial de los clusters

# Estatico y caminatas a procesar (3 ciclos validos por lado; ver ciclos_marcha.csv)
SELECCION = {
    "LLJ_116": ("static_01", ["walk_04", "walk_06", "walk_07"]),
    "LLJ_058": ("static_02", ["walk_01", "walk_02", "walk_03"]),
    "LLJ_063": ("static_02", ["walk_03", "walk_05", "walk_07", "walk_12", "walk_14"]),
    "LLJ_071": ("static_02", ["walk_03", "walk_04", "walk_05"]),
    "LLJ_072": ("static_01", ["walk_05", "walk_06", "walk_07"]),
    "LLJ_078": ("static_01", ["walk_03", "walk_06", "walk_09", "walk_10"]),
    "LLJ_079": ("static_01", ["walk_01", "walk_05", "walk_06", "walk_11", "walk_17"]),
    "LLJ_081": ("static_01", ["walk_05", "walk_07", "walk_08"]),
    "LLJ_092": ("static_01", ["walk_07", "walk_08", "walk_10"]),
    "LLJ_093": ("static_01", ["walk_03", "walk_04", "walk_06"]),
    "LLJ_099": ("static_01", ["walk_05", "walk_06", "walk_07"]),
}

# Coordenadas que se bloquean (no hay marcadores en brazos)
BLOQUEAR = ["arm_flex", "arm_add", "arm_rot", "elbow_flex", "pro_sup", "wrist_flex", "wrist_dev"]

# ---------------------------------------------------------------- marcadores
# Anatomicos: (nombre en el dataset, cuerpo del modelo, marcador del Rajagopal con esa ubicacion)
ANATOMICOS = [
    ("RASIS", "pelvis", "RASI"), ("LASIS", "pelvis", "LASI"),
    ("RPSIS", "pelvis", "RPSI"), ("LPSIS", "pelvis", "LPSI"),
    ("R_LKNEE", "femur_r", "RLFC"), ("R_MKNEE", "femur_r", "RMFC"),
    ("L_LKNEE", "femur_l", "LLFC"), ("L_MKNEE", "femur_l", "LMFC"),
    ("R_LMAL", "tibia_r", "RLMAL"), ("R_MMAL", "tibia_r", "RMMAL"),
    ("L_LMAL", "tibia_l", "LLMAL"), ("L_MMAL", "tibia_l", "LMMAL"),
    ("R_CALC", "calcn_r", "RCAL"), ("RMT5", "calcn_r", "RMT5"),
    ("L_CALC", "calcn_l", "LCAL"), ("LMT5", "calcn_l", "LMT5"),
    ("RACR", "torso", "RACR"), ("LACR", "torso", "LACR"),
    ("C7", "torso", "C7"), ("CLAV", "torso", "CLAV"),
]
# Libres: (nombre, cuerpo). La ubicacion inicial se calcula con el estatico de referencia.
LIBRES = [("R_PEL_L", "pelvis"), ("R_PEL_U", "pelvis"), ("L_PEL_L", "pelvis"), ("L_PEL_U", "pelvis"),
          ("R_HJC", "pelvis"), ("L_HJC", "pelvis"),
          ("R_GTROC", "femur_r"), ("L_GTROC", "femur_l")] + \
         [("R_THI_%d" % i, "femur_r") for i in range(1, 5)] + [("L_THI_%d" % i, "femur_l") for i in range(1, 5)] + \
         [("R_LEG_%d" % i, "tibia_r") for i in range(1, 5)] + [("L_LEG_%d" % i, "tibia_l") for i in range(1, 5)] + \
         [("RMT1", "calcn_r"), ("RMT2", "calcn_r"), ("LMT1", "calcn_l"), ("LMT2", "calcn_l"),
          ("STRN", "torso"), ("T10", "torso")]
# Ubicacion aproximada de MT1/MT2 en el calcaneo del modelo (luego el Scale los reubica)
PIE_LIBRES = {"RMT1": (0.170, 0.020, -0.035), "RMT2": (0.180, 0.025, 0.000),
              "LMT1": (0.170, 0.020, 0.035), "LMT2": (0.180, 0.025, 0.000)}

# Pesos para ubicar el estatico durante el Scale (como el ejemplo oficial del Rajagopal)
PESOS_ESTATICO = {"RASIS": 20, "LASIS": 20, "RPSIS": 10, "LPSIS": 10,
                  "R_LKNEE": 15, "R_MKNEE": 15, "L_LKNEE": 15, "L_MKNEE": 15,
                  "R_LMAL": 25, "R_MMAL": 25, "L_LMAL": 25, "L_MMAL": 25,
                  "R_CALC": 20, "RMT5": 20, "L_CALC": 20, "LMT5": 20,
                  "RACR": 5, "LACR": 5, "C7": 5, "CLAV": 3}
# Pesos de la IK de las caminatas (solo marcadores que existen en las caminatas)
PESOS_IK = {"RASIS": 10, "LASIS": 10, "RPSIS": 10, "LPSIS": 10,
            "R_PEL_L": 5, "R_PEL_U": 5, "L_PEL_L": 5, "L_PEL_U": 5,
            "R_CALC": 10, "L_CALC": 10, "RMT1": 5, "RMT2": 5, "RMT5": 5, "LMT1": 5, "LMT2": 5, "LMT5": 5,
            "RACR": 0, "LACR": 0, "C7": 2, "CLAV": 2, "STRN": 2, "T10": 2}
# Acromiones con peso 0 en la marcha: se mueven con la escapula (no con el tronco del modelo) y
# en algunas caminatas se intercambian las etiquetas (LLJ_081 walk_07). El tronco se sigue con
# C7, T10, CLAV y STRN.
for lado in "RL":
    for i in range(1, 5):
        PESOS_IK["%s_THI_%d" % (lado, i)] = 5
        PESOS_IK["%s_LEG_%d" % (lado, i)] = 5

# Pares de marcadores para escalar cada segmento (como en el TP2: distancias entre marcadores).
# Solo LONGITUDES. Los anchos medidos con marcadores de piel (entre ASIS, ASIS-PSIS, ancho de rodilla,
# entre acromiones) dan entre 7% y 80% mas que el modelo en estos pacientes (tejido blando, IMC alto),
# mientras que las longitudes dan 0,87-1,17. Por eso la pelvis se escala con la longitud del muslo.
MEDICIONES = [
    ("pelvis", [("RASIS", "R_LKNEE"), ("LASIS", "L_LKNEE")], ["pelvis"]),
    ("femur_r", [("RASIS", "R_LKNEE")], ["femur_r", "patella_r"]),
    ("femur_l", [("LASIS", "L_LKNEE")], ["femur_l", "patella_l"]),
    ("tibia_r", [("R_LKNEE", "R_LMAL"), ("R_MKNEE", "R_MMAL")], ["tibia_r", "talus_r"]),
    ("tibia_l", [("L_LKNEE", "L_LMAL"), ("L_MKNEE", "L_MMAL")], ["tibia_l", "talus_l"]),
    ("pie_r", [("R_CALC", "RMT5")], ["calcn_r", "toes_r"]),
    ("pie_l", [("L_CALC", "LMT5")], ["calcn_l", "toes_l"]),
    ("torso", [("RPSIS", "RACR"), ("LPSIS", "LACR")],
     ["torso", "humerus_r", "ulna_r", "radius_r", "hand_r", "humerus_l", "ulna_l", "radius_l", "hand_l"]),
]


# ============================================================== utilidades
def leer_trc(path):
    with open(path) as f:
        lineas = f.read().splitlines()
    nombres = [n for n in lineas[3].split("\t")[2:] if n.strip()]
    datos = []
    for l in lineas[6:]:
        if not l.strip():
            continue
        v = l.split("\t")
        fila = [float(x) if x.strip() else np.nan for x in v[2:2 + 3 * len(nombres)]]
        fila += [np.nan] * (3 * len(nombres) - len(fila))
        datos.append(fila)
    d = np.array(datos).reshape(len(datos), len(nombres), 3)
    t = [float(l.split("\t")[1]) for l in lineas[6:] if l.strip()]
    return nombres, d, t


def umeyama(modelo, exp):
    """exp ~= s * R @ modelo + t  (ajuste rigido con escala, Umeyama 1991)."""
    mm, me = modelo.mean(0), exp.mean(0)
    A, B = modelo - mm, exp - me
    U, S, Vt = np.linalg.svd(B.T @ A / len(A))
    D = np.eye(3)
    if np.linalg.det(U) * np.linalg.det(Vt) < 0:
        D[2, 2] = -1
    R = U @ D @ Vt
    s = np.trace(np.diag(S) @ D) / (A ** 2).sum(1).mean()
    t = me - s * R @ mm
    return s, R, t


def hjc_harrington(m):
    """Centro de cadera estimado (Harrington 2007) desde ASIS y PSIS, en mm."""
    o = (m["RASIS"] + m["LASIS"]) / 2
    z = m["RASIS"] - m["LASIS"]; pw = np.linalg.norm(z); z /= pw
    psis = (m["RPSIS"] + m["LPSIS"]) / 2
    x = o - psis; x -= x.dot(z) * z; pd = np.linalg.norm(o - psis); x /= np.linalg.norm(x)
    y = np.cross(z, x)
    base = o + x * (-0.24 * pd - 9.9) + y * (-0.30 * pw - 10.9)
    lat = (0.33 * pw + 7.3) * z
    return base + lat, base - lat     # derecho, izquierdo


def xml_lindo(elem, nivel=0):
    i = "\n" + nivel * "\t"
    if len(elem):
        if not elem.text or not elem.text.strip():
            elem.text = i + "\t"
        for e in elem:
            xml_lindo(e, nivel + 1)
        if not e.tail or not e.tail.strip():
            e.tail = i
    if nivel and (not elem.tail or not elem.tail.strip()):
        elem.tail = i


def sub(padre, tag, texto=None, **attr):
    e = ET.SubElement(padre, tag, attr)
    if texto is not None:
        e.text = str(texto)
    return e


def guardar(raiz, path):
    xml_lindo(raiz)
    with open(path, "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8" ?>\n')
        f.write(ET.tostring(raiz, encoding="unicode"))
        f.write("\n")


# ============================================================== 1) modelo base
def armar_modelo():
    if not os.path.isfile(MODELO_ORIGINAL):
        raise FileNotFoundError("No encuentro %s" % MODELO_ORIGINAL)
    txt = open(MODELO_ORIGINAL, encoding="utf-8").read()
    # posiciones originales del Rajagopal
    raiz = ET.fromstring(txt)
    orig = {}
    for mk in raiz.iter("Marker"):
        loc = np.array([float(v) for v in mk.find("location").text.split()])
        orig[mk.get("name")] = (mk.find("socket_parent_frame").text.split("/")[-1], loc)

    # ubicacion inicial de los marcadores libres con el estatico de referencia
    est = SELECCION[PACIENTE_REFERENCIA][0]
    nombres, d, _ = leer_trc(os.path.join(CARPETA_OS, PACIENTE_REFERENCIA, est + ".trc"))
    m = {n: np.nanmean(d[:, i], axis=0) / 1000.0 for i, n in enumerate(nombres)}   # en metros
    hjc_r, hjc_l = hjc_harrington({k: v * 1000 for k, v in m.items()})
    m["_HJC_R"], m["_HJC_L"] = hjc_r / 1000, hjc_l / 1000

    def loc_modelo(n):
        return orig[n][1]
    segmentos = {
        "pelvis": [("RASIS", loc_modelo("RASI")), ("LASIS", loc_modelo("LASI")),
                   ("RPSIS", loc_modelo("RPSI")), ("LPSIS", loc_modelo("LPSI"))],
        "femur_r": [("_HJC_R", np.zeros(3)), ("R_LKNEE", loc_modelo("RLFC")), ("R_MKNEE", loc_modelo("RMFC"))],
        "femur_l": [("_HJC_L", np.zeros(3)), ("L_LKNEE", loc_modelo("LLFC")), ("L_MKNEE", loc_modelo("LMFC"))],
        "tibia_r": [("_KJC_R", loc_modelo("RKJC")), ("R_LMAL", loc_modelo("RLMAL")), ("R_MMAL", loc_modelo("RMMAL"))],
        "tibia_l": [("_KJC_L", loc_modelo("LKJC")), ("L_LMAL", loc_modelo("LLMAL")), ("L_MMAL", loc_modelo("LMMAL"))],
        "torso": [("RACR", loc_modelo("RACR")), ("LACR", loc_modelo("LACR")),
                  ("C7", loc_modelo("C7")), ("CLAV", loc_modelo("CLAV"))],
    }
    m["_KJC_R"] = (m["R_LKNEE"] + m["R_MKNEE"]) / 2
    m["_KJC_L"] = (m["L_LKNEE"] + m["L_MKNEE"]) / 2
    transf, escalas = {}, {}
    for seg, pares in segmentos.items():
        s, R, t = umeyama(np.array([p[1] for p in pares]), np.array([m[p[0]] for p in pares]))
        transf[seg] = (s, R, t)
        escalas[seg] = s

    nuevos = []
    for n, cuerpo, ref in ANATOMICOS:
        # fixed=false: con su peso definen la postura del estatico y DESPUES se reubican sobre
        # el marcador de piel (los marcadores de piel de ASIS y rodillas estan 2-6 cm por fuera
        # del punto oseo del modelo; si quedaran fijos, la IK de la marcha arrastraria ese error)
        nuevos.append((n, cuerpo, orig[ref][1], False))
    for n, cuerpo in LIBRES:
        if n in PIE_LIBRES:
            loc = np.array(PIE_LIBRES[n])
        else:
            s, R, t = transf[cuerpo]
            loc = R.T @ (m[n] - t) / s
        nuevos.append((n, cuerpo, loc, False))

    # reemplazar el MarkerSet del modelo
    ini = txt.index("<MarkerSet")
    fin = txt.index("</MarkerSet>") + len("</MarkerSet>")
    bloques = []
    for n, cuerpo, loc, fijo in nuevos:
        bloques.append('\t\t\t\t<Marker name="%s">\n\t\t\t\t\t<socket_parent_frame>/bodyset/%s</socket_parent_frame>\n'
                       '\t\t\t\t\t<location>%.6f %.6f %.6f</location>\n\t\t\t\t\t<fixed>%s</fixed>\n\t\t\t\t</Marker>'
                       % (n, cuerpo, loc[0], loc[1], loc[2], "true" if fijo else "false"))
    nuevo_ms = '<MarkerSet name="markerset">\n\t\t\t<objects>\n%s\n\t\t\t</objects>\n\t\t\t<groups />\n\t\t</MarkerSet>' \
               % "\n".join(bloques)
    txt = txt[:ini] + nuevo_ms + txt[fin:]

    # bloquear brazos
    def bloquear(mo):
        bloque = mo.group(0)
        return re.sub(r"<locked>false</locked>", "<locked>true</locked>", bloque)
    for c in BLOQUEAR:
        for lado in "rl":
            patron = r'<Coordinate name="%s_%s">.*?</Coordinate>' % (c, lado)
            txt = re.sub(patron, bloquear, txt, flags=re.S)
    txt = txt.replace('<Model name="', '<Model name="Leeds_', 1)

    os.makedirs(CARPETA_MODELO, exist_ok=True)
    with open(os.path.join(CARPETA_MODELO, NOMBRE_MODELO), "w", encoding="utf-8") as f:
        f.write(txt)
    ET.fromstring(txt)   # control: el XML quedo bien formado
    return len(nuevos), escalas


# ============================================================== 2) setups
def ruta(*partes):
    """Ruta absoluta con barras '/' (OpenSim en Windows se confunde con rutas relativas y barras mezcladas)."""
    return os.path.join(*partes).replace("\\", "/")


def tarea_marcador(padre, nombre, peso):
    t = sub(padre, "IKMarkerTask", name=nombre)
    sub(t, "apply", "true" if peso > 0 else "false")
    sub(t, "weight", peso)


def setup_scale(suj, estatico, masa, od):
    # OpenSim 4.6: el modelo generico se busca desde la carpeta de trabajo (ruta absoluta), pero
    # los archivos de marcadores y de salida se buscan desde la carpeta del setup (solo el nombre).
    _, d, t = leer_trc(os.path.join(od, estatico + ".trc"))
    rango = "%g %g" % (t[0], t[-1])
    doc = ET.Element("OpenSimDocument", Version="40000")
    st = sub(doc, "ScaleTool", name=suj)
    sub(st, "mass", "%.2f" % masa)
    sub(st, "height", -1)
    sub(st, "age", -1)
    sub(st, "notes", "Escalado %s con %s (generado por armar_escalado_ik.py)" % (suj, estatico))
    gm = sub(st, "GenericModelMaker")
    sub(gm, "model_file", ruta(CARPETA_MODELO, NOMBRE_MODELO))
    sub(gm, "marker_set_file", "Unassigned")
    ms = sub(st, "ModelScaler")
    sub(ms, "apply", "true")
    sub(ms, "scaling_order", " measurements")
    mset = sub(ms, "MeasurementSet", name="mediciones")
    objs = sub(mset, "objects")
    for nombre, pares, cuerpos in MEDICIONES:
        me = sub(objs, "Measurement", name=nombre)
        sub(me, "apply", "true")
        mps = sub(me, "MarkerPairSet")
        o2 = sub(mps, "objects")
        for a, b in pares:
            mp = sub(o2, "MarkerPair")
            sub(mp, "markers", " %s %s" % (a, b))
        sub(mps, "groups")
        bss = sub(me, "BodyScaleSet")
        o3 = sub(bss, "objects")
        for c in cuerpos:
            bs = sub(o3, "BodyScale", name=c)
            sub(bs, "axes", " X Y Z")
        sub(bss, "groups")
    sub(mset, "groups")
    ss = sub(ms, "ScaleSet", name="escalas_manuales")
    sub(ss, "objects")
    sub(ss, "groups")
    sub(ms, "marker_file", estatico + ".trc")
    sub(ms, "time_range", rango)
    sub(ms, "preserve_mass_distribution", "true")
    sub(ms, "output_model_file", suj + "_solo_escalado.osim")
    sub(ms, "output_scale_file", suj + "_factores_escala.xml")
    mp = sub(st, "MarkerPlacer")
    sub(mp, "apply", "true")
    ts = sub(mp, "IKTaskSet", name="tareas_estatico")
    o4 = sub(ts, "objects")
    for n, _, _ in ANATOMICOS:
        tarea_marcador(o4, n, PESOS_ESTATICO.get(n, 0))
    for n, _ in LIBRES:
        tarea_marcador(o4, n, 0)
    sub(ts, "groups")
    sub(mp, "marker_file", estatico + ".trc")
    sub(mp, "coordinate_file", "Unassigned")
    sub(mp, "time_range", rango)
    sub(mp, "output_motion_file", suj + "_pose_estatico.mot")
    sub(mp, "output_model_file", suj + "_escalado.osim")
    sub(mp, "output_marker_file", suj + "_marcadores_escalado.xml")
    sub(mp, "max_marker_movement", -1)
    guardar(doc, os.path.join(od, "setup_scale.xml"))


def setup_ik(suj, walk, od):
    nombres, d, t = leer_trc(os.path.join(od, walk + ".trc"))
    doc = ET.Element("OpenSimDocument", Version="40000")
    ik = sub(doc, "InverseKinematicsTool", name=walk)
    sub(ik, "results_directory", ruta(od))
    sub(ik, "model_file", ruta(od, suj + "_escalado.osim"))
    sub(ik, "constraint_weight", "Inf")
    sub(ik, "accuracy", "1e-05")
    ts = sub(ik, "IKTaskSet", name="tareas_marcha")
    o = sub(ts, "objects")
    for n in nombres:                     # solo los marcadores que tiene esta caminata
        if n in PESOS_IK:
            tarea_marcador(o, n, PESOS_IK[n])
    sub(ts, "groups")
    sub(ik, "marker_file", ruta(od, walk + ".trc"))
    sub(ik, "coordinate_file", "Unassigned")
    sub(ik, "time_range", "%g %g" % (t[0], t[-1]))
    sub(ik, "report_errors", "true")
    sub(ik, "output_motion_file", ruta(od, "ik_" + walk + ".mot"))
    sub(ik, "report_marker_locations", "false")
    guardar(doc, os.path.join(od, "setup_ik_%s.xml" % walk))


# ============================================================== 3) script para OpenSim
RUNNER = r'''# -*- coding: utf-8 -*-
# correr_scale_ik_en_opensim.py  (generado por armar_escalado_ik.py)
# Correr desde OpenSim 4.x:  Scripts -> Run...  -> elegir este archivo.
# Escala a cada paciente (Scale) y corre la cinematica inversa (IK) de sus caminatas.
# El avance queda en Final/OpenSim_archivos/estado_scale_ik.txt
import org.opensim.modeling as osim
import sys

OS = "__CARPETA_OS__"
MODELO = OS + "/modelo/__MODELO__"
TODOS = __SUJETOS__

# --- PRUEBA: primero solo LLJ_116 y solo el Scale. Cuando este bien, poner SOLO_PRUEBA = False
SOLO_PRUEBA = False
if SOLO_PRUEBA:
    SUJETOS = [s for s in TODOS if s[0] == "LLJ_116"]
    HACER_IK = False
else:
    SUJETOS = TODOS
    HACER_IK = True
HACER_SCALE = True

estado = open(OS + "/estado_scale_ik.txt", "w")
def nota(t):
    print(t)
    estado.write(t + "\n")
    estado.flush()

# control: que el modelo base abra
try:
    m = osim.Model(MODELO)
    m.initSystem()
    nota("Modelo base ok: " + MODELO)
except:
    nota("ERROR al abrir el modelo base: " + str(sys.exc_info()[1]))

for suj, walks in SUJETOS:
    carp = OS + "/" + suj
    if HACER_SCALE:
        try:
            ok = osim.ScaleTool(carp + "/setup_scale.xml").run()
            nota(suj + " Scale: " + ("ok" if ok else "FALLO"))
        except:
            nota(suj + " Scale ERROR: " + str(sys.exc_info()[1]))
            continue
    if HACER_IK:
        for w in walks:
            try:
                ok = osim.InverseKinematicsTool(carp + "/setup_ik_" + w + ".xml").run()
                nota(suj + " IK " + w + ": " + ("ok" if ok else "FALLO"))
            except:
                nota(suj + " IK " + w + " ERROR: " + str(sys.exc_info()[1]))
nota("FIN")
estado.close()
'''


# ============================================================== principal
def main():
    print("Carpeta Final:", CARPETA_FINAL)
    n, escalas = armar_modelo()
    print("Modelo base: %s (%d marcadores, brazos bloqueados)" % (os.path.join(CARPETA_MODELO, NOMBRE_MODELO), n))
    print("  control con %s: factores segmento referencia/modelo = %s" % (
        PACIENTE_REFERENCIA, ", ".join("%s %.2f" % kv for kv in escalas.items())))

    masas = {}
    with open(os.path.join(CARPETA_OS, "estaticos.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter=";"):
            if r["masa_plataformas_kg"]:
                masas[r["sujeto"]] = float(r["masa_plataformas_kg"])

    hechos = []
    for suj, (est, walks) in SELECCION.items():
        od = os.path.join(CARPETA_OS, suj)
        if not os.path.isfile(os.path.join(od, est + ".trc")):
            print("  %s: falta %s.trc (correr antes convertir_c3d_a_opensim.py)" % (suj, est))
            continue
        setup_scale(suj, est, masas[suj], od)
        ok = []
        for w in walks:
            if os.path.isfile(os.path.join(od, w + ".trc")):
                setup_ik(suj, w, od)
                ok.append(w)
            else:
                print("  %s: falta %s.trc" % (suj, w))
        hechos.append((suj, ok))
        print("  %s: masa %.1f kg, Scale + IK de %s" % (suj, masas[suj], ", ".join(ok)))

    runner = RUNNER.replace("__CARPETA_OS__", ruta(CARPETA_OS)) \
                   .replace("__MODELO__", NOMBRE_MODELO).replace("__SUJETOS__", repr(hechos))
    archivo_runner = os.path.join(CARPETA_FINAL, "correr_scale_ik_en_opensim.py")
    with open(archivo_runner, "w", encoding="utf-8") as f:
        f.write(runner)
    print("\nListo. Ahora en OpenSim: Scripts -> Run... -> %s" % archivo_runner)


if __name__ == "__main__":
    main()

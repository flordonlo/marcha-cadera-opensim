# -*- coding: utf-8 -*-
"""
convertir_c3d_a_opensim.py
Proyecto final Biomecanica Computacional - Cadera post-ATC (dataset Lunn et al. 2025, Leeds)
Paso P1: conversion de los C3D a archivos de OpenSim para los 11 pacientes elegidos.

COMO USARLO (Spyder):
  1. Guardar este archivo dentro de la carpeta "Final".
  2. Abrirlo en Spyder y correrlo con F5 (Run file).
  No hay que tocar rutas: el script busca los C3D dentro de  Final/Pacientes
  (en cualquier subcarpeta) y guarda todo en  Final/OpenSim_archivos .

QUE GENERA, por paciente, en Final/OpenSim_archivos/LLJ_xxx/ :
  static_XX.trc        marcadores del estatico        -> Scale
  walk_XX.trc          marcadores de cada caminata    -> Inverse Kinematics
  walk_XX_grf.mot      fuerzas de reaccion por pie    -> Inverse Dynamics
  walk_XX_grf.xml      External Loads (pie der = calcn_r, izq = calcn_l)
y en Final/OpenSim_archivos/ :
  resumen_conversion.csv   un renglon por caminata, con controles de calidad
  ciclos_marcha.csv        cada ciclo (talon a talon del mismo pie) y si sirve para cinetica
  estaticos.csv            masa medida en las plataformas en el estatico (control)

DECISIONES DE PROCESAMIENTO (verificadas en LLJ_116):
  - Ejes: el laboratorio tiene Z arriba y se camina a lo largo de Y (+Y o -Y segun el intento).
    Se rota a la convencion de OpenSim: X = direccion de marcha, Y = arriba, Z = derecha.
  - Marcadores en mm. Marcadores perdidos (guardados como 0,0,0) y saltos aislados (>3 cm de la
    mediana movil de 9 cuadros) se anulan; huecos de hasta 10 cuadros (0,1 s) se rellenan por
    interpolacion lineal y los mas largos quedan vacios (OpenSim los ignora en la IK).
  - Plataformas AMTI (tipo 2): centro de presion calculado con fuerzas y momentos del C3D.
    Fuerzas filtradas (Butterworth 4to orden, sin desfase, 15 Hz); si Fz < 20 N se pone en cero.
  - Cada plataforma se asigna al pie cuyo talon/metatarso esta mas cerca del centro de presion.
  - Un ciclo tiene "cinetica valida" si todo el apoyo de ese pie cae sobre una plataforma.
  - Eventos de contacto y despegue: los que trae el C3D.
Requiere: numpy y scipy (vienen con Anaconda).
"""
import csv
import os
import struct

import numpy as np
from scipy.signal import butter, filtfilt

# ============================================================== CONFIGURACION
try:
    CARPETA_FINAL = os.path.dirname(os.path.abspath(__file__))
except NameError:                       # si se corre por celdas sin archivo guardado
    CARPETA_FINAL = os.getcwd()
CARPETA_DATOS = os.path.join(CARPETA_FINAL, "Pacientes")
CARPETA_SALIDA = os.path.join(CARPETA_FINAL, "OpenSim_archivos")
SUJETOS = []          # vacio = los 11 elegidos; o por ejemplo ["LLJ_116"] para probar uno


# ============================================================== LECTOR C3D
def _rd(f, fmt, off, en='<'):
    return struct.unpack_from(en + fmt, f, off)

def read_c3d(path):
    b = open(path, 'rb').read()
    pblock = b[0]
    pstart = (pblock - 1) * 512
    proc = b[pstart + 3]          # 84 Intel, 85 DEC, 86 MIPS
    en = '>' if proc == 86 else '<'
    def f32(x):
        return x
    # --- parametros
    params = {}
    groups = {}
    p = pstart + 4
    end = len(b)
    while p < end:
        nlen = struct.unpack_from('b', b, p)[0]
        gid = struct.unpack_from('b', b, p + 1)[0]
        if nlen == 0:
            break
        name = b[p + 2:p + 2 + abs(nlen)].decode('latin1').upper()
        q = p + 2 + abs(nlen)
        nxt = _rd(b, 'h', q, en)[0]
        nextp = q + nxt if nxt != 0 else end
        if gid < 0:
            groups[-gid] = name
        else:
            q += 2
            esz = struct.unpack_from('b', b, q)[0]; q += 1
            nd = b[q]; q += 1
            dims = list(b[q:q + nd]); q += nd
            n = int(np.prod(dims)) if dims else 1
            if esz == -1:
                raw = b[q:q + n]
                if nd >= 2:
                    w = dims[0]
                    val = [raw[i:i + w].decode('latin1').strip() for i in range(0, n, w)]
                else:
                    val = raw.decode('latin1').strip()
            else:
                code = {1: 'B', 2: 'h', 4: 'f'}[abs(esz)]
                val = np.array(struct.unpack_from(en + code * n, b, q))
                if nd >= 2:
                    val = val.reshape(dims[::-1])
            params.setdefault(gid, {})[name] = val
        if nxt == 0:
            break
        p = nextp
    P = {}
    for gid, d in params.items():
        P[groups.get(gid, str(gid))] = d
    # --- header
    npts = _rd(b, 'H', 2, en)[0]
    nan_per = _rd(b, 'H', 4, en)[0]   # analog samples per point frame * channels
    f1 = _rd(b, 'H', 6, en)[0]; f2 = _rd(b, 'H', 8, en)[0]
    scale = _rd(b, 'f', 12, en)[0]
    dstart = _rd(b, 'H', 16, en)[0]
    ratio = _rd(b, 'H', 18, en)[0]
    rate = _rd(b, 'f', 20, en)[0]
    nfr = f2 - f1 + 1
    nach = int(P['ANALOG'].get('USED', [0])[0]) if 'ANALOG' in P else 0
    ratio = nan_per // nach if nach else 0
    isfloat = scale < 0
    dt = 'f4' if isfloat else 'i2'
    rowlen = npts * 4 + nach * ratio
    data = np.frombuffer(b, dtype=np.dtype(dt).newbyteorder(en),
                         count=rowlen * nfr, offset=(dstart - 1) * 512).reshape(nfr, rowlen)
    pts = data[:, :npts * 4].reshape(nfr, npts, 4).astype(float)
    if not isfloat:
        pts[..., :3] *= scale
    resid = pts[..., 3]
    xyz = pts[..., :3].copy()
    xyz[resid < 0] = np.nan
    an = data[:, npts * 4:].reshape(nfr * ratio, nach).astype(float) if nach else None
    if nach:
        A = P['ANALOG']
        sc = np.asarray(A.get('SCALE', np.ones(nach)))[:nach]
        off = np.asarray(A.get('OFFSET', np.zeros(nach)))[:nach]
        gs = float(np.ravel(A.get('GEN_SCALE', [1]))[0])
        an = (an - off) * sc * gs
    labels = P['POINT']['LABELS']
    if 'LABELS2' in P['POINT']:
        labels = list(labels) + list(P['POINT']['LABELS2'])
    labels = list(labels)[:npts]
    alabels = list(P['ANALOG']['LABELS'])[:nach] if nach else []
    return dict(params=P, labels=labels, xyz=xyz, rate=rate, analog=an,
                alabels=alabels, arate=rate * ratio, first_frame=f1,
                units=P['POINT'].get('UNITS', 'mm'))


import csv
import os

import numpy as np
from scipy.signal import butter, filtfilt


# Pacientes elegidos y sus caminatas (de planilla_sujetos.xlsx, hoja Archivos_a_extraer)
ELEGIDOS = {
    "LLJ_116": ("static_01", ["walk_04", "walk_06", "walk_07"]),
    "LLJ_058": ("static_02", ["walk_01", "walk_02", "walk_03", "walk_06", "walk_08"]),
    "LLJ_063": ("static_02", ["walk_03", "walk_05", "walk_07", "walk_11", "walk_12", "walk_14"]),
    "LLJ_071": ("static_02", ["walk_03", "walk_04", "walk_05", "walk_06", "walk_07"]),
    "LLJ_072": ("static_01", ["walk_05", "walk_06", "walk_07", "walk_10", "walk_11"]),
    "LLJ_078": ("static_01", ["walk_03", "walk_06", "walk_07", "walk_09", "walk_10", "walk_11"]),
    "LLJ_079": ("static_01", ["walk_01", "walk_05", "walk_06", "walk_11", "walk_12", "walk_17"]),
    "LLJ_081": ("static_01", ["walk_05", "walk_07", "walk_08", "walk_09", "walk_10"]),
    "LLJ_092": ("static_01", ["walk_07", "walk_08", "walk_10", "walk_12", "walk_13"]),
    "LLJ_093": ("static_01", ["walk_03", "walk_04", "walk_06", "walk_08", "walk_10"]),
    "LLJ_099": ("static_01", ["walk_05", "walk_06", "walk_07", "walk_08", "walk_10"]),
}

FZ_UMBRAL = 20.0      # N
FC_FUERZAS = 15.0     # Hz
MAX_HUECO = 10        # cuadros (0.1 s) que se rellenan por interpolacion


# ----------------------------------------------------------------- utilidades
def lowpass(x, fs, fc, axis=0):
    b, a = butter(4, fc / (fs / 2.0))
    return filtfilt(b, a, x, axis=axis)


def limpiar_marcadores(xyz, umbral_mm=30.0):
    """Marca como faltantes (NaN):
    - los cuadros con el marcador en (0,0,0): asi guarda Vicon un marcador perdido;
    - los saltos aislados (marcador mal etiquetado o 'parpadeo'): puntos que se alejan mas de
      umbral_mm de la mediana movil de 9 cuadros de su propia trayectoria (detecta tramos
      erroneos de hasta 4 cuadros).
    Devuelve el arreglo limpio y la cantidad de puntos anulados por marcador."""
    out = xyz.copy()
    ceros = np.all(out == 0.0, axis=2)
    out[ceros] = np.nan
    n = out.shape[0]
    anulados = ceros.sum(axis=0)
    if n >= 9:
        pad = np.concatenate([out[:1].repeat(4, 0), out, out[-1:].repeat(4, 0)])
        ventanas = np.stack([pad[k:k + n] for k in range(9)])            # (9, n, m, 3)
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med = np.nanmedian(ventanas, axis=0)
        dist = np.linalg.norm(out - med, axis=2)
        salto = dist > umbral_mm
        out[salto] = np.nan
        anulados = anulados + salto.sum(axis=0)
    return out, anulados


def rellenar_huecos(xyz, max_gap):
    """Interpola huecos cortos (<= max_gap cuadros); deja NaN los largos."""
    out = xyz.copy()
    n = out.shape[0]
    t = np.arange(n)
    hueco_max = np.zeros(out.shape[1], dtype=int)
    for j in range(out.shape[1]):
        bad = np.isnan(out[:, j, 0])
        if not bad.any() or bad.all():
            hueco_max[j] = n if bad.all() else 0
            continue
        # largo de cada hueco
        idx = np.flatnonzero(np.diff(np.r_[0, bad.astype(int), 0]))
        for s, e in zip(idx[::2], idx[1::2]):
            hueco_max[j] = max(hueco_max[j], e - s)
            if e - s <= max_gap and s > 0 and e < n:
                for k in range(3):
                    out[s:e, j, k] = np.interp(t[s:e], t[~bad], out[~bad, j, k])
    return out, hueco_max


def rotacion_lab_a_opensim(adelante_lab):
    """Matriz R (3x3) tal que v_os = R @ v_lab. Lab: Z arriba. OpenSim: X adelante, Y arriba, Z derecha."""
    x = np.array([adelante_lab[0], adelante_lab[1], 0.0])
    x /= np.linalg.norm(x)
    y = np.array([0.0, 0.0, 1.0])
    z = np.cross(x, y)
    return np.vstack([x, y, z])


def eje_cardinal(v):
    """Redondea una direccion horizontal al eje de laboratorio mas cercano (+-X o +-Y)."""
    i = int(np.argmax(np.abs(v[:2])))
    out = np.zeros(3)
    out[i] = np.sign(v[i])
    return out


# ----------------------------------------------------------------- escritura
def escribir_trc(path, labels, xyz_mm, rate, t0):
    n, m, _ = xyz_mm.shape
    with open(path, "w", newline="") as f:
        f.write("PathFileType\t4\t(X/Y/Z)\t%s\n" % os.path.basename(path))
        f.write("DataRate\tCameraRate\tNumFrames\tNumMarkers\tUnits\tOrigDataRate\tOrigDataStartFrame\tOrigNumFrames\n")
        f.write("%g\t%g\t%d\t%d\tmm\t%g\t1\t%d\n" % (rate, rate, n, m, rate, n))
        f.write("Frame#\tTime\t" + "\t\t\t".join(labels) + "\t\t\n")
        f.write("\t\t" + "\t".join("X%d\tY%d\tZ%d" % (i + 1, i + 1, i + 1) for i in range(m)) + "\n")
        f.write("\n")
        for i in range(n):
            vals = []
            for j in range(m):
                for k in range(3):
                    v = xyz_mm[i, j, k]
                    vals.append("" if np.isnan(v) else "%.5f" % v)
            f.write("%d\t%.5f\t%s\n" % (i + 1, t0 + i / rate, "\t".join(vals)))


def escribir_mot(path, t, cols, data):
    with open(path, "w", newline="") as f:
        f.write("%s\nversion=1\nnRows=%d\nnColumns=%d\ninDegrees=yes\nendheader\n"
                % (os.path.basename(path), len(t), len(cols) + 1))
        f.write("time\t" + "\t".join(cols) + "\n")
        for i in range(len(t)):
            f.write("%.4f\t" % t[i] + "\t".join("%.6f" % v for v in data[i]) + "\n")


def escribir_external_loads(path, mot_name):
    bloques = []
    for lado in ("r", "l"):
        bloques.append(f"""			<ExternalForce name="pie_{lado}">
				<applied_to_body>calcn_{lado}</applied_to_body>
				<force_expressed_in_body>ground</force_expressed_in_body>
				<point_expressed_in_body>ground</point_expressed_in_body>
				<force_identifier>ground_force_{lado}_v</force_identifier>
				<point_identifier>ground_force_{lado}_p</point_identifier>
				<torque_identifier>ground_torque_{lado}_</torque_identifier>
				<data_source_name>Unassigned</data_source_name>
			</ExternalForce>""")
    xml = f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40000">
	<ExternalLoads name="externalloads">
		<objects>
{chr(10).join(bloques)}
		</objects>
		<groups />
		<datafile>{mot_name}</datafile>
	</ExternalLoads>
</OpenSimDocument>
"""
    with open(path, "w") as f:
        f.write(xml)


# ----------------------------------------------------------------- plataformas
def plataformas(c):
    """Devuelve, por plataforma, fuerza (N), COP (mm) y momento libre vertical (Nmm) en ejes de laboratorio."""
    P = c["params"]["FORCE_PLATFORM"]
    A = c["analog"]
    fs = c["arate"]
    corners = np.asarray(P["CORNERS"], float)          # (nplat, 4, 3)
    origin = np.asarray(P["ORIGIN"], float)            # (nplat, 3)
    chans = np.asarray(P["CHANNEL"], int)              # (nplat, 6)
    types = np.ravel(P["TYPE"])
    out = []
    for p in range(corners.shape[0]):
        if types[p] != 2:
            raise ValueError("Plataforma tipo %d no soportada" % types[p])
        cs = corners[p]
        ex = cs[0] - cs[1]; ex /= np.linalg.norm(ex)
        ey = cs[0] - cs[3]; ey /= np.linalg.norm(ey)
        ez = np.cross(ex, ey)
        Rp = np.column_stack([ex, ey, ez])           # plataforma -> lab
        centro = cs.mean(axis=0)
        ch = chans[p] - 1
        F = A[:, ch[:3]].copy()
        M = A[:, ch[3:]].copy()
        if len(F) > 60:   # el estatico tiene muy pocas muestras: no se filtra
            F = lowpass(F, fs, FC_FUERZAS)
            M = lowpass(M, fs, FC_FUERZAS)
        h = abs(origin[p, 2])                          # superficie por encima del transductor
        fz = F[:, 2]
        contacto = np.abs(fz) > FZ_UMBRAL
        cop_loc = np.zeros((len(fz), 3))
        with np.errstate(divide="ignore", invalid="ignore"):
            cop_loc[:, 0] = (-h * F[:, 0] - M[:, 1]) / fz
            cop_loc[:, 1] = (-h * F[:, 1] + M[:, 0]) / fz
        cop_loc[:, :2] += origin[p, :2]               # respecto del centro de la superficie
        tz = M[:, 2] - (cop_loc[:, 0] - origin[p, 0]) * F[:, 1] + (cop_loc[:, 1] - origin[p, 1]) * F[:, 0]
        cop_loc[~contacto] = 0.0
        F[~contacto] = 0.0
        tz[~contacto] = 0.0
        F_lab = F @ Rp.T
        cop_lab = centro + cop_loc @ Rp.T
        T_lab = np.outer(tz, ez)                      # momento libre (vertical)
        out.append(dict(F=F_lab, cop=cop_lab, T=T_lab, contacto=contacto,
                        xmin=cs[:, 0].min(), xmax=cs[:, 0].max(),
                        ymin=cs[:, 1].min(), ymax=cs[:, 1].max()))
    return out


def tramos(mask):
    idx = np.flatnonzero(np.diff(np.r_[0, mask.astype(int), 0]))
    return list(zip(idx[::2], idx[1::2]))


# ----------------------------------------------------------------- eventos
def eventos(c):
    E = c["params"].get("EVENT", {})
    if not E or int(np.ravel(E.get("USED", [0]))[0]) == 0:
        return {}
    labels = list(E["LABELS"])
    times = np.asarray(E["TIMES"], float)
    times = times[:, 1] + times[:, 0] * 60.0
    ctx = list(E.get("CONTEXTS", [""] * len(labels)))
    ev = {"RHS": [], "LHS": [], "RTO": [], "LTO": []}
    for i, lab in enumerate(labels):
        lab = lab.upper().strip()
        cx = ctx[i].upper() if i < len(ctx) else ""
        if lab in ev:
            ev[lab].append(times[i])
        elif lab in ("FOOT STRIKE", "FOOT OFF"):
            k = ("R" if cx.startswith("R") else "L") + ("HS" if lab == "FOOT STRIKE" else "TO")
            ev[k].append(times[i])
    return {k: sorted(v) for k, v in ev.items()}


# ----------------------------------------------------------------- un intento
def convertir_caminata(c3d_path, out_dir, nombre):
    c = read_c3d(c3d_path)
    rate = c["rate"]
    t0 = (c["first_frame"] - 1) / rate
    labels = c["labels"]
    xyz = c["xyz"]
    if str(c["units"]).strip().lower() == "m":
        xyz = xyz * 1000.0
    xyz, anulados = limpiar_marcadores(xyz)
    xyz, huecos = rellenar_huecos(xyz, MAX_HUECO)

    # direccion de marcha (con la pelvis)
    pel = [n for n in ("RPSIS", "LPSIS", "RASIS", "LASIS") if n in labels]
    pm = np.nanmean(xyz[:, [labels.index(n) for n in pel]], axis=1)
    validos = ~np.isnan(pm[:, 0])
    avance = pm[validos][-1] - pm[validos][0]
    adelante = eje_cardinal(avance)
    R = rotacion_lab_a_opensim(adelante)
    velocidad = np.linalg.norm(avance[:2]) / (validos.sum() / rate) / 1000.0

    xyz_os = xyz @ R.T
    escribir_trc(os.path.join(out_dir, nombre + ".trc"), labels, xyz_os, rate, t0)

    # fuerzas
    pls = plataformas(c)
    fs = c["arate"]
    n_an = c["analog"].shape[0]
    t_an = t0 + np.arange(n_an) / fs
    pies = {"r": dict(F=np.zeros((n_an, 3)), cop=np.zeros((n_an, 3)), T=np.zeros((n_an, 3))),
            "l": dict(F=np.zeros((n_an, 3)), cop=np.zeros((n_an, 3)), T=np.zeros((n_an, 3)))}
    asignacion = []
    alertas = []
    ratio = int(round(fs / rate))
    ev = eventos(c)
    for ip, pl in enumerate(pls):
        for s, e in tramos(pl["contacto"]):
            if e - s < 0.05 * fs:          # contactos de menos de 50 ms: ruido
                continue
            # 1) que pie esta APOYADO sobre la plataforma (bajo y dentro de sus bordes) en cada cuadro
            fr = np.clip(np.arange(s, e, ratio) // ratio, 0, xyz.shape[0] - 1)
            score = {}
            for lado, mk in (("r", ("R_CALC", "RMT2", "RMT5")), ("l", ("L_CALC", "LMT2", "LMT5"))):
                ids = [labels.index(m) for m in mk if m in labels]
                pts = xyz[:, ids, :]
                vel = np.linalg.norm(np.gradient(pts[..., :2], axis=0), axis=-1) * rate   # mm/s
                pts, vel = pts[fr], vel[fr]
                # marcador apoyado = quieto (< 0,25 m/s), bajo (< 8 cm) y dentro de la plataforma
                apoyado = ((vel < 250) & (pts[..., 2] < 80) &
                           (pts[..., 0] > pl["xmin"] - 20) & (pts[..., 0] < pl["xmax"] + 20) &
                           (pts[..., 1] > pl["ymin"] - 20) & (pts[..., 1] < pl["ymax"] + 20))
                score[lado] = np.nanmean(apoyado.any(axis=1))
            # 2) que pie tiene un contacto de talon (evento del C3D) al inicio del contacto
            t_ini = t_an[s]
            por_evento = [ld for ld in ("r", "l")
                          if any(abs(x - t_ini) < 0.06 for x in ev.get(ld.upper() + "HS", []))]
            if len(por_evento) == 1:
                lado = por_evento[0]
            else:
                lado = max(score, key=score.get)
            otro = "l" if lado == "r" else "r"
            if score[lado] < 0.5:
                alertas.append("P%d: el pie %s casi no aparece apoyado sobre la plataforma" % (ip + 1, lado.upper()))
            contaminada = score[otro] > 0.05   # el otro pie tambien apoyado sobre la misma plataforma
            if contaminada:
                alertas.append("P%d: los dos pies apoyados en la plataforma (%.0f%% del contacto) -> "
                               "ese apoyo NO sirve para cinetica" % (ip + 1, 100 * score[otro]))
            # el COP tiene que estar sobre la plataforma
            cop_tramo = pl["cop"][s:e]
            fuera = ((cop_tramo[:, 0] < pl["xmin"] - 5) | (cop_tramo[:, 0] > pl["xmax"] + 5) |
                     (cop_tramo[:, 1] < pl["ymin"] - 5) | (cop_tramo[:, 1] > pl["ymax"] + 5)).mean()
            if fuera > 0.05:
                alertas.append("P%d: COP fuera de la plataforma en %.0f%% del apoyo" % (ip + 1, 100 * fuera))
            if np.any(pies[lado]["F"][s:e, 2] != 0):
                alertas.append("pie %s en dos plataformas a la vez" % lado.upper())
            pies[lado]["F"][s:e] = pl["F"][s:e]
            pies[lado]["T"][s:e] = pl["T"][s:e]
            pies[lado]["cop"][s:e] = pl["cop"][s:e]
            asignacion.append(dict(plataforma=ip + 1, pie=lado.upper(), t_ini=t_an[s], t_fin=t_an[e - 1],
                                   contaminada=contaminada))

    cols, data = [], []
    for lado in ("r", "l"):
        F = pies[lado]["F"] @ R.T
        P = (pies[lado]["cop"] @ R.T) / 1000.0
        T = (pies[lado]["T"] @ R.T) / 1000.0
        sin = pies[lado]["F"][:, 2] == 0
        P[sin] = 0.0
        cols += ["ground_force_%s_v%s" % (lado, a) for a in "xyz"]
        cols += ["ground_force_%s_p%s" % (lado, a) for a in "xyz"]
        cols += ["ground_torque_%s_%s" % (lado, a) for a in "xyz"]
        data += [F, P, T]
    data = np.hstack(data)
    mot = nombre + "_grf.mot"
    escribir_mot(os.path.join(out_dir, mot), t_an, cols, data)
    escribir_external_loads(os.path.join(out_dir, nombre + "_grf.xml"), mot)

    # ciclos de marcha
    ciclos = []
    for lado in ("R", "L"):
        hs = ev.get(lado + "HS", [])
        to = ev.get(lado + "TO", [])
        for a, b in zip(hs[:-1], hs[1:]):
            tos = [x for x in to if a < x < b]
            despegue = tos[0] if tos else np.nan
            # cinetica valida si TODO el apoyo (a..despegue) cae dentro de una asignacion de ese pie
            ok = False
            for asg in asignacion:
                if asg["pie"] == lado and not asg["contaminada"] and asg["t_ini"] <= a + 0.02 and not np.isnan(despegue) \
                        and asg["t_fin"] >= despegue - 0.02:
                    ok = True
            ciclos.append(dict(lado=lado, t_contacto=round(a, 3), t_despegue=round(despegue, 3),
                               t_contacto_sig=round(b, 3), duracion=round(b - a, 3),
                               apoyo_pct=round(100 * (despegue - a) / (b - a), 1) if not np.isnan(despegue) else "",
                               cinetica_valida="si" if ok else "no"))

    peor = sorted(zip(labels, huecos), key=lambda x: -x[1])[:3]
    resumen = dict(
        archivo=nombre, cuadros=xyz.shape[0], t_ini=round(t0, 3), t_fin=round(t0 + (xyz.shape[0] - 1) / rate, 3),
        marcadores=len(labels),
        direccion_lab=("+" if adelante.sum() > 0 else "-") + ("X" if adelante[0] else "Y"),
        velocidad_m_s=round(velocidad, 2),
        huecos_largos="; ".join("%s %d" % p for p in peor if p[1] > MAX_HUECO),
        puntos_corregidos="; ".join("%s %d" % (l, k) for l, k in zip(labels, anulados) if k > 0),
        plataformas="; ".join("P%d->%s (%.2f-%.2f s)%s" % (a["plataforma"], a["pie"], a["t_ini"], a["t_fin"],
                                                            " CONTAMINADA" if a["contaminada"] else "")
                              for a in asignacion),
        ciclos_R=sum(1 for x in ciclos if x["lado"] == "R"),
        ciclos_L=sum(1 for x in ciclos if x["lado"] == "L"),
        ciclos_cinetica_R=sum(1 for x in ciclos if x["lado"] == "R" and x["cinetica_valida"] == "si"),
        ciclos_cinetica_L=sum(1 for x in ciclos if x["lado"] == "L" and x["cinetica_valida"] == "si"),
        alertas="; ".join(alertas),
    )
    return resumen, ciclos


def convertir_estatico(c3d_path, out_dir, nombre):
    c = read_c3d(c3d_path)
    rate = c["rate"]
    labels = c["labels"]
    xyz = c["xyz"]
    if str(c["units"]).strip().lower() == "m":
        xyz = xyz * 1000.0
    xyz = xyz.copy()
    xyz[np.all(xyz == 0.0, axis=2)] = np.nan          # marcador perdido guardado como (0,0,0)
    media = np.nanmean(xyz, axis=0)
    # orientacion: hacia donde mira el paciente (de PSIS a ASIS)
    def pt(n):
        return media[labels.index(n)] if n in labels else np.full(3, np.nan)
    asis = np.nanmean([pt("RASIS"), pt("LASIS")], axis=0)
    psis = np.nanmean([pt("RPSIS"), pt("LPSIS")], axis=0)
    adelante = eje_cardinal(asis - psis)
    R = rotacion_lab_a_opensim(adelante)
    rep = np.repeat((media @ R.T)[None], 10, axis=0)       # 10 cuadros iguales (0.09 s)
    escribir_trc(os.path.join(out_dir, nombre + ".trc"), labels, rep, rate, 0.0)
    faltan = [l for l in labels if np.isnan(media[labels.index(l), 0])]
    # peso medido en las plataformas (control contra la masa de la planilla)
    peso = np.nan
    if c["analog"] is not None and "FORCE_PLATFORM" in c["params"]:
        try:
            pls = plataformas(c)
            peso = sum(np.abs(np.mean(p["F"][:, 2])) for p in pls) / 9.81
        except Exception:
            pass
    return dict(archivo=nombre, marcadores=len(labels), sin_dato=", ".join(faltan),
                masa_plataformas_kg=round(peso, 1) if not np.isnan(peso) else "")


# ----------------------------------------------------------------- principal
def es_carpeta_de(carpeta, sujeto):
    """Acepta 'LLJ_116', 'LLJ_116_v1.0', 'llj_116 (1)', etc."""
    b = os.path.basename(carpeta).upper()
    return b.startswith(sujeto.upper()) and (len(b) == len(sujeto) or not b[len(sujeto)].isdigit())


def buscar(datos, sujeto, nombre):
    """Busca nombre (p.ej. 'walk_04') en la carpeta del sujeto. Acepta 'walk_04_.c3d', 'walk_04.c3d', etc."""
    for raiz, _, archivos in os.walk(datos):
        if es_carpeta_de(raiz, sujeto):
            for f in archivos:
                fl = f.lower()
                if fl.endswith(".c3d") and fl.startswith(nombre.lower()) and \
                        not fl[len(nombre):len(nombre) + 1].isdigit():
                    return os.path.join(raiz, f)
    return None


# ============================================================== PRINCIPAL
def main():
    print("Carpeta Final :", CARPETA_FINAL)
    print("Datos         :", CARPETA_DATOS)
    print("Salida        :", CARPETA_SALIDA)
    if not os.path.isdir(CARPETA_DATOS):
        raise FileNotFoundError("No existe la carpeta %s. Este archivo tiene que estar en la carpeta Final, "
                                "al lado de la carpeta Pacientes." % CARPETA_DATOS)
    sujetos = SUJETOS or list(ELEGIDOS)
    os.makedirs(CARPETA_SALIDA, exist_ok=True)
    filas, todos_ciclos, estaticos = [], [], []
    for suj in sujetos:
        est, walks = ELEGIDOS[suj]
        od = os.path.join(CARPETA_SALIDA, suj)
        print("==", suj)
        if not any(es_carpeta_de(r, suj) for r, _, _ in os.walk(CARPETA_DATOS)):
            print("   no esta la carpeta %s dentro de Pacientes. Carpetas encontradas: %s"
                  % (suj, ", ".join(sorted(os.listdir(CARPETA_DATOS)))[:300]))
            continue
        os.makedirs(od, exist_ok=True)
        p = buscar(CARPETA_DATOS, suj, est)
        if p is None:
            print("   FALTA", est)
        else:
            r = convertir_estatico(p, od, est)
            r["sujeto"] = suj
            estaticos.append(r)
            print("   %s: %d marcadores, masa en plataformas %s kg" % (est, r["marcadores"], r["masa_plataformas_kg"]))
        for w in walks:
            p = buscar(CARPETA_DATOS, suj, w)
            if p is None:
                print("   FALTA", w)
                filas.append(dict(sujeto=suj, archivo=w, alertas="archivo no encontrado"))
                continue
            try:
                r, cic = convertir_caminata(p, od, w)
            except Exception as ex:   # un intento roto no frena el lote
                print("   ERROR en %s: %s" % (w, ex))
                filas.append(dict(sujeto=suj, archivo=w, alertas="ERROR: %s" % ex))
                continue
            r["sujeto"] = suj
            filas.append(r)
            for x in cic:
                x.update(sujeto=suj, archivo=w)
                todos_ciclos.append(x)
            print("   %s: %s, %.2f m/s, ciclos con cinetica R %d / L %d %s" % (
                w, r["direccion_lab"], r["velocidad_m_s"], r["ciclos_cinetica_R"],
                r["ciclos_cinetica_L"], ("| " + r["alertas"]) if r["alertas"] else ""))

    def volcar(nombre, filas, orden):
        with open(os.path.join(CARPETA_SALIDA, nombre), "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=orden, extrasaction="ignore", delimiter=";")
            w.writeheader()
            for x in filas:
                w.writerow(x)

    volcar("resumen_conversion.csv", filas,
           ["sujeto", "archivo", "cuadros", "t_ini", "t_fin", "marcadores", "direccion_lab", "velocidad_m_s",
            "plataformas", "ciclos_R", "ciclos_L", "ciclos_cinetica_R", "ciclos_cinetica_L",
            "huecos_largos", "puntos_corregidos", "alertas"])
    volcar("ciclos_marcha.csv", todos_ciclos,
           ["sujeto", "archivo", "lado", "t_contacto", "t_despegue", "t_contacto_sig", "duracion",
            "apoyo_pct", "cinetica_valida"])
    volcar("estaticos.csv", estaticos, ["sujeto", "archivo", "marcadores", "masa_plataformas_kg", "sin_dato"])
    print("\nListo. Archivos en:", CARPETA_SALIDA)


if __name__ == "__main__":
    main()

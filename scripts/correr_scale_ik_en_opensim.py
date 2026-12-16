# -*- coding: utf-8 -*-
# correr_scale_ik_en_opensim.py  (generado por armar_escalado_ik.py)
# Correr desde OpenSim 4.x:  Scripts -> Run...  -> elegir este archivo.
# Escala a cada paciente (Scale) y corre la cinematica inversa (IK) de sus caminatas.
# El avance queda en Final/OpenSim_archivos/estado_scale_ik.txt
import org.opensim.modeling as osim
import sys

OS = "RUTA/A/Final/OpenSim_archivos"  # cambiar por la carpeta OpenSim_archivos (la escribe armar_escalado_ik.py)
MODELO = OS + "/modelo/Rajagopal_Leeds.osim"
TODOS = [('LLJ_116', ['walk_04', 'walk_06', 'walk_07']), ('LLJ_058', ['walk_01', 'walk_02', 'walk_03']), ('LLJ_063', ['walk_03', 'walk_05', 'walk_07', 'walk_12', 'walk_14']), ('LLJ_071', ['walk_03', 'walk_04', 'walk_05']), ('LLJ_072', ['walk_05', 'walk_06', 'walk_07']), ('LLJ_078', ['walk_03', 'walk_06', 'walk_09', 'walk_10']), ('LLJ_079', ['walk_01', 'walk_05', 'walk_06', 'walk_11', 'walk_17']), ('LLJ_081', ['walk_05', 'walk_07', 'walk_08']), ('LLJ_092', ['walk_07', 'walk_08', 'walk_10']), ('LLJ_093', ['walk_03', 'walk_04', 'walk_06']), ('LLJ_099', ['walk_05', 'walk_06', 'walk_07'])]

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

# Análisis biomecánico de la marcha tras artroplastia total de cadera

Comparación de la cinemática y los momentos articulares entre la cadera operada y la contralateral en pacientes con prótesis de cadera unilateral, mediante modelado musculoesquelético en OpenSim.

Trabajo final de **Biomecánica Computacional y Mecánica de los Fluidos** · Ingeniería Biomédica · Universidad Austral · 2026 · Docente: Wilber Rosales

![Modelo de Rajagopal escalado a un paciente durante la marcha](figuras/capturas_OpenSim/LLJ_079_marcha_costado.png)

## Datos

[Dataset abierto de Lunn et al. (2026)](https://doi.org/10.5518/1701) (CC BY 4.0): captura de movimiento (Vicon, 10 cámaras, 100 Hz) y plataformas de fuerza (AMTI, 1000 Hz) de 137 pacientes con artroplastia total de cadera. Se seleccionaron 11 pacientes con una sola cadera operada (6 del lado derecho y 5 del izquierdo). Los datos crudos no se incluyen en este repositorio por su tamaño.

## Pipeline

Todo el proceso está automatizado con scripts de Python, para que sea reproducible e igual en todos los pacientes:

| Paso | Script | Qué hace |
| --- | --- | --- |
| 1 | `convertir_c3d_a_opensim.py` | Convierte los C3D a marcadores (.trc), fuerzas por pie (.mot) y cargas externas (.xml). Rota ejes, limpia marcadores, filtra las fuerzas (Butterworth de 4.º orden, 15 Hz) y asigna cada plataforma a su pie. |
| 2 | `armar_escalado_ik.py` | Arma los archivos de configuración del escalado y la cinemática inversa a partir del modelo de Rajagopal et al. (2016). |
| 3 | `correr_scale_ik_en_opensim.py` | Corre el escalado y la cinemática inversa de los 11 pacientes con la API de OpenSim. |
| 4 | `revisar_resultados_p1.py` | Control de calidad: errores de marcadores, eventos y ciclos de marcha. |
| 5 | `corridas_p2.py` | Dinámica inversa y algoritmo de reducción de residuos (RRA). |
| 6 | `apoyo_simple.py` | Recorta los tramos de apoyo simple verificados y genera los momentos en N·m/kg y los residuos. |

Las instrucciones de los pasos 5 y 6 están en `scripts/LEEME_P2.md`.

## Resultados

- **Cinemática inversa:** 64 ciclos de marcha con error RMS medio de marcadores de **9,9 mm**, dentro de la referencia en todos los ciclos.
- **Cinemática:** casi simétrica entre lados. La única diferencia con p < 0,05 fue un rango frontal de cadera 1,3° menor en el lado operado (p = 0,007), que no alcanza el umbral corregido por Bonferroni y se interpreta como tendencia.
- **Momentos articulares** en 54 tramos de apoyo simple de 10 pacientes: curvas de forma similar y picos próximos entre lados (por ejemplo, 0,66 y 0,69 N·m/kg en el plano frontal de la cadera).

![Cinemática, lado operado vs. contralateral](figuras/fig_cinematica_operado_vs_contralateral.png)

![Momentos articulares en apoyo simple, 10 pacientes](resultados_apoyo_simple/Momentos_10_pacientes.png)

## Archivos

- `Informe_final_cadera_post_ATC.pdf`: informe técnico completo (25 páginas).
- `Presentacion_TP_Final_Biomecanica.pdf`: presentación oral.
- `scripts/`: el pipeline completo, de los C3D a los momentos articulares.
- `tablas/`: errores de escalado y de cinemática inversa, eventos del ciclo y comparación entre lados.
- `figuras/`: gráficos de cinemática y capturas del modelo en OpenSim.
- `resultados_apoyo_simple/`: momentos, residuos e intervalos verificados (ver `ABRIR_PRIMERO.txt`).

Requiere OpenSim 4.6 (con su API de Python) y Python 3 con NumPy y SciPy.

## Limitaciones

Muestra de 11 pacientes sin grupo control, error por tejido blando en los marcadores de la pelvis y residuos dinámicos que persisten después del RRA. Los resultados son descriptivos y no permiten afirmar causalidad.

## Equipo

Florencia Donlo · Amiel Poletti · Felicitas Soto

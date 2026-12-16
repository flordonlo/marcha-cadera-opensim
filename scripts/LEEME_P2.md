# Scripts de P2 · marcha post-ATC

Estos scripts se reconstruyeron a partir de los setups y resultados archivados. El piloto del RRA se hizo manualmente en la interfaz de OpenSim y está documentado en `3_Simulacion/dinamica_y_RRA/registro_primera_etapa/Piloto_manual/`.

## Dinámica inversa y RRA

Las corridas están en `3_Simulacion/dinamica_y_RRA/Corridas/` (una carpeta por caminata con sus setups, cargas y salidas). Hace falta OpenSim 4.6 y Python 3.10 o posterior con NumPy. Para usar la API de Python, instalá el paquete `opensim==4.6` en el entorno desde el que ejecutás el script y pasá `--motor api`. El modo CLI usa `opensim-cmd`. Ejecutar desde `3_Simulacion/scripts/`.

```bash
python corridas_p2.py ../dinamica_y_RRA/Corridas ../Corridas_regeneradas --listar
python corridas_p2.py ../dinamica_y_RRA/Corridas ../Corridas_regeneradas --motor api --ensayo LLJ_092/walk_07
```

Sin `--ensayo` se toman las 31 caminatas documentadas para reconstruir las corridas. La cantidad de caminatas procesadas y la cantidad de apoyos retenidos en la comparación son distintas. El script reutiliza `ID_antes.xml`, `RRA_1.xml` e `ID_despues.xml`. Con `--etapa id` usa la cinemática posterior al RRA archivada. Con `--etapa rra` ejecuta solo el RRA. Con `--etapa ambas` ejecuta ID antes, RRA e ID después, interpolando la cinemática regenerada sobre la grilla de 100 Hz archivada. Se escribe en una carpeta separada para conservar las salidas entregadas. Se validó con el motor API de OpenSim 4.6. En las 31 caminatas se regeneró la dinámica inversa antes y después con coincidencia numérica exacta frente a las salidas archivadas. Para los seis tramos de sensibilidad se volvió a correr también el RRA y se obtuvieron las mismas coordenadas originales y remuestreadas. En las otras 25 caminatas, la ID posterior usó la cinemática ajustada archivada. El modo CLI no se probó en esta validación.

## Apoyo simple y CSV

Ejecutar con las salidas de ID archivadas y los intervalos de `3_Simulacion/dinamica_apoyo_simple/`:

```bash
python apoyo_simple.py ../dinamica_y_RRA/Corridas ../dinamica_apoyo_simple/Intervalos_verificados.csv ../CSV_regenerados
```

El punto de partida son los eventos y los intervalos auditados en `Intervalos_verificados.csv`. El script comprueba los márgenes de 30 ms y revisa muestra por muestra que la fuerza vertical sea de al menos 20 N en el pie analizado y menor a 20 N en el opuesto. Luego interpola los momentos en 101 puntos, normaliza por masa y calcula picos y residuos. Para volver a detectar los eventos directamente desde los C3D haría falta la etapa previa de selección de candidatos.

Los cinco CSV regenerados a partir de las nuevas salidas de ID coincidieron numéricamente con los archivados (en `Momentos_apoyo_simple.csv` puede cambiar el orden de las filas, no los valores). La comparación principal incluye 54 apoyos de 10 pacientes, con ID anterior al RRA. La prueba de sensibilidad compara antes y después en los mismos seis tramos de dos pacientes.

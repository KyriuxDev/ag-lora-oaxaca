# AG para repetidores LoRa de emergencia en Oaxaca

Algoritmo genético que busca la red más barata de repetidores (en azoteas y cerros) con la que **todas** las comunidades de la zona metropolitana puedan mandar mensajes al Zócalo en 7 saltos o menos. Usa solo la biblioteca estándar de Python.

```bash
python3 main.py
```

Al terminar imprime los repetidores a instalar y la ruta de cada comunidad, y guarda `resultado_red.csv`, que se puede importar en Google My Maps.

## Datos

- `datos/localidades_zm_oaxaca.csv`: población y coordenadas de las localidades a 20 km o menos del Zócalo, tomadas del INEGI (Censo de Población y Vivienda 2020, ITER).
- `datos/cerros.csv`: puntos altos candidatos para repetidores troncales. Para agregar otro cerro, pon una línea con su nombre, latitud y longitud.

Cada comunidad tiene además una azotea candidata en su centro.

Los parámetros están al inicio de `main.py`:

- **Comunidades:** radio y población mínima.
- **Costos y presupuesto:** `PRESUPUESTO = None` es sin límite; si se pone un número, el algoritmo conecta a la mayor población que alcance con ese dinero.
- **Modelo de radio:** datos del D5L-R1.
- **Algoritmo genético:** población, generaciones, torneo, cruza, mutación, elitismo y reparación.

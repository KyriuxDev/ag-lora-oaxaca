#!/usr/bin/env python3
"""
Algoritmo genético para ubicar repetidores de una red LoRa de emergencia
en la zona metropolitana de la ciudad de Oaxaca.

Solo usa la biblioteca estándar de Python. Uso:

    python3 main.py

Datos:
  datos/localidades_zm_oaxaca.csv  población y coordenadas (INEGI, Censo 2020, ITER)
  datos/cerros.csv                 puntos altos candidatos para repetidores troncales

Cada individuo es una cadena de N bits: bit i = 1 si se instala un repetidor en
el sitio i. La aptitud es

    F(x) = Σk Pk·ck(x) − α·Costo(x) − λ·máx(0, Costo(x) − B)

donde ck(x) = 1 si la localidad k llega al destino en H saltos o menos.
"""

import csv
import math
import os
import random
from collections import deque

# Carpeta donde está este archivo: así funciona aunque se ejecute desde otra carpeta
AQUI = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------
# Datos del problema
# ----------------------------------------------------------------------
DESTINO = ("Zócalo de Oaxaca", 17.0606, -96.7253)   # a donde llegan los mensajes
RADIO_KM = 15          # comunidades a esta distancia del Zócalo o menos
POBLACION_MIN = 1000   # habitantes mínimos para incluir una comunidad
COSTO_ACCESO = 30      # costo relativo de un repetidor en azotea
COSTO_TRONCAL = 80     # costo relativo de un repetidor en cerro
PRESUPUESTO = None     # B; None = sin límite (se busca la red más barata que conecte a todas)
SALTOS = 7             # H: máximo de Meshtastic
# Cada unidad de costo resta ALFA a la aptitud. Con ALFA = 0.5, conectar cualquier
# comunidad (1,000 habitantes o más) siempre vale más que todo el costo de la red,
# así que el algoritmo primero conecta a todas y después busca la red más barata.
ALFA = 0.5

# Modelo de radio del nodo D5L-R1 (RAK4631, SX1262, 915 MHz)
PT = 22.0              # potencia de transmisión (dBm)
G_ANTENA = 2.0         # ganancia de cada antena (dBi)
SENSIBILIDAD = -129.0  # preset LongFast, aproximada (dBm)
MARGEN = 10.0          # dB
FRECUENCIA_MHZ = 915.0
# Exponente n del modelo log-distancia según dónde está cada equipo
N_CALLE = 3.3          # cualquier enlace con una persona a nivel de calle
N_ACCESO = 3.0         # azotea - azotea
N_ACCESO_TRONCAL = 2.8 # azotea - cerro
N_TRONCAL = 2.5        # cerro - cerro

# ----------------------------------------------------------------------
# Parámetros del algoritmo genético
# ----------------------------------------------------------------------
POBLACION = 50
GENERACIONES = 500
K_TORNEO = 3          # individuos por torneo
PC = 0.8              # probabilidad de cruza
PM_FACTOR = 1.0       # probabilidad de mutación por bit = PM_FACTOR / N
ELITISMO = 1          # mejores individuos que pasan directo
REPARAR = True        # True: reparar soluciones que exceden el presupuesto; False: solo penalizar
SEMILLA = 1           # None para que cada ejecución sea distinta


# ----------------------------------------------------------------------
# Construcción del problema
# ----------------------------------------------------------------------
def a_metros(lat, lon):
    """Convierte latitud y longitud a metros respecto al destino."""
    x = (lon - DESTINO[2]) * 111320 * math.cos(math.radians(DESTINO[1]))
    y = (lat - DESTINO[1]) * 110574
    return x, y


def hay_enlace(a, b):
    """Presupuesto de enlace: Pt + Gt + Gr − PL(d) ≥ S + M,
    con PL(d) = PL(1 m) + 10·n·log10(d / 1 m)."""
    tipos = {a["tipo"], b["tipo"]}
    if "calle" in tipos:
        n = N_CALLE
    elif tipos == {"troncal"}:
        n = N_TRONCAL
    elif "troncal" in tipos:
        n = N_ACCESO_TRONCAL
    else:
        n = N_ACCESO
    d = max(1.0, math.hypot(a["x"] - b["x"], a["y"] - b["y"]))
    pl0 = 20 * math.log10(4 * math.pi * FRECUENCIA_MHZ * 1e6 / 299792458.0)
    pl = pl0 + 10 * n * math.log10(d)
    return PT + 2 * G_ANTENA - pl >= SENSIBILIDAD + MARGEN


def construir_problema():
    localidades = []
    with open(os.path.join(AQUI, "datos", "localidades_zm_oaxaca.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            pob = int(r["poblacion_2020"])
            if float(r["distancia_zocalo_km"]) > RADIO_KM or pob < POBLACION_MIN:
                continue
            if r["localidad"] == "Oaxaca de Juárez":
                continue        # la ciudad es la zona del destino
            x, y = a_metros(float(r["latitud"]), float(r["longitud"]))
            localidades.append({"nombre": r["localidad"], "poblacion": pob,
                                "x": x, "y": y, "tipo": "calle"})

    # Sitios candidatos: una azotea en cada comunidad y los cerros de datos/cerros.csv
    sitios = [{"nombre": "Azotea " + l["nombre"], "costo": COSTO_ACCESO,
               "x": l["x"], "y": l["y"], "tipo": "acceso"} for l in localidades]
    with open(os.path.join(AQUI, "datos", "cerros.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            x, y = a_metros(float(r["latitud"]), float(r["longitud"]))
            sitios.append({"nombre": r["nombre"], "costo": COSTO_TRONCAL,
                           "x": x, "y": y, "tipo": "troncal"})

    destino = {"nombre": DESTINO[0], "x": 0.0, "y": 0.0, "tipo": "acceso"}

    # Numeración: sitios 0..N-1, localidades N..N+K-1, destino N+K
    puntos = sitios + localidades + [destino]
    N, K = len(sitios), len(localidades)
    vecinos = [[] for _ in puntos]
    for i in range(len(puntos)):
        for j in range(i + 1, len(puntos)):
            if i >= N and j >= N:
                continue        # las localidades y el destino no se enlazan entre sí
            if hay_enlace(puntos[i], puntos[j]):
                vecinos[i].append(j)
                vecinos[j].append(i)

    poblacion = [l["poblacion"] for l in localidades]
    B = float("inf") if PRESUPUESTO is None else PRESUPUESTO
    return {"N": N, "K": K, "O": N + K, "B": B, "H": SALTOS,
            "alfa": ALFA, "lam": float(sum(poblacion)),
            "nombres": [p["nombre"] for p in puntos], "puntos": puntos,
            "costos": [s["costo"] for s in sitios], "poblacion": poblacion,
            "vecinos": vecinos, "enlaces": sum(len(v) for v in vecinos) // 2}


# ----------------------------------------------------------------------
# Evaluación
# ----------------------------------------------------------------------
def costo(p, x):
    return sum(c for c, b in zip(p["costos"], x) if b)


def rutas_al_destino(p, x):
    """Búsqueda en anchura desde el destino pasando solo por repetidores instalados.
    Devuelve, para cada localidad, (saltos, ruta) o None si no llega en H saltos."""
    N, O, H = p["N"], p["O"], p["H"]
    dist = {O: 0}
    siguiente = {}
    cola = deque([O])
    while cola:
        u = cola.popleft()
        if dist[u] >= H - 1:          # ya no cabe el salto de la localidad
            continue
        for v in p["vecinos"][u]:
            if v < N and x[v] and v not in dist:
                dist[v] = dist[u] + 1
                siguiente[v] = u
                cola.append(v)

    resultado = []
    for k in range(p["K"]):
        mejor = None
        for v in p["vecinos"][N + k]:
            if v in dist and (mejor is None or dist[v] < dist[mejor]):
                mejor = v
        if mejor is None:
            resultado.append(None)
            continue
        ruta = [N + k, mejor]
        while ruta[-1] != O:
            ruta.append(siguiente[ruta[-1]])
        resultado.append((len(ruta) - 1, ruta))
    return resultado


def poblacion_conectada(p, x):
    return sum(p["poblacion"][k] for k, r in enumerate(rutas_al_destino(p, x)) if r)


def aptitud(p, x):
    c = costo(p, x)
    return poblacion_conectada(p, x) - p["alfa"] * c - p["lam"] * max(0, c - p["B"])


def reparar(p, x):
    """Mientras se exceda el presupuesto, quita el repetidor cuya salida
    reduce menos la aptitud."""
    x = list(x)
    while costo(p, x) > p["B"]:
        mejor_i, mejor_f = None, None
        for i in range(p["N"]):
            if x[i]:
                x[i] = 0
                f = aptitud(p, x)
                x[i] = 1
                if mejor_f is None or f > mejor_f:
                    mejor_i, mejor_f = i, f
        x[mejor_i] = 0
    return x


# ----------------------------------------------------------------------
# Algoritmo genético
# ----------------------------------------------------------------------
def torneo(pob, apt):
    elegidos = [random.randrange(len(pob)) for _ in range(K_TORNEO)]
    return pob[max(elegidos, key=lambda i: apt[i])]


def cruza(a, b):
    """Cruza de un punto."""
    if random.random() < PC:
        corte = random.randint(1, len(a) - 1)
        return a[:corte] + b[corte:], b[:corte] + a[corte:]
    return list(a), list(b)


def mutar(x, pm):
    """Inversión de bit con probabilidad pm en cada posición."""
    return [1 - b if random.random() < pm else b for b in x]


def algoritmo_genetico(p):
    N = p["N"]
    pm = PM_FACTOR / N

    def ajustar(x):
        if REPARAR and costo(p, x) > p["B"]:
            return reparar(p, x)
        return x

    # Población inicial: la probabilidad de cada 1 va acorde al presupuesto
    p_uno = min(0.5, p["B"] / sum(p["costos"]))
    pob = [ajustar([1 if random.random() < p_uno else 0 for _ in range(N)])
           for _ in range(POBLACION)]
    apt = [aptitud(p, x) for x in pob]
    mejor = max(zip(apt, pob))
    print("Generación   Mejor aptitud   Promedio")

    for g in range(GENERACIONES + 1):
        if g > 0:
            orden = sorted(range(POBLACION), key=lambda i: apt[i], reverse=True)
            nueva = [pob[i] for i in orden[:ELITISMO]]
            while len(nueva) < POBLACION:
                h1, h2 = cruza(torneo(pob, apt), torneo(pob, apt))
                nueva.append(ajustar(mutar(h1, pm)))
                if len(nueva) < POBLACION:
                    nueva.append(ajustar(mutar(h2, pm)))
            pob = nueva
            apt = [aptitud(p, x) for x in pob]
            mejor = max(mejor, max(zip(apt, pob)))
        if g % max(1, GENERACIONES // 10) == 0:
            print("%10d   %13s   %s" % (g, "{:,.0f}".format(max(apt)),
                                         "{:,.0f}".format(sum(apt) / POBLACION)))
    return mejor


# ----------------------------------------------------------------------
# Programa principal
# ----------------------------------------------------------------------
def main():
    random.seed(SEMILLA)
    p = construir_problema()
    total = sum(p["poblacion"])
    print("Red LoRa de emergencia, zona metropolitana de Oaxaca")
    print("%d comunidades (%s habitantes), %d sitios candidatos, %d enlaces posibles"
          % (p["K"], "{:,}".format(total), p["N"], p["enlaces"]))
    print("Presupuesto: %s, máximo H = %d saltos, combinaciones posibles: 2^%d\n"
          % ("sin límite" if PRESUPUESTO is None else PRESUPUESTO, p["H"], p["N"]))

    f, x = algoritmo_genetico(p)

    conectada = poblacion_conectada(p, x)
    print("\nMejor solución")
    print("Genotipo: %s" % "".join(map(str, x)))
    print("Costo:    %d%s" % (costo(p, x), "" if PRESUPUESTO is None else " de %d" % PRESUPUESTO))
    print("Población conectada: %s de %s (%.1f %%)"
          % ("{:,}".format(conectada), "{:,}".format(total), 100.0 * conectada / total))
    print("Aptitud:  %s" % "{:,.0f}".format(f))
    faltan = p["K"] - sum(1 for r in rutas_al_destino(p, x) if r)
    print("Comunidades conectadas: %d de %d%s\n" % (
        p["K"] - faltan, p["K"], "" if faltan else " (todas)"))
    print("Repetidores a instalar:")
    for i in range(p["N"]):
        if x[i]:
            print("  %s" % p["nombres"][i])
    print("\nRuta de cada comunidad:")
    for k, r in enumerate(rutas_al_destino(p, x)):
        nombre = p["nombres"][p["N"] + k]
        if r:
            print("  %s → %s (%d saltos)" % (
                nombre, " → ".join(p["nombres"][v] for v in r[1][1:]), r[0]))
        else:
            print("  %s: sin ruta" % nombre)

    # Para verlo en un mapa (Google My Maps acepta este CSV)
    with open(os.path.join(AQUI, "resultado_red.csv"), "w", newline="", encoding="utf-8") as fsal:
        w = csv.writer(fsal)
        w.writerow(["nombre", "tipo", "latitud", "longitud", "instalado"])
        for i, pt in enumerate(p["puntos"]):
            lat = DESTINO[1] + pt["y"] / 110574
            lon = DESTINO[2] + pt["x"] / (111320 * math.cos(math.radians(DESTINO[1])))
            tipo = {"calle": "comunidad", "acceso": "azotea", "troncal": "cerro"}[pt["tipo"]]
            if i == p["O"]:
                tipo = "destino"
            w.writerow([pt["nombre"], tipo, round(lat, 6), round(lon, 6),
                        "sí" if i < p["N"] and x[i] else ""])
    print("\nMapa de la red: resultado_red.csv")


if __name__ == "__main__":
    main()

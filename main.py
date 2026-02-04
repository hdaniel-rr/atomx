import json
import os
import numpy as np
import time

directorioSalida = "dumps"
# Crear directorio de salida si no existe
os.makedirs(directorioSalida, exist_ok=True)

# Leer archivo JSON
with open('moleculas.json', 'r') as archivo:
    datos = json.load(archivo)

# Configuración inicial
tamanoCaja = datos['caja']  
dt = datos['dt']  
frames = datos['frames']
ke = datos['ke']
pasos = datos['pasos']
kB = datos['kB']
t0 = datos['t0']

# Clase Atomo
class Atomo:
    def __init__(self, nombre, tipo, sigma, epsilon, carga, posicion, masa, bonds=None):
        self.nombre = nombre
        self.tipo = tipo
        self.sigma = sigma
        self.epsilon = epsilon
        self.carga = carga
        self.posicion = posicion
        self.velocidad = [0.0, 0.0, 0.0]
        self.fuerza = [0.0, 0.0, 0.0]
        self.bonds = bonds if bonds else {}
        self.masa = masa 
        self.enlace = 0


# Inicializar átomos
atomos = []
for molecula in datos['moleculas']:
    for _ in range(molecula['numero']):
        posicion = [tamanoCaja * np.random.rand() for _ in range(3)]
        atomos.append(Atomo(
            molecula['nombre'], molecula['tipo'],
            molecula['sigma'], molecula['epsilon'],
            molecula['carga'], posicion, molecula['masa'],
            molecula.get('bonds', {})
        ))


def inicializarVelocidades(atomos, temperatura):
    """Inicializa las velocidades de los átomos según una distribución aleatoria y ajusta para una temperatura específica."""
    for atomo in atomos:
        atomo.velocidad = [np.random.normal(0, 1) for _ in range(3)]
    
    # Calcular la energía cinética inicial
    energiaCinetica = sum(0.5 * atomo.masa * sum(v**2 for v in atomo.velocidad) for atomo in atomos)
    
    # Escalar las velocidades para alcanzar la temperatura objetivo
    factorEscalado = np.sqrt((3 * len(atomos) * kB * temperatura) / (2 * energiaCinetica))
    for atomo in atomos:
        atomo.velocidad = [v * factorEscalado for v in atomo.velocidad]

def ajustarTemperatura(atomos, temperaturaObjetivo):
    """Escala las velocidades de los átomos para ajustar la temperatura del sistema."""
    energiaCineticaActual = sum(0.5 * atomo.masa * sum(v**2 for v in atomo.velocidad) for atomo in atomos)
    temperaturaActual = (2 * energiaCineticaActual) / (3 * len(atomos) * kB)
    factorEscalado = np.sqrt(temperaturaObjetivo / temperaturaActual)
    
    for atomo in atomos:
        atomo.velocidad = [v * factorEscalado for v in atomo.velocidad]


# Incorporar fuerzas angulares en el cálculo total
def calcularFuerzas(atomos):
    global ljFuerza, cFuerza, eFuerza, fuerza
    # Reiniciar fuerzas globales
    ljFuerza = 0.0
    cFuerza = 0.0
    eFuerza = 0.0
    fuerza = 0.0

    for atomo in atomos:
        atomo.fuerzaLJ = [0.0, 0.0, 0.0]
        atomo.fuerzaCoulomb = [0.0, 0.0, 0.0]
        atomo.fuerzaEnlace = [0.0, 0.0, 0.0]

    for i, atomo1 in enumerate(atomos):
        for j, atomo2 in enumerate(atomos):
            if i != j:
                vectorR = [atomo2.posicion[k] - atomo1.posicion[k] for k in range(3)]
                r = np.linalg.norm(vectorR)

                if r > 0:
                    # Lennard-Jones
                    epsilon_LJ = np.sqrt(atomo1.epsilon.get(atomo2.nombre, 0) * atomo2.epsilon.get(atomo1.nombre, 0))
                    sigma_LJ = (atomo1.sigma.get(atomo2.nombre, 0) + atomo2.sigma.get(atomo1.nombre, 0)) / 2
                    magnitudLJ = -24 * epsilon_LJ * (2 * (sigma_LJ**12 / r**13) - (sigma_LJ**6 / r**7))
                    fuerzaLJ = [magnitudLJ * vectorR[k] / r for k in range(3)]
                    # Acción y Reacción
                    atomo1.fuerzaLJ = [atomo1.fuerzaLJ[k] + fuerzaLJ[k] for k in range(3)]
                    atomo2.fuerzaLJ = [atomo2.fuerzaLJ[k] - fuerzaLJ[k] for k in range(3)]  # Fuerza opuesta
                    ljFuerza += np.linalg.norm(fuerzaLJ)

                    # Coulomb
                    magnitudCoulomb = -ke * atomo1.carga * atomo2.carga / (r**2)
                    fuerzaCoulomb = [magnitudCoulomb * vectorR[k] / r for k in range(3)]
                    # Acción y Reacción
                    atomo1.fuerzaCoulomb = [atomo1.fuerzaCoulomb[k] + fuerzaCoulomb[k] for k in range(3)]
                    atomo2.fuerzaCoulomb = [atomo2.fuerzaCoulomb[k] - fuerzaCoulomb[k] for k in range(3)]  # Fuerza opuesta
                    cFuerza += np.linalg.norm(fuerzaCoulomb)

                    # Fuerzas de enlace
                    if atomo1.nombre in atomo2.bonds:
                        k_bond = atomo1.bonds[atomo2.nombre]['kr']
                        r0_bond = atomo1.bonds[atomo2.nombre]['r0']
                        magnitudBond = k_bond * (r - r0_bond)
                        fuerzaEnlace = [magnitudBond * vectorR[k] / r for k in range(3)]
                        # Acción y Reacción
                        atomo1.fuerzaEnlace = [atomo1.fuerzaEnlace[k] + fuerzaEnlace[k] for k in range(3)]
                        atomo2.fuerzaEnlace = [atomo2.fuerzaEnlace[k] - fuerzaEnlace[k] for k in range(3)]  # Fuerza opuesta
                        eFuerza += np.linalg.norm(fuerzaEnlace)
                        

    # Calcular fuerza total
    fuerza = ljFuerza + cFuerza + eFuerza

    # Sumar las fuerzas totales en cada átomo
    for atomo in atomos:
        atomo.fuerza = [atomo.fuerzaLJ[k] + atomo.fuerzaCoulomb[k] + atomo.fuerzaEnlace[k] for k in range(3)]


# Actualizar posiciones y velocidades
def actualizarPosicionesYVelocidades(atomos, dt):
    for atomo in atomos:
        # Calcular la aceleración: fuerza / masa
        aceleracion = [atomo.fuerza[k] / atomo.masa for k in range(3)]
        # Actualizar la velocidad usando la aceleración
        atomo.velocidad = [atomo.velocidad[k] + aceleracion[k] * dt for k in range(3)]
        # Actualizar la posición usando la velocidad
        for k in range(3):
            atomo.posicion[k] += atomo.velocidad[k] * dt
            # Condiciones de frontera periódicas
            if atomo.posicion[k] >= tamanoCaja or atomo.posicion[k] < 0:
                atomo.posicion[k] = abs(atomo.posicion[k]) if atomo.posicion[k] < 0 else 2 * tamanoCaja - atomo.posicion[k]
                atomo.velocidad[k] = -atomo.velocidad[k]




# Guardar estado en OVITO
def guardarEstadoEnOVITO(pasoTiempo, atomos):
    nombreArchivo = os.path.join(directorioSalida, f"t{pasoTiempo}.dump")
    with open(nombreArchivo, 'w') as f:
        f.write("ITEM: TIMESTEP\n")
        f.write(f"{pasoTiempo}\n")
        f.write("ITEM: NUMBER OF ATOMS\n")
        f.write(f"{len(atomos)}\n")
        f.write("ITEM: BOX BOUNDS pp pp pp\n")
        f.write(f"0 {tamanoCaja*1e10}\n" * 3)
        f.write("ITEM: ATOMS id mol type x y z\n")
        for i, atomo in enumerate(atomos):
            f.write(f"{i} {atomo.enlace} {atomo.tipo} "
                    f"{atomo.posicion[0]*1e10} {atomo.posicion[1]*1e10} {atomo.posicion[2]*1e10}\n")

# Simulación
iterador = 0
inicializarVelocidades(atomos, t0)
while iterador <= frames:
    calcularFuerzas(atomos)
    actualizarPosicionesYVelocidades(atomos, dt)
    
    if iterador % pasos == 0:
        guardarEstadoEnOVITO(iterador, atomos)
        ajustarTemperatura(atomos, t0)  # Ajustar la temperatura cada 'pasos'

    iterador += 1



print(ljFuerza/fuerza*100, cFuerza/fuerza*100, eFuerza/fuerza*100)
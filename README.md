# Atomx 🧪⚛️

**Atomx** es un proyecto en **Python** para la **simulación básica de sistemas moleculares** y la **generación de archivos dump compatibles con OVITO**.  
El objetivo principal es modelar interacciones atómicas simples (Lennard-Jones, Coulomb y enlaces armónicos) y visualizar la evolución temporal del sistema.

> Ideal para fines educativos, prototipos y experimentación en dinámica molecular.

---

## ✨ Características

- Inicialización aleatoria de posiciones atómicas en una caja cúbica
- Asignación de velocidades según una distribución térmica
- Control de temperatura mediante *velocity rescaling*
- Interacciones implementadas:
  - Lennard-Jones
  - Coulomb
  - Enlaces armónicos
- Condiciones de frontera periódicas
- Exportación de resultados en formato **OVITO / LAMMPS dump**
- Workflow de CI básico para validación de sintaxis en Python

---

## 📁 Estructura del proyecto

```text
.
├── atomx.py
├── moleculas.json
├── dumps/
├── requirements.txt
└── .github/
    └── workflows/
        └── python-ci.yml
````

---

## ⚙️ Requisitos

* Python **3.9+**
* Dependencias principales:

  * `numpy`

Instalación rápida:

```bash
pip install -r requirements.txt
```

---

## 🚀 Uso

1. Define el sistema molecular en el archivo `moleculas.json`:

   * Tamaño de la caja
   * Tipos de átomos
   * Parámetros Lennard-Jones
   * Cargas eléctricas
   * Enlaces moleculares
   * Parámetros termodinámicos

2. Ejecuta la simulación:

```bash
python atomx.py
```

3. Los archivos `.dump` se generarán automáticamente en la carpeta `dumps/`.

4. Abre los resultados en **OVITO** para visualización y análisis.

---

## 🧠 Modelo físico implementado

### Dinámica

Integración explícita tipo **Euler**:

```math
\vec{v}_{t+1} = \vec{v}_t + \frac{\vec{F}}{m}\Delta t
```

```math
\vec{x}_{t+1} = \vec{x}_t + \vec{v}_{t+1}\Delta t
```

### Fuerzas

* **Lennard-Jones**
* **Coulomb**
* **Enlace armónico**

Las fuerzas cumplen el principio de acción y reacción y se suman para obtener la fuerza total por átomo.

---

## 📊 Salida

Al finalizar, el programa imprime el porcentaje relativo de cada tipo de fuerza:

```text
Lennard-Jones (%) | Coulomb (%) | Enlace (%)
```

Esto permite analizar qué interacción domina el sistema.

---

## 🔬 Visualización en OVITO

Los archivos `.dump` cumplen el formato compatible con **OVITO / LAMMPS**:

* Coordenadas en Å
* Caja cúbica
* Identificador de átomo y tipo

---

## 🧪 Limitaciones actuales

* Integrador simple (Euler)
* Complejidad computacional **O(N²)** (sin lista de vecinos)
* No hay control de presión
* No se incluyen potenciales angulares

---

## 🛠️ CI

El proyecto incluye un workflow básico ubicado en:

```text
.github/workflows/python-ci.yml
```

Que valida:

* Sintaxis de Python
* Importaciones correctas

---

## 📌 Subir a GitHub rápidamente

```bash
git init
git add .
git commit -m "Initial project import"
git branch -M main
git remote add origin https://github.com/usuario/atomx.git
git push -u origin main
```

---

## 📜 Licencia

Proyecto experimental / educativo.
Puedes añadir una licencia **MIT** u otra si decides hacerlo público.

---

## 🚧 Trabajo futuro

* Implementar integradores **Verlet / Velocity Verlet**
* Añadir listas de vecinos para optimización
* Incluir potenciales angulares y dihedrales
* Control de presión (NPT)
* Análisis energético y RDF

---

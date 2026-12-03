# Física computacional

Colección de programas de física computacional de la Licenciatura en Física (FCFM-UANL): ecuaciones diferenciales parciales, mecánica cuántica, química computacional y series de Fourier.

| Carpeta | Contenido | Lenguaje |
|---|---|---|
| [`difusion-calor/`](difusion-calor) | Ecuación de calor 1D: método **explícito** vs **Crank-Nicolson**, con análisis de estabilidad (`r = αΔt/Δx²`). | Python |
| [`poisson-2d/`](poisson-2d) | Ecuación de Poisson 2D con **Método de Líneas + Crank-Nicolson** y gráfica de superficie 3D. | Python |
| [`mecanica-cuantica/`](mecanica-cuantica) | **Partícula en una caja 3D** (densidad de probabilidad y planos nodales) y **pozo de potencial finito** (energías de estados ligados por ecuaciones trascendentales). | Python, Fortran |
| [`gaussian/`](gaussian) | Archivos de entrada de **Gaussian 09** (DFT B3LYP) para optimizar geometría y calcular frecuencias de urea, colina, cloruro de colina-urea (disolvente eutéctico profundo) y H₂O. | Gaussian |
| [`series-fourier/`](series-fourier) | Series de Fourier de funciones a trozos y transformadas de Fourier en **SageMath**. | SageMath (Jupyter) |

## Uso

```bash
pip install -r requirements.txt

python difusion-calor/difusion_calor.py
python poisson-2d/poisson_mol_crank_nicolson.py
python mecanica-cuantica/caja_3d.py
python mecanica-cuantica/pozo_finito.py

# Versión en Fortran del pozo finito
gfortran mecanica-cuantica/pozo_finito.f90 -o pozo_finito
./pozo_finito
```

Los archivos `.gjf` se abren con GaussView o se ejecutan con Gaussian 09/16. El cuaderno de Fourier necesita un kernel de SageMath.

## Resultados destacados

- **Difusión de calor**: con `dt = 0.004` (r = 0.4) ambos métodos convergen al perfil lineal de estado estacionario. Con `dt = 0.02` (r = 2) el método explícito diverge y Crank-Nicolson sigue siendo estable.
- **Pozo finito** (V₀ = 14 eV, a = 0.4 nm): estados pares en 0.459, 4.08 y 10.92 eV, e impares en 1.83 y 7.17 eV; las versiones en Python y Fortran coinciden.

## Tecnologías

Python · NumPy · SciPy · pandas · Matplotlib · Fortran 90 · Gaussian 09 · SageMath

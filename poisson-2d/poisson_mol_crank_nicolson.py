"""
Solución numérica de la ecuación de Poisson 2D en una malla de 5x5 combinando
el Método de Líneas (MOL) en x y Crank-Nicolson (CNM) en y.

Las ecuaciones discretizadas (22)-(30) provienen del artículo que se reprodujo
como evidencia de aprendizaje de Física Computacional.
"""
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# =================================================================
# **Método de Líneas (MOL)**: Discretización en x
# - Las derivadas en x se aproximan mediante diferencias finitas.
# - Esto convierte la PDE en un sistema de ODEs en y.
# - Representado en las ecuaciones discretizadas (11)-(19) del artículo.
# =================================================================
# **Método de Crank-Nicolson (CNM)**: Discretización implícita en y
# - Se promedian términos en los pasos actual (j) y siguiente (j+1).
# - Genera un sistema lineal de ecuaciones (matriz A y vector B).
# =================================================================

# Configuración del sistema lineal (Combinación MOL + CNM)
# --------------------------------------------------------
# La matriz A y el vector B surgen de aplicar MOL en x y CNM en y.
#Las ecuaciones (22)-(30) del artículo se aplican aquí.
A = np.array([
    [4, 1, 0, 1, -2, 0, 0, 0, 0],    # Ecuación (22)
    [1, 1, 0, -4, -1, 0, -1, 2, 0],  # Ecuación (23)
    [0, 0, 0, 1, 1, 0, -4, -1, 0],   # Ecuación (24)
    [1, -4, -1, 1, -1, 2, 0, 0, 0],  # Ecuación (25)
    [0, 1, 1, 1, -4, -1, 1, -1, 2],  # Ecuación (26)
    [0, 0, 0, 0, 1, 1, 1, -4, -1],   # Ecuación (27)
    [0, 1, -4, 0, 1, -1, 0, 0, 0],   # Ecuación (28)
    [0, 0, 1, 0, 1, -4, 0, 1, -1],   # Ecuación (29)
    [0, 0, 0, 0, 0, 1, 0, 1, -4]     # Ecuación (30)
], dtype=float)

B = np.array([
    0.03125,     # Término fuente para ecuación (22)
    0.03125,     # Ecuación (23)
    -74.96875,   # Ecuación (24)
    0.03125,     # Ecuación (25)
    0.03125,     # Ecuación (26)
    -124.96875,  # Ecuación (27)
    -74.96875,   # Ecuación (28)
    -124.96875,  # Ecuación (29)
    50.03125     # Ecuación (30)
], dtype=float)

# Resolver el sistema lineal (Parte del CNM)
# ------------------------------------------
# CNM requiere resolver un sistema implícito en cada paso.
U = np.linalg.solve(A, B)  # Solución de las ODEs resultantes del MOL

# Preparación del dominio y condiciones de frontera
# -------------------------------------------------
x = np.linspace(0, 0.5, 5)  # Discretización en x (MOL)
y = np.linspace(0, 0.5, 5)  # Discretización en y (CNM)
X, Y = np.meshgrid(x, y, indexing='ij')

grid = np.zeros((5, 5))

# Aplicar condiciones de Dirichlet 
grid[0, :] = 0          # x=0
grid[:, 0] = 0          # y=0
grid[4, :] = 200 * y    # x=0.5 (Condición del artículo)
grid[:, 4] = 200 * x    # y=0.5 (Condición del artículo)

# Asignar valores interiores (Resultado de MOL + CNM)
# ----------------------------------------------------
interior_indices = [(1,1), (2,1), (3,1),
                   (1,2), (2,2), (3,2),
                   (1,3), (2,3), (3,3)]

for idx, (i, j) in enumerate(interior_indices):
    grid[i, j] = U[idx]  # Valores calculados por el sistema lineal

# Gráfica (Resultado final)
# --------------------------------
fig = plt.figure(figsize=(10, 7))
ax = fig.add_subplot(111, projection='3d')
surf = ax.plot_surface(X, Y, grid, cmap='viridis', edgecolor='k')

ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('U')
ax.set_title('Solución Numérica de la Ecuación de Poisson 2D (MOL + CNM)')

fig.colorbar(surf, shrink=0.5, aspect=5)
plt.show()

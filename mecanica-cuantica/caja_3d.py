"""
Partícula en una caja 3D (pozo infinito de dimensiones a x b x c).

Grafica la densidad de probabilidad |ψ|² en los planos XY, XZ e YZ que pasan
por el centro de la caja, marcando los planos nodales. Cambia los números
cuánticos n_x, n_y, n_z para ver distintos estados.
"""
import numpy as np
import matplotlib.pyplot as plt

# Constantes
hbar = 1.0545718e-34  # Constante de Planck reducida (J·s)
m_e = 9.10938356e-31  # Masa del electrón (kg)
a = 1.0e-10  # Dimensión en x (m)
b = 1.0e-10  # Dimensión en y (m)
c = 3.0e-10  # Dimensión en z (m)

# Números cuánticos (modifica estos valores)
n_x, n_y, n_z = 2, 1, 1

# Función de onda normalizada
def psi(x, y, z):
    return np.sqrt(8/(a*b*c)) * np.sin(n_x*np.pi*x/a) * np.sin(n_y*np.pi*y/b) * np.sin(n_z*np.pi*z/c)

# Configuración de gráficos
fig = plt.figure(figsize=(18, 5))  # Figura más ancha para 3 subplots
cmap = 'viridis'

# Conversión a nanómetros para mejor visualización
a_nm = a * 1e9
b_nm = b * 1e9
c_nm = c * 1e9

# Ajuste de tamaño de subplots (mismo tamaño físico)
# Calculamos las proporciones relativas
max_dim = max(a_nm, b_nm, c_nm)
width_ratios = [a_nm/max_dim, c_nm/max_dim, b_nm/max_dim]  # XY, XZ, YZ

#%% Plano XY (z = c/2)
ax1 = plt.subplot(131, aspect='equal')
x = np.linspace(0, a, 100)
y = np.linspace(0, b, 100)
X, Y = np.meshgrid(x, y)
Z = c/2

# Calcular función de onda
psi_values = psi(X, Y, Z)

# Calcular nodos
x_nodes = [a*i/n_x for i in range(1, n_x)]  # Posiciones de nodos en x
y_nodes = [b*j/n_y for j in range(1, n_y)]  # Posiciones de nodos en y

# Graficar
im = ax1.imshow(psi_values.T**2, 
               extent=[0, a_nm, 0, b_nm], 
               origin='lower', 
               cmap=cmap)

# Añadir nodos
for xn in x_nodes:
    ax1.axvline(xn*1e9, color='red', linestyle='--', linewidth=1, alpha=0.7)
for yn in y_nodes:
    ax1.axhline(yn*1e9, color='red', linestyle='--', linewidth=1, alpha=0.7)

ax1.set_title(f'Plano XY (z = {c/2*1e9:.1f} nm)\nn_x = {n_x}, n_y = {n_y}, n_z = {n_z}')
ax1.set_xlabel('x (nm)')
ax1.set_ylabel('y (nm)')
plt.colorbar(im, ax=ax1, label=r'$|\psi|^2$', shrink=0.8)

#%% Plano XZ (y = b/2)
ax2 = plt.subplot(132, aspect='equal')
x = np.linspace(0, a, 100)
z = np.linspace(0, c, 300)  # Más puntos en z por la mayor dimensión
X, Z = np.meshgrid(x, z)
Y = b/2

# Calcular función de onda
psi_values = psi(X, Y, Z)

# Calcular nodos
x_nodes = [a*i/n_x for i in range(1, n_x)]  # Posiciones de nodos en x
z_nodes = [c*k/n_z for k in range(1, n_z)]  # Posiciones de nodos en z

# Graficar
im = ax2.imshow(psi_values.T**2, 
               extent=[0, a_nm, 0, c_nm], 
               origin='lower', 
               cmap=cmap)

# Añadir nodos
for xn in x_nodes:
    ax2.axvline(xn*1e9, color='red', linestyle='--', linewidth=1, alpha=0.7)
for zn in z_nodes:
    ax2.axhline(zn*1e9, color='red', linestyle='--', linewidth=1, alpha=0.7)

ax2.set_title(f'Plano XZ (y = {b/2*1e9:.1f} nm)\nn_x = {n_x}, n_y = {n_y}, n_z = {n_z}')
ax2.set_xlabel('x (nm)')
ax2.set_ylabel('z (nm)')
plt.colorbar(im, ax=ax2, label=r'$|\psi|^2$', shrink=0.8)

#%% Plano YZ (x = a/2)
ax3 = plt.subplot(133, aspect='equal')
y = np.linspace(0, b, 100)
z = np.linspace(0, c, 300)
Y, Z = np.meshgrid(y, z)
X = a/2

# Calcular función de onda
psi_values = psi(X, Y, Z)

# Calcular nodos
y_nodes = [b*j/n_y for j in range(1, n_y)]  # Posiciones de nodos en y
z_nodes = [c*k/n_z for k in range(1, n_z)]  # Posiciones de nodos en z

# Graficar
im = ax3.imshow(psi_values.T**2, 
               extent=[0, b_nm, 0, c_nm], 
               origin='lower', 
               cmap=cmap)

# Añadir nodos
for yn in y_nodes:
    ax3.axvline(yn*1e9, color='red', linestyle='--', linewidth=1, alpha=0.7)
for zn in z_nodes:
    ax3.axhline(zn*1e9, color='red', linestyle='--', linewidth=1, alpha=0.7)

ax3.set_title(f'Plano YZ (x = {a/2*1e9:.1f} nm)\nn_x = {n_x}, n_y = {n_y}, n_z = {n_z}')
ax3.set_xlabel('y (nm)')
ax3.set_ylabel('z (nm)')
plt.colorbar(im, ax=ax3, label=r'$|\psi|^2$', shrink=0.8)

# Ajustar espaciado entre subplots
plt.tight_layout()
plt.show()

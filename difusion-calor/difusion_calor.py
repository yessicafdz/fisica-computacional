"""
Ecuación de difusión de calor 1D:  ∂T/∂t = α ∂²T/∂x²

Compara dos esquemas de diferencias finitas:
  - Método explícito (FTCS): estable solo si r = α·Δt/Δx² ≤ 1/2.
  - Método de Crank-Nicolson: implícito e incondicionalmente estable.

Condiciones de frontera: T(0) = 0 °C y T(L) = 100 °C. Condición inicial: T = 0.
"""
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# Parámetros del problema
L = 1.0
nx = 11
dx = L / (nx - 1)
alpha = 1.0
dt = 0.004   # prueba dt = 0.02 (r = 2) para ver la inestabilidad del método explícito
nt = 501

r = alpha * dt / dx**2
print(f"Número de estabilidad r = {r:.2f}")
if r > 0.5:
    print("Aviso: r > 0.5, el método explícito es inestable con estos parámetros "
          "(Crank-Nicolson sigue siendo estable). Reduce dt para comparar ambos.")
x = np.linspace(0, L, nx)

# ------------------ MÉTODO EXPLÍCITO ------------------
T_exp = np.zeros(nx)
T_exp[0] = 0.0
T_exp[-1] = 100.0
results_exp = np.zeros((nt, nx))
results_exp[0, :] = T_exp.copy()

for n in range(1, nt):
    Tn = T_exp.copy()
    for i in range(1, nx - 1):
        T_exp[i] = Tn[i] + r * (Tn[i + 1] - 2 * Tn[i] + Tn[i - 1])
    results_exp[n, :] = T_exp.copy()

# ------------------ MÉTODO CRANK-NICOLSON ------------------
T_cn = np.zeros(nx)
T_cn[0] = 0.0
T_cn[-1] = 100.0
results_cn = np.zeros((nt, nx))
results_cn[0, :] = T_cn.copy()

A = np.zeros((nx-2, nx-2))
B = np.zeros((nx-2, nx-2))

for i in range(nx-2):
    A[i, i] = 1 + r
    B[i, i] = 1 - r
    if i > 0:
        A[i, i-1] = -r / 2
        B[i, i-1] = r / 2
    if i < nx-3:
        A[i, i+1] = -r / 2
        B[i, i+1] = r / 2

for n in range(1, nt):
    Tn = T_cn.copy()
    b = B @ Tn[1:-1]
    b[0] += (r / 2) * Tn[0]
    b[-1] += (r / 2) * Tn[-1]
    T_cn[1:-1] = np.linalg.solve(A, b)
    results_cn[n, :] = T_cn.copy()

# ------------------ TEMPERATURAS EN LOS PRIMEROS PASOS ------------------

def imprimir_tb(matriz, n, metodo="Explícito"):
    print(f"\nMATRIZ TB (n={n}, {metodo}):")
    for i in range(1, nx - 1):
        print(f"TB[{i}] = {matriz[n, i]:6.2f}")
    print(f"TB[{nx - 1}] = {matriz[n, -1]:6.2f}")  # TB[9] = 100

pasos_tb = [0, 1, 2, 3]
for n in pasos_tb:
    imprimir_tb(results_exp, n, metodo="Explícito")

for n in pasos_tb:
    imprimir_tb(results_cn, n, metodo="Crank-Nicolson")

# ------------------ TABLA FORMATEADA ------------------

n_steps = [0, 1, 2, 3, 5, 10, 25, 50, 100, 250, 500]
tabla = pd.DataFrame(results_exp[n_steps, :], 
                     index=[f"n={n}" for n in n_steps], 
                     columns=[f"i={i}" for i in range(nx)])

print("\nTabla del método explícito:")
print(tabla.round(1))

# ------------------ GRÁFICA ------------------

plt.figure(figsize=(8, 5))
for n in [5, 25, 50, 125, 250, 500]:
    plt.plot(x, results_exp[n], '-', label=f'Explícito t={n*dt:.2f}s')
    plt.plot(x, results_cn[n], '--', label=f'CN t={n*dt:.2f}s')
plt.xlabel('Posición')
plt.ylabel('Temperatura')
plt.title('Comparación: Método Explícito vs Crank-Nicolson')
plt.grid(True)
plt.legend()
plt.show()

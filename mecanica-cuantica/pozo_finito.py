"""
Pozo de potencial finito: energías de los estados ligados de un electrón.

Los estados ligados cumplen las ecuaciones trascendentales
    pares:    k1 tan(k1 a) = k2
    impares: -k1 cot(k1 a) = k2
con k1 = sqrt(2mE)/ħ (dentro del pozo) y k2 = sqrt(2m(V0 - E))/ħ (fuera).

Las raíces se localizan por cambio de signo y se descartan los saltos
provocados por las asíntotas de tan y cot. Ver también pozo_finito.f (Fortran).
"""
import matplotlib.pyplot as plt
import numpy as np

# Unidades: eV, fs y nm
hbar = 0.6582   # constante de Planck reducida (eV·fs)
m = 5.686       # masa del electrón (eV·fs²/nm²)
a = 0.4         # parámetro de ancho del pozo (nm)
V0 = 14.0       # altura del pozo (eV)

W = np.linspace(0.01, V0 - 0.01, 5000)  # energías de prueba (eV)

k1 = np.sqrt(2 * m * W) / hbar          # dentro del pozo
k2 = np.sqrt(2 * m * (V0 - W)) / hbar   # fuera del pozo

par = k1 * np.tan(k1 * a) - k2
impar = k1 / np.tan(k1 * a) + k2


def raices(f, x):
    """Raíces por cambio de signo, interpoladas linealmente; descarta asíntotas."""
    resultado = []
    for i in np.where(np.diff(np.sign(f)))[0]:
        # En una asíntota la función salta entre valores muy grandes de signo opuesto
        if abs(f[i]) + abs(f[i + 1]) > 50 * np.median(np.abs(np.diff(f))):
            continue
        resultado.append(x[i] - f[i] * (x[i + 1] - x[i]) / (f[i + 1] - f[i]))
    return np.array(resultado)


E_par = raices(par, W)
E_impar = raices(impar, W)
print("Energías de estados pares (eV):  ", np.round(E_par, 3))
print("Energías de estados impares (eV):", np.round(E_impar, 3))

plt.figure(figsize=(10, 6))
plt.plot(W, par, color="b", label="Estados pares")
plt.plot(W, impar, color="r", label="Estados impares")
plt.axhline(0, color="k", linestyle="--", linewidth=1)
plt.scatter(E_par, np.zeros_like(E_par), color="blue", s=100, zorder=5, label="Raíces pares")
plt.scatter(E_impar, np.zeros_like(E_impar), color="red", s=100, zorder=5, label="Raíces impares")
plt.ylim(-50, 50)
plt.xlabel("Energía (eV)")
plt.ylabel("Ecuación trascendental (nm$^{-1}$)")
plt.title("Pozo de potencial finito: estados ligados")
plt.legend()
plt.grid(True)
plt.show()

"""Ensayo numérico de la proposición 1.2.

Comprueba, sobre matrices de Gram complejas aleatorias, las dos desigualdades

    1 - p_0  <=  E = min{1, (M-1)/M [1 - (1-eta) gamma]}
    2 (1 - p_0)  <=  ||rho - P||_1  <=  2 sqrt(E)

con M ramas equiprobables, etiquetas l_x y entornos e_x descartados,
G_xy = <e_y|e_x>, gamma = min Re G_xy y eta la fracción de pares ordenados
distintos con etiquetas diferentes.

También verifica que la cota es ajustada en la familia óptima del enunciado,
e_x = sqrt(gamma) e_* + sqrt(1-gamma) f_x con f_x ortonormales y eta = 0.

Semilla fija: la salida es reproducible.

Uso:  python3 verify_bounds.py
"""

import numpy as np

SEMILLA = 20261214
CASOS = 1600
M_MIN, M_MAX = 2, 17
TOL = 1e-9


def entornos(rng, M, dim):
    """M vectores unitarios complejos: su Gram es PSD con diagonal uno."""
    E = rng.normal(size=(M, dim)) + 1j * rng.normal(size=(M, dim))
    return E / np.linalg.norm(E, axis=1, keepdims=True)


def medidas(E, etiquetas):
    M = len(E)
    G = E.conj() @ E.T                      # G[x, y] = <e_y|e_x>
    iguales = etiquetas[:, None] == etiquetas[None, :]
    rho = (iguales * G) / M
    p0 = float(np.real(rho.sum())) / M
    gamma = float(np.real(G).min())
    fuera = ~iguales
    np.fill_diagonal(fuera, False)
    eta = fuera.sum() / (M * (M - 1)) if M > 1 else 0.0
    E_cota = min(1.0, (M - 1) / M * (1 - (1 - eta) * gamma))
    u = np.full(M, 1 / np.sqrt(M))
    P = np.outer(u, u.conj())
    traza = float(np.abs(np.linalg.eigvalsh(rho - P)).sum())
    return p0, gamma, eta, E_cota, traza


def main():
    rng = np.random.default_rng(SEMILLA)
    fallos = 0
    holgura_min = np.inf
    for caso in range(CASOS):
        M = int(rng.integers(M_MIN, M_MAX + 1))
        dim = int(rng.integers(1, M + 3))
        etiquetas = rng.integers(0, max(1, int(rng.integers(1, M + 1))), size=M)
        p0, gamma, eta, E_cota, traza = medidas(entornos(rng, M, dim), etiquetas)

        cotas = [
            (1 - p0 <= E_cota + TOL, "1-p0 <= E"),
            (2 * (1 - p0) <= traza + TOL, "2(1-p0) <= ||rho-P||_1"),
            (traza <= 2 * np.sqrt(E_cota) + TOL, "||rho-P||_1 <= 2 sqrt(E)"),
        ]
        for vale, nombre in cotas:
            if not vale:
                fallos += 1
                print(f"  FALLA {nombre}  caso {caso}  M={M} gamma={gamma:.6f} eta={eta:.4f}")
        holgura_min = min(holgura_min, E_cota - (1 - p0))

    print(f"casos {CASOS}  M de {M_MIN} a {M_MAX}  fallos {fallos}")
    print(f"holgura minima de 1-p0 <= E: {holgura_min:.3e}")

    # Familia óptima del enunciado: la cota debe alcanzarse con igualdad.
    print("ajuste en la familia optima (eta = 0):")
    peor = 0.0
    for M in range(M_MIN, M_MAX + 1):
        for gamma in (0.0, 0.25, 0.5, 0.75, 1.0):
            base = np.zeros((M, M + 1), dtype=complex)
            base[:, 0] = np.sqrt(gamma)
            for x in range(M):
                base[x, x + 1] = np.sqrt(1 - gamma)
            p0, g, eta, E_cota, _ = medidas(base, np.zeros(M, dtype=int))
            peor = max(peor, abs((1 - p0) - E_cota))
    print(f"  desviacion maxima entre 1-p0 y E: {peor:.3e}")
    return 1 if fallos else 0


if __name__ == "__main__":
    raise SystemExit(main())

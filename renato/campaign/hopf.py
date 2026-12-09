"""Primer coeficiente de Lyapunov en las dos bifurcaciones de la Sec. 3.4."""
from itertools import permutations
import numpy as np
from scipy.linalg import eig


def calcular(r):
    sigma, b, h = 10.0, 0.1, 1.0
    d = r + h - 1.0
    gamma = np.sqrt(b * (r-1))
    A = np.array([[-sigma, sigma, 0], [1, -1, -gamma],
                  [d*gamma, d*gamma, -b*d]])
    valores, izq, der = eig(A, left=True, right=True)
    j = np.argmax(valores.imag)
    omega = valores[j].imag
    q, p = der[:, j], izq[:, j]
    p = p / np.conj(np.vdot(p, q))
    assert np.allclose(A @ q, 1j * omega * q)
    assert np.allclose(A.T @ p, -1j * omega * p)
    assert np.allclose(np.linalg.norm(q), 1.0) and np.allclose(np.vdot(p, q), 1.0)

    def B(u, v):
        return np.array([0, -u[0]*v[2] - u[2]*v[0],
                         d*(u[0]*v[1]+u[1]*v[0])
                         + gamma*((u[0]+u[1])*v[2]+u[2]*(v[0]+v[1]))
                         - 2*b*u[2]*v[2]])

    def C(u, v, w):
        return np.array([0, 0, sum(u[i]*v[j]*w[k]
                                   for i, j, k in permutations(range(3)))])

    h11 = -np.linalg.solve(A, B(q, q.conj()))
    h20 = np.linalg.solve(2j*omega*np.eye(3)-A, B(q, q))
    g21 = C(q, q, q.conj()) + 2*B(q, h11) + B(q.conj(), h20)
    ell1 = np.vdot(p, g21).real/(2*omega)
    return omega, ell1


if __name__ == '__main__':
    print("r,omega,ell1")
    for r in [40-10*np.sqrt(3), 40+10*np.sqrt(3)]:
        w, ell = calcular(r)
        print(f"{r:.15g},{w:.15g},{ell:.15g}")

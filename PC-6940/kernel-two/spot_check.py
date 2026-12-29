"""Optional floating-point cross-check of conventions. Requires NumPy."""
import numpy as np
from itertools import combinations

rng = np.random.default_rng(6940)
x = np.array([[0, 1], [1, 0]], dtype=complex)
y = np.array([[0, -1j], [1j, 0]])
z = np.diag([1., -1.])
eye = np.eye(2)


def tensor(seq):
    out = np.eye(1)
    for a in seq:
        out = np.kron(out, a)
    return out


def check(n):
    d, m = 2**n, 2*n+1
    S = [tensor([z]*n)] + [tensor([eye]*j + [p] + [z]*(n-j-1))
                            for j in range(n) for p in (x, y)]
    H = sum(np.kron(s, s) for s in S)
    F = np.eye(d*d).reshape(d, d, d, d).swapaxes(0, 1).reshape(d*d, d*d)
    R = H-3*np.eye(d*d)+2*F
    V = np.linalg.qr(rng.normal(size=(d, 2))+1j*rng.normal(size=(d, 2)))[0]
    w = (np.kron(V[:, 0], V[:, 1])-np.kron(V[:, 1], V[:, 0]))/np.sqrt(2)
    E = np.stack([np.kron(V@p@V.conj().T, np.eye(d))@w for p in (x, y, z)])
    B = np.stack([V.conj().T@s@V for s in S])
    a2 = np.sum(np.trace(B, axis1=1, axis2=2).real**2)/4
    delta = 3-np.linalg.norm(B)**2/2
    assert delta >= 2*a2-1e-10
    assert abs(np.vdot(w, H@w)+3-delta-2*a2) < 1e-10
    assert abs(sum(np.vdot(e, H@e) for e in E)-3+delta-2*a2) < 1e-10
    for s in S:
        j = np.kron(s, np.eye(d))
        assert np.linalg.norm(R@(j@w)+j@(H@w+3*w)) < 1e-10
    rho = V@V.conj().T/2
    t = 0.72
    total = 0.
    for k in range(0, m+1, 2):
        for sub in combinations(S, k):
            T = np.eye(d)*1j**(k//2)
            for s in sub:
                T = T@s
            total += t**k*np.trace(rho@T).real**2
    l, Q = np.linalg.eigh(H)
    weights = np.diag(Q.conj().T@np.kron(rho, rho)@Q)
    spectrum = np.real((1+1j*t)**((m+l)/2)*(1-1j*t)**((m-l)/2))
    assert abs(total-weights@spectrum) < 1e-10
    assert np.linalg.norm((Q*(2**(m/2)*np.cos(l*np.pi/4)))@Q.conj().T-d*F) < 1e-9
    print(f"n={n}: means, transfer, enumerator and swap passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    for n in (2, 3, 4):
        check(n)

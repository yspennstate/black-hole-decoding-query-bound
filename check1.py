"""Exact small check: the Grover form of the Yoshida-Kitaev decoder on Haar unitaries, the guess weight g, and the lower bound."""
import numpy as np
rng = np.random.default_rng(20261225)


def haar(n):
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); q, r = np.linalg.qr(z); p = np.diag(r); return q * (p / abs(p))


def run(a, b, d, jmax, reps=1):
    N = a * b; c = N // d; F = np.zeros(jmax + 1); g = 0
    for _ in range(reps):
        U = haar(N)
        # axes: r, x (CD index), y (C'D' index), r'
        ua = U.reshape(N, a, b)
        s = np.einsum("xrb,ysb->rxys", ua, ua.conj()) / (a * np.sqrt(b))
        def PD(v):
            w = v.reshape(a, c, d, c, d, a); t = np.einsum("rcdedq->rceq", w) / d
            o = np.zeros_like(w); i = np.arange(d); o[:, :, i, :, i, :] = t[None]; return o.reshape(a, N, N, a)
        def back(v): return np.einsum("rxyq,yz->rxzq", v, U, optimize=True)          # U^T on C'D'
        def forth(v): return np.einsum("rxzq,yz->rxyq", v, U.conj(), optimize=True)   # U^* on A'B'
        def RA(v):                                                                      # 2P-1, P on A'R'
            w = v.reshape(a, N, a, b, a); t = np.einsum("rxabа->rxb".replace("а", "a"), w) / a
            o = np.zeros_like(w); i = np.arange(a); o[:, :, i, :, i] = t[None]; return (2 * o - w).reshape(a, N, N, a)
        def fid(v): t = np.einsum("rxyr->xy", v) / np.sqrt(a); return float(np.sum(abs(t) ** 2))
        F[0] += fid(s)
        for j in range(1, jmax + 1):
            s = s - 2 * PD(s); s = forth(RA(back(s))); F[j] += fid(s)
        K = U.reshape(c, d, a, b).transpose(0, 3, 2, 1).reshape(c, b, a * d)
        g += max(np.linalg.norm(K[x], 2) ** 2 for x in range(c)) * (b / c) * c / N
    return F / reps, g / reps


def main():
    for a, b, d in [(2, 8, 4), (2, 16, 8), (2, 32, 8), (3, 24, 8), (3, 48, 12), (4, 32, 16)]:
        N = a * b; c = N // d; jm = {2: 2, 3: 3, 4: 4}[a]; F, g = run(a, b, d, jm)
        D = 1 / a**2 + 1 / d**2 - 1 / (a * d) ** 2; th = np.arcsin(np.sqrt(D))
        print(f"a={a} b={b} c={c} d={d}  sqrt g {np.sqrt(g):.3f}  1/a+1/sqrt c {1/a+1/np.sqrt(c):.3f}")
        for j in range(jm + 1):
            T = 2 * j + 1; print(f"   T={T}  F {F[j]:.4f}  sin^2 {np.sin(T*th)**2:.4f}  bound {min(1,(1/a+2*T*np.sqrt(g))**2):.3f}  T=0 value {1/a**2:.4f}")


if __name__ == "__main__":
    main()

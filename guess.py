"""p_guess(X|B') for Haar U, compared with (1/a + 1/sqrt c)^2. rho_{B'|x} = (c/(ab)) Tr_A Q_x, Q_x = U^dag (|x><x| (x) 1_D) U.
Upper bound used: (b/c) max_x norm(rho_x) = (1/a) max_x norm(Tr_A Q_x). Lower bound: pretty good measurement."""
import numpy as np, sys, json
res = []
rng = np.random.default_rng(20261226)
out = []
for a, b, d in [(4, 64, 16), (4, 256, 16), (8, 32, 16), (8, 128, 32), (16, 32, 32), (16, 64, 64), (32, 32, 64), (2, 256, 16)]:
    N = a * b; c = N // d
    z = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); q, r = np.linalg.qr(z); U = q * (np.diag(r) / abs(np.diag(r)))
    rows = U.reshape(c, d, a, b)                       # <x delta| U |i j>
    top = 0.0; rhos = []
    for x in range(c):
        K = rows[x].transpose(1, 0, 2).reshape(a * d, b)   # rows (i,delta), columns j
        rho = (c / (a * b)) * (K.T @ K.conj()); rhos.append(rho)
        top = max(top, np.linalg.norm(rho, 2))
    up = (b / c) * top
    S = sum(rhos) / c; w, v = np.linalg.eigh(S); Sm = v @ np.diag(np.where(w > 1e-12, w, np.inf) ** -0.5) @ v.conj().T
    pgm = sum(np.real(np.trace(Sm @ rh @ Sm @ rh)) for rh in rhos) / c ** 2
    th = (1 / a + 1 / np.sqrt(c)) ** 2
    out.append(f"a={a:3d} b={b:4d} c={c:4d} d={d:4d}  PGM {pgm:.5f} <= p_guess <= {up:.5f}   (1/a+1/sqrt c)^2 = {th:.5f}  1/a^2 = {1/a**2:.5f}")
    print(out[-1], flush=True); res.append([a, b, c, d, pgm, up, th])
    json.dump(res, open("guess.json", "w"))

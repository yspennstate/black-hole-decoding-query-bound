"""Three further exact simulations of the Grover form of the Yoshida-Kitaev decoder on Haar random unitaries.
(1) the spread of the fidelity over 60 unitaries at a=3, b=24, d=8, T=5;
(2) the best fidelity over T = 1,3,5,7 as the late radiation d grows, at a=3, b=24 (five unitaries each);
(3) the fidelity against T*theta for a = 2, 3, 4, 6 with b = 8a and d = 4a (one unitary each).
Writes yk_more.json and yk_more.txt. Uses run() from check1.py."""
import json
import numpy as np
import check1

check1.rng = np.random.default_rng(20261227)
out = {}
lines = []


def theta(a, d):
    return float(np.arcsin(np.sqrt(1 / a**2 + 1 / d**2 - 1 / (a * d) ** 2)))


# (1) spread over unitaries
a, b, d = 3, 24, 8
F5 = [float(check1.run(a, b, d, 3)[0][2]) for _ in range(60)]
th = theta(a, d)
out["spread"] = {"a": a, "b": b, "d": d, "T": 5, "F": F5, "theory": float(np.sin(5 * th) ** 2)}
lines.append("spread a=%d b=%d d=%d T=5: mean %.4f sd %.4f min %.4f max %.4f  sin^2 %.4f" %
             (a, b, d, np.mean(F5), np.std(F5), min(F5), max(F5), np.sin(5 * th) ** 2))

# (2) dependence on d
a, b = 3, 24
rows = []
for d in [3, 4, 6, 8, 12, 24]:
    F, g = check1.run(a, b, d, 3, reps=5)
    j = int(np.argmax(F)); T = 2 * j + 1; th = theta(a, d)
    rows.append([d, T, float(F[j]), float(np.sin(T * th) ** 2)])
    lines.append("dscan a=%d b=%d d=%d c=%d: best T=%d  F %.4f  sin^2 %.4f" % (a, b, d, a * b // d, T, F[j], np.sin(T * th) ** 2))
out["dscan"] = rows

# (3) collapse onto the Grover form
rows = []
for a in [2, 3, 4, 6]:
    b, d = 8 * a, 4 * a; th = theta(a, d)
    F, g = check1.run(a, b, d, 4)
    for j in range(5):
        T = 2 * j + 1
        rows.append([a, T, float(F[j]), float(T * th / (np.pi / 2))])
        lines.append("ascan a=%d b=%d d=%d T=%d  F %.4f  x %.4f  sin^2(pi x/2) %.4f" % (a, b, d, T, F[j], T * th / (np.pi / 2), np.sin(T * th) ** 2))
out["ascan"] = rows

json.dump(out, open("yk_more.json", "w", encoding="utf-8"), indent=1)
open("yk_more.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))

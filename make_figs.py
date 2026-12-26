"""Figures of the decoder paper as TikZ files in figs/, and the numbers quoted in the text in numbers.json.
Inputs: check1.txt (exact simulation of the Yoshida-Kitaev decoder) and guess.json (guessing probabilities)."""
import json, math, os, re

os.makedirs("figs", exist_ok=True)
W, H = 9.0, 5.0


def axes(xmin, xmax, ymin, ymax, xt, yt, xl, yl):
    s = [r"\draw (0,0) rectangle (%.2f,%.2f);" % (W, H)]
    X = lambda x: (x - xmin) / (xmax - xmin) * W
    Y = lambda y: (y - ymin) / (ymax - ymin) * H
    for v, lab in xt: s.append(r"\draw (%.3f,0) -- (%.3f,0.1); \node[below] at (%.3f,0) {$%s$};" % (X(v), X(v), X(v), lab))
    for v, lab in yt: s.append(r"\draw (0,%.3f) -- (0.1,%.3f); \node[left] at (0,%.3f) {$%s$};" % (Y(v), Y(v), Y(v), lab))
    s.append(r"\node at (%.2f,-0.9) {%s};" % (W / 2, xl))
    s.append(r"\node[rotate=90] at (-1.1,%.2f) {%s};" % (H / 2, yl))
    return s, X, Y


def line(pts, X, Y, style=""):
    return r"\draw[%s] %s;" % (style, " -- ".join("(%.3f,%.3f)" % (X(x), Y(y)) for x, y in pts))


def marks(pts, X, Y, kind):
    out = []
    for x, y in pts:
        u, v = X(x), Y(y)
        if kind == "o": out.append(r"\draw (%.3f,%.3f) circle (0.07);" % (u, v))
        elif kind == "*": out.append(r"\fill (%.3f,%.3f) circle (0.07);" % (u, v))
        elif kind == "^": out.append(r"\draw (%.3f,%.3f) -- (%.3f,%.3f) -- (%.3f,%.3f) -- cycle;" % (u - .08, v - .06, u + .08, v - .06, u, v + .08))
        else: out.append(r"\draw (%.3f,%.3f) rectangle (%.3f,%.3f);" % (u - .06, v - .06, u + .06, v + .06))
    return out


def save(name, body, caption, label, width=None):
    tex = "\\begin{figure}[htbp]\n\\centering\n\\begin{tikzpicture}[font=\\small]\n" + "\n".join(body) + \
          "\n\\end{tikzpicture}\n\\caption{%s}\\label{%s}\n\\end{figure}\n" % (caption, label)
    open("figs/fig_%s.tex" % name, "w", encoding="utf-8").write(tex)


nums = {}

# Figure 1: the experiment.
s = [r"\node[draw,minimum width=1.6cm,minimum height=2.2cm] (U) at (4,1.5) {$U$};",
     r"\node (A) at (2.2,2.2) {$A$}; \node (B) at (2.2,0.8) {$B$};",
     r"\node (R) at (0,2.2) {$R$}; \node (Bp) at (0,0.8) {$B'$};",
     r"\draw[densely dotted,thick] (R) -- (A); \draw[densely dotted,thick] (Bp) -- (B);",
     r"\draw (A) -- (3.2,2.2); \draw (B) -- (3.2,0.8);",
     r"\node (C) at (5.8,2.2) {$C$}; \node (D) at (5.8,0.8) {$D$};",
     r"\draw (4.8,2.2) -- (C); \draw (4.8,0.8) -- (D);",
     r"\node[right] at (6.1,2.2) {remaining hole, dimension $c$};",
     r"\node[right] at (6.1,0.8) {late radiation, dimension $d$};",
     r"\node[left] at (-0.3,2.2) {reference}; \node[left] at (-0.3,0.8) {early radiation};",
     r"\draw[dashed,rounded corners] (-3.3,0.2) rectangle (-0.1+0.35,1.3); \draw[dashed,rounded corners] (5.4,0.2) rectangle (10.6,1.3);",
     r"\node at (4,-0.4) {the observer holds $B'$ and $D$ (dashed) and may call $U$, $U^\dagger$, $U^*$, $U^{\mathsf T}$};"]
save("setting", s, r"The experiment of Hayden and Preskill. The diary $A$ is entangled with the reference $R$, the old hole $B$ with the early radiation $B'$ (dotted lines). After the dynamics $U$ the observer holds $B'$ and the late radiation $D$; the remaining hole $C$ stays out of reach. The goal is a system $R'$ entangled with $R$.", "fig:setting")

# Figure 2: the hybrid argument.
s = [r"\node[draw,minimum width=1.2cm] (U1) at (1.5,1) {$U_1$}; \node[draw,minimum width=1.2cm,minimum height=1.2cm] (Y) at (3.5,1) {$Y$};",
     r"\draw (0,1.3) -- (U1.west |- 0,1.3); \draw (0,0.7) -- (U1.west |- 0,0.7); \draw (U1.east |- 0,1.3) -- (Y.west |- 0,1.3); \draw (U1.east |- 0,0.7) -- (Y.west |- 0,0.7);",
     r"\draw (Y.east |- 0,1.3) -- (5,1.3) node[right] {$x$ (hole, measured)}; \draw (Y.east |- 0,0.7) -- (5,0.7) node[right] {$Y_x$ acts on $D$};",
     r"\node at (2.5,-0.2) {$U=YU_1$, \quad $Y=\sum_x|x\rangle\langle x|\otimes Y_x$};",
     r"\node[draw,rounded corners,align=center] at (11.0,1.6) {real oracle: blocks $Y_{x'}$, all $x'$};",
     r"\node[draw,rounded corners,align=center] at (11.0,0.3) {hybrid oracle: block $Y_x$ replaced\\ by a fresh $Y'_x$};",
     r"\draw[->] (11.0,1.25) -- (11.0,0.75);",
     r"\node[align=center] at (11.0,-0.9) {the runs differ only where a call has hole part $x$,\\ and the early radiation reveals $x$ with probability $p_{\mathrm{guess}}$};"]
save("hybrid", s, r"The proof of Theorem~\ref{thm:general}. The dynamics is split into a known unitary $U_1$ and independent random unitaries $Y_x$ on the late radiation, one for each state $x$ of the hole. In the hybrid run the oracle no longer contains the block that acted on the observer's radiation, so the radiation carries no information about the diary.", "fig:hybrid")

# Figure 3: Yoshida-Kitaev decoder, exact simulation.
rows = {}; cur = None
for ln in open("check1.txt", encoding="utf-8"):
    m = re.match(r"a=(\d+) b=(\d+) c=(\d+) d=(\d+)", ln)
    if m: cur = tuple(int(v) for v in m.groups()); rows[cur] = []; continue
    m = re.match(r"\s+T=(\d+)\s+F ([\d.]+)\s+sin\^2 ([\d.]+)", ln)
    if m and cur: rows[cur].append((int(m[1]), float(m[2]), float(m[3])))
s, X, Y = axes(0, 10, 0, 1, [(1, "1"), (3, "3"), (5, "5"), (7, "7"), (9, "9")], [(0, "0"), (0.5, "0.5"), (1, "1")], "number $T$ of calls", "fidelity $F$")
for key, kind in [((3, 48, 12, 12), "o"), ((4, 32, 8, 16), "^")]:
    a, b, c, d = key; th = math.asin(math.sqrt(1 / a**2 + 1 / d**2 - 1 / (a * d)**2))
    s.append(line([(t / 10, math.sin(t / 10 * th)**2) for t in range(0, 101)], X, Y, "dashed" if a == 3 else ""))
    s += marks([(T, F) for T, F, _ in rows[key]], X, Y, kind)
nums["best_a4"] = max(F for T, F, _ in rows[(4, 32, 8, 16)])
save("yk", s, r"Fidelity of the decoder of Yoshida and Kitaev after $T$ calls, exact simulation for one Haar random $U$. Circles: $a=3$, $b=48$, $c=d=12$. Triangles: $a=4$, $b=32$, $c=8$, $d=16$. Dashed and solid lines: $\sin^2(T\theta)$ with $\sin^2\theta=1/a^2+1/d^2-1/(ad)^2$ for the two cases.", "fig:yk")

# Figure 4: the bound against the decoder for a = 64, c = 2^20.
a, c = 64, 2**20; th = math.asin(1 / a); g = min(1 / a + math.sqrt(2 / c), math.sqrt(2) / a + 1 / math.sqrt(c))
yk99 = next(T for T in range(1, 1000, 2) if math.sin(T * th)**2 >= 0.99)
lb99 = math.ceil((math.asin(math.sqrt(0.99)) - math.asin(1 / a)) / math.acos(1 - g * g))
nums.update(YK99=yk99, LB99=lb99)
s, X, Y = axes(0, 110, 0, 1, [(0, "0"), (25, "25"), (50, "50"), (75, "75"), (100, "100")], [(0, "0"), (0.5, "0.5"), (1, "1")], "number $T$ of calls", "fidelity")
s.append(line([(T, math.sin(T * th)**2) for T in range(0, 111)], X, Y))
s.append(line([(T, math.sin(min(math.pi / 2, math.asin(1 / a) + T * math.acos(1 - g * g)))**2) for T in range(0, 111)], X, Y, "dashed"))
s.append(r"\node[right] at (%.2f,%.2f) {decoder}; \node[right] at (%.2f,%.2f) {bound};" % (X(70), Y(0.8), X(66), Y(0.95)))
save("compare", s, r"For $a=64$ and $c=2^{20}$: the fidelity $\sin^2(T\theta)$, $\sin\theta=1/a$, of the decoder of Yoshida and Kitaev (solid) and the bound $\sin^2(\arcsin\frac1a+T\arccos(1-\kappa^2))$ of Theorem~\ref{thm:general} with $\kappa^2$ in place of $p_{\mathrm{guess}}$ (dashed), which is the bound of Theorem~\ref{thm:haar} to leading order.", "fig:compare")

# Figure 5: guessing probability.
G = json.load(open("guess.json", encoding="utf-8"))
s, X, Y = axes(0, 0.5, 0, 0.5, [(0, "0"), (0.1, "0.1"), (0.2, "0.2"), (0.3, "0.3"), (0.4, "0.4"), (0.5, "0.5")], [(0, "0"), (0.1, "0.1"), (0.2, "0.2"), (0.3, "0.3"), (0.4, "0.4"), (0.5, "0.5")], r"$(1/a+1/\sqrt c)^2$", "guessing probability")
s.append(line([(0, 0), (0.5, 0.5)], X, Y, "thin"))
s += marks([(th_, up) for a_, b_, c_, d_, pgm, up, th_ in G if th_ <= 0.5], X, Y, "^")
s += marks([(th_, pgm) for a_, b_, c_, d_, pgm, up, th_ in G if th_ <= 0.5], X, Y, "o")
nums["PGRATIO"] = max(up / pgm for a_, b_, c_, d_, pgm, up, th_ in G)
nums["guess_rows"] = len(G)
save("guess", s, r"The guessing probability for one Haar random $U$ of each of %d sizes ($a$ from $2$ to $32$, $ab$ up to $1024$), plotted against $(1/a+1/\sqrt c)^2$. Triangles: the upper bound $\frac1a\max_x\|\operatorname{Tr}_AQ_x\|$ of~\eqref{eq:pg-norm}. Circles: the pretty good measurement, a lower bound. The line is the diagonal." % len(G), "fig:guess")

# Figures 6 to 8: further exact simulations (yk_more.py).
M = json.load(open("yk_more.json", encoding="utf-8"))
sp = M["spread"]; F5 = sp["F"]; mean = sum(F5) / len(F5); sd = math.sqrt(sum((f - mean)**2 for f in F5) / len(F5))
nums.update(spread_mean=round(mean, 3), spread_sd=round(sd, 3), spread_n=len(F5), spread_min=round(min(F5), 3), spread_max=round(max(F5), 3), spread_theory=round(sp["theory"], 3))
x0 = math.floor(min(min(F5), sp["theory"]) * 100) / 100; x1 = math.ceil(max(max(F5), sp["theory"]) * 100) / 100; bw = 0.005
nb = int(round((x1 - x0) / bw)); cnt = [0] * nb
for f in F5: cnt[min(nb - 1, int((f - x0) / bw))] += 1
ym = 10 * math.ceil(max(cnt) * 1.3 / 10)
xt = [(round(0.02 * k, 2), "%.2f" % (0.02 * k)) for k in range(0, 51) if x0 - 1e-9 <= 0.02 * k <= x1 + 1e-9]
s, X, Y = axes(x0, x1, 0, ym, xt, [(v, str(v)) for v in range(0, ym + 1, 10)], "fidelity $F$ after $T=5$ calls", "number of unitaries")
for k, n in enumerate(cnt):
    if n: s.append(r"\draw (%.3f,0) rectangle (%.3f,%.3f);" % (X(x0 + bw * k), X(x0 + bw * (k + 1)), Y(n)))
s.append(line([(sp["theory"], 0), (sp["theory"], ym)], X, Y, "dashed"))
s.append(r"\node[left] at (%.2f,%.2f) {$\sin^2(5\theta)$};" % (X(sp["theory"]) - 0.1, Y(ym * 0.93)))
save("spread", s, r"Spread of the fidelity over Haar random $U$. Histogram of the fidelity of the decoder of Yoshida and Kitaev after $T=5$ calls for %d independent unitaries with $a=3$, $b=24$, $c=9$, $d=8$. The mean is %.3f and the standard deviation %.3f. The dashed line is $\sin^2(5\theta)$." % (len(F5), mean, sd), "fig:spread")

D = M["dscan"]
s, X, Y = axes(-0.5, len(D) - 0.5, 0, 1, [(i, str(r[0])) for i, r in enumerate(D)], [(0, "0"), (0.5, "0.5"), (1, "1")], "size $d$ of the late radiation", "best fidelity $F$")
s += marks([(i, r[2]) for i, r in enumerate(D)], X, Y, "o")
s += marks([(i, r[3]) for i, r in enumerate(D)], X, Y, "^")
for i, r in enumerate(D): s.append(r"\node[above] at (%.3f,%.3f) {$T=%d$};" % (X(i), H, r[1]))
save("dscan", s, r"The best fidelity over $T\in\{1,3,5,7\}$ for $a=3$ and $b=24$ as the late radiation $d$ grows, averaged over five Haar random unitaries. Circles: the simulation. Triangles: $\sin^2(T\theta)$ with the same $T$, printed above each column.", "fig:dscan")

A = M["ascan"]
s, X, Y = axes(0, 2.5, 0, 1, [(0, "0"), (0.5, "0.5"), (1, "1"), (1.5, "1.5"), (2, "2")], [(0, "0"), (0.5, "0.5"), (1, "1")], r"$2T\theta/\pi$", "fidelity $F$")
s.append(line([(0.025 * k, math.sin(math.pi / 2 * 0.025 * k)**2) for k in range(0, 101)], X, Y))
for a_, kind in [(2, "o"), (3, "*"), (4, "^"), (6, "s")]:
    s += marks([(r[3], r[2]) for r in A if r[0] == a_ and r[3] <= 2.5], X, Y, kind)
save("ascan", s, r"Fidelity of the decoder of Yoshida and Kitaev against $2T\theta/\pi$ for one Haar random $U$ at each of $a=2,3,4,6$, with $b=8a$ and $d=4a$ (open circles, filled circles, triangles, squares). The curve is $\sin^2(T\theta)$ drawn against $2T\theta/\pi$.", "fig:ascan")

json.dump(nums, open("numbers.json", "w", encoding="utf-8"), indent=1)
print(nums)

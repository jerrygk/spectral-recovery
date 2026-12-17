"""Figure 1: leaf vs ring probes for benzene C6 and two triangles 2K3.
Exact energies from brute-force diagonalisation of the decorated graphs."""
import numpy as np, matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

def adj(n, e):
    A = np.zeros((n, n))
    for i, j in e: A[i, j] = A[j, i] = 1
    return A

def corona(A, r, ring):
    n = len(A); N = n*(r+1); B = np.zeros((N, N)); B[:n, :n] = A
    for i in range(n):
        b = n + i*r
        for k in range(r):
            B[i, b+k] = B[b+k, i] = 1
            if ring:
                x, y = b+k, b+(k+1) % r; B[x, y] = B[y, x] = 1
    return B

E = lambda M: np.abs(np.linalg.eigvalsh(M)).sum()
C6 = adj(6, [(i, (i+1) % 6) for i in range(6)])
T2 = adj(6, [(0,1),(1,2),(0,2),(3,4),(4,5),(3,5)])
rl = np.arange(1, 21); rr = np.arange(10, 31)
dl = [E(corona(C6, r, 0)) - E(corona(T2, r, 0)) for r in rl]
dr = [E(corona(C6, r, 1)) - E(corona(T2, r, 1)) for r in rr]
# closed form for the ring probe (valid for r >= 2(n-1) = 10)
mu1 = np.array([2,1,1,-1,-1,-2.]); mu2 = np.array([2,2,-1,-1,-1,-1.])
f = lambda mu, r: np.sqrt((mu-2)**2 + 4*r).sum()
rc = np.linspace(10, 30, 200)
dc = [f(mu1, r) - f(mu2, r) for r in rc]
print("max |leaf diff| =", max(abs(x) for x in dl))
print("max |ring diff - closed form| =",
      max(abs(d - (f(mu1, r) - f(mu2, r))) for d, r in zip(dr, rr)))

plt.rcParams.update({"font.size": 9, "font.family": "serif"})
fig, ax = plt.subplots(figsize=(5.2, 2.6))
ax.axhline(0, color="0.6", lw=0.8)
ax.plot(rl, dl, "s", ms=3.5, color="#1b6ca8", label=r"leaf probe $G\circ\overline{K}_r$ (exact zero)")
ax.plot(rc, dc, "-", lw=1, color="#c0392b", alpha=0.6)
ax.plot(rr, dr, "o", ms=3.5, color="#c0392b", label=r"ring probe $G\circ C_r$, $r\geq 10$")
ax.set_xlabel(r"decoration size $r$")
ax.set_ylabel(r"$\mathcal{E}(C_6\,\circ\,\cdot)-\mathcal{E}(2K_3\,\circ\,\cdot)$")
ax.legend(frameon=False, loc="lower right")
fig.tight_layout(); fig.savefig("fig_probes.pdf")

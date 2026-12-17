"""Leaf-corona energy difference for the 444-vertex star forests
G = 5K_{1,33} + K_{1,273},  H = 4K_{1,105} + 20K_1  (closed form, verified by MATLAB eig)."""
import numpy as np, matplotlib
matplotlib.use("pdf"); import matplotlib.pyplot as plt
def F(forest, iso, r):
    return sum(c*(2*np.sqrt(m+4*r)+(m-1)*np.sqrt(4*r)) for m,c in forest)+iso*np.sqrt(4*r)
r=np.linspace(0.5,120,2000)
d=F([(33,5),(273,1)],0,r)-F([(105,4)],20,r)
plt.rcParams.update({"font.size":9,"font.family":"serif"})
fig,ax=plt.subplots(figsize=(5.2,2.5))
ax.axhline(0,color="0.6",lw=0.8); ax.plot(r,d,color="#1b6ca8",lw=1.2)
for rr,lab in [(4,r"$r=4$"),(64,r"$r=64$")]:
    ax.plot([rr],[0],"o",color="#c0392b",ms=5); ax.annotate(lab,(rr,0),(rr+3,0.12),fontsize=8)
ax.set_xlabel(r"leaves per vertex $r$"); ax.set_ylabel(r"$\mathcal{E}(G\circ\overline{K}_r)-\mathcal{E}(H\circ\overline{K}_r)$")
ax.set_ylim(-0.35,0.45); fig.tight_layout(); fig.savefig("fig_twosample.pdf")
s=np.sign(d); print("sign changes at r ≈", r[np.where(np.diff(s)!=0)[0]])

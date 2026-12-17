"""From a square-sumset array A+B ⊆ squares (|A| = k+2, |B| = k) build two star forests
with different squared spectra whose leaf-corona energies agree at k positive integers r.
All arithmetic exact (Python integers / Fractions)."""
import math, json, sys
from fractions import Fraction

def nullvec(rows):
    A=[[Fraction(x) for x in r] for r in rows]; R=len(A); C=len(A[0]); piv=[]; r=0
    for c in range(C):
        p=next((i for i in range(r,R) if A[i][c]!=0),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]; A[r]=[x/A[r][c] for x in A[r]]
        for i in range(R):
            if i!=r and A[i][c]!=0: A[i]=[a-A[i][c]*b for a,b in zip(A[i],A[r])]
        piv.append(c); r+=1
    free=[c for c in range(C) if c not in piv]; f=free[0]
    v=[Fraction(0)]*C; v[f]=Fraction(1)
    for i,c in enumerate(piv): v[c]=-A[i][f]
    l=math.lcm(*[x.denominator for x in v]); v=[int(x*l) for x in v]
    g=math.gcd(*v); return [x//g for x in v]

def collision(A,B):
    a0=min(A); M=sorted(a-a0 for a in A if a!=a0)          # 0 ∈ A'
    T=sorted(math.isqrt(b+a0) for b in B)                   # B' = {t^2}
    assert all(math.isqrt(b+a0)**2==b+a0 for b in B)
    if any(t%2 for t in T):                                 # make t even: scale by 4
        M=[4*m for m in M]; T=[2*t for t in T]
    assert all(math.isqrt(m+t*t)**2==m+t*t for m in M for t in T)
    rows=[[math.isqrt(m+t*t)-t for m in M] for t in T]      # sqrt(m+4r)-sqrt(4r), r=t^2/4
    w=nullvec(rows)
    R=[t*t//4 for t in T]
    for r,row in zip(R,rows): assert sum(wi*x for wi,x in zip(w,row))==0
    G={m:wi for m,wi in zip(M,w) if wi>0}; H={m:-wi for m,wi in zip(M,w) if wi<0}
    nG=sum((m+1)*c for m,c in G.items()); nH=sum((m+1)*c for m,c in H.items())
    return dict(k=len(T),R=R,M=M,w=w,G=G,H=H,isoG=max(0,nH-nG),isoH=max(0,nG-nH),n=max(nG,nH))

def leafE(forest,iso,r):   # exact-formula leaf energy, float, for an off-sample check
    return sum(c*(2*math.sqrt(m+4*r)+(m-1)*math.sqrt(4*r)) for m,c in forest.items())+iso*math.sqrt(4*r)

arrays={
 "k=1 (3x1)": ([0,5,12],[4]),   # 0+4,5+4,12+4 squares
 "k=2 (4x2)": ([0,60,165,480],[4,196]),
 "k=3 (5x3)": ([0,1845,9405,31680,131040],[4,2916,93636]),
 "k=4 (6x4, Levinstein 2026)": ([2988**2,4356**2,5787**2,11164**2,17046**2,23948**2],[0,16594560,137675520,1202947200]),
}
out={}
for name,(A,B) in arrays.items():
    assert all(math.isqrt(a+b)**2==a+b for a in A for b in B), name
    c=collision(A,B); out[name]=c
    off=[r for r in range(1,4) if r not in c["R"]][0]
    d=leafE(c["G"],c["isoG"],off)-leafE(c["H"],c["isoH"],off)
    print(f"{name}: samples r={c['R']}\n   star sizes m={c['M']}\n   w={c['w']}  order n={c['n']:,}  off-sample check r={off}: diff={d:.4g}")
json.dump(out,open("collisions.json","w"),indent=1)

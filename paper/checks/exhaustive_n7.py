import numpy as np, itertools
n=7; idx=list(itertools.combinations(range(n),2)); L=len(idx)
I=np.array([i for i,j in idx]); J=np.array([j for i,j in idx])
reps={}
for start in range(0,1<<L,1<<16):
    m=np.arange(start,start+(1<<16))
    bits=((m[:,None]>>np.arange(L))&1).astype(float)
    A=np.zeros((len(m),n,n)); A[:,I,J]=bits; A[:,J,I]=bits
    ev=np.round(np.linalg.eigvalsh(A),7)
    _,u=np.unique(ev,axis=0,return_index=True)
    for k in u: reps.setdefault(tuple(ev[k]),A[k])
print("distinct spectra n=7:",len(reps))
keys=list(reps); mus=np.array(keys)
R0=np.arange(1,2*n); R1=np.arange(2*n-2,2*n-2+2*n-1)
Ec=lambda r: np.abs(2*np.cos(2*np.pi*np.arange(r)/r)).sum()
# spot-check formula against diagonalisation on 40 reps
def corona(A,r,ring):
    N=n*(r+1);B=np.zeros((N,N));B[:n,:n]=A
    for i in range(n):
        b=n+i*r
        for k in range(r):
            B[i,b+k]=B[b+k,i]=1
            if ring: x,y=b+k,b+(k+1)%r; B[x,y]=B[y,x]=1
    return B
E=lambda M: np.abs(np.linalg.eigvalsh(M)).sum()
err=0
for k in keys[::max(1,len(keys)//40)]:
    mu=np.array(k)
    for r in R1: err=max(err,abs(E(corona(reps[k],r,1))-(np.sqrt((mu-2)**2+4*r).sum()+n*(Ec(r)-2))))
    for r in R0: err=max(err,abs(E(corona(reps[k],r,0))-np.sqrt(mu**2+4*r).sum()))
print("formula vs diagonalisation, max error:",err)
sig=np.concatenate([np.sqrt(mus[:,:,None]**2+4*R0).sum(1), np.sqrt((mus[:,:,None]-2)**2+4*R1).sum(1)],1)
leaf=sig[:,:2*n-1]
def unsep(S):
    o=np.lexsort(S.T[::-1]); c=0
    D=np.max(np.abs(np.diff(S[o],axis=0)),1)
    return int((D<1e-8).sum()), D.min()
print("unseparated adjacent pairs (both probes):",unsep(sig))
print("unseparated adjacent pairs (leaf only):",unsep(leaf)[0])
# full pairwise min separation for both probes
from itertools import combinations
mind=min(np.max(np.abs(sig[a]-sig[b])) for a,b in combinations(range(len(keys)),2))
print("min pairwise separation (both probes):",mind)
cnt=sum(1 for a,b in combinations(range(len(keys)),2) if np.max(np.abs(leaf[a]-leaf[b]))<1e-8)
print("full pairwise leaf-only unseparated:",cnt)

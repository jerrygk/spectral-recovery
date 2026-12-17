import numpy as np, itertools
n=6; idx=list(itertools.combinations(range(n),2)); seen={}
for m in range(1<<len(idx)):
    A=np.zeros((n,n))
    for b,(i,j) in enumerate(idx):
        if m>>b&1: A[i,j]=A[j,i]=1
    mu=np.sort(np.linalg.eigvalsh(A)); k2=tuple(np.round(np.sort(mu**2),6)); k1=tuple(np.round(mu,6))
    d=seen.setdefault(k2,{})
    d.setdefault(k1,m)
hits=[(k2,d) for k2,d in seen.items() if len(d)>1]
print(len(hits))
for k2,d in hits[:3]:
    for k1,m in d.items(): print(k1, [idx[b] for b in range(len(idx)) if m>>b&1])
    print()

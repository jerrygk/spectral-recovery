import numpy as np, itertools
def corona(A,r,ring):
    n=len(A);N=n*(r+1);B=np.zeros((N,N));B[:n,:n]=A
    for i in range(n):
        b=n+i*r
        for k in range(r):
            B[i,b+k]=B[b+k,i]=1
            if ring: x,y=b+k,b+(k+1)%r; B[x,y]=B[y,x]=1
    return B
E=lambda M: np.abs(np.linalg.eigvalsh(M)).sum()
for n in range(2,7):
    idx=list(itertools.combinations(range(n),2)); reps={}
    for m in range(1<<len(idx)):
        A=np.zeros((n,n))
        for b,(i,j) in enumerate(idx):
            if m>>b&1: A[i,j]=A[j,i]=1
        key=tuple(np.round(np.linalg.eigvalsh(A),7))
        reps.setdefault(key,A)
    R0=range(1,2*n); R1=range(max(3,2*n-2),max(3,2*n-2)+2*n-1)
    sig={k:np.array([E(corona(A,r,0)) for r in R0]+[E(corona(A,r,1)) for r in R1]) for k,A in reps.items()}
    keys=list(sig); bad=0; leafonly=0; mind=np.inf
    for a,b in itertools.combinations(keys,2):
        d=np.max(np.abs(sig[a]-sig[b])); mind=min(mind,d)
        if d<1e-8: bad+=1
        if np.max(np.abs(sig[a][:2*n-1]-sig[b][:2*n-1]))<1e-8: leafonly+=1
    print(f"n={n}: distinct spectra={len(keys)}, pairs={len(keys)*(len(keys)-1)//2}, "
          f"unseparated by both probes={bad}, unseparated by leaf probe alone={leafonly}, min separation={mind:.2e}")

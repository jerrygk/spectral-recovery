import numpy as np, itertools
for n in range(2,8):
    idx=list(itertools.combinations(range(n),2)); L=len(idx)
    I=np.array([i for i,j in idx]); J=np.array([j for i,j in idx]); sq=set()
    for st in range(0,1<<L,1<<15):
        m=np.arange(st,min(st+(1<<15),1<<L)); bits=((m[:,None]>>np.arange(L))&1).astype(float)
        A=np.zeros((len(m),n,n)); A[:,I,J]=bits; A[:,J,I]=bits
        for row in np.round(np.sort(np.linalg.eigvalsh(A)**2,axis=1),8): sq.add(tuple(row))
    sq=sorted(sq); hits=[]
    for r in (1,2,3):
        F={s:sum(np.sqrt(np.array(s)+4*r)) for s in sq}
        items=sorted(F.items(),key=lambda x:x[1])
        for (s1,f1),(s2,f2) in zip(items,items[1:]):
            if abs(f1-f2)<1e-9: hits.append((r,s1,s2,f1))
    print(f"n={n}: distinct squared spectra={len(sq)}, one-sample collisions (r<=3): {len(hits)}", hits[:2])

import math, itertools
from collections import defaultdict
# components: K_{p,q} (1<=p<=q) contributes squared values pq,pq and p+q-2 zeros; K_1 contributes one zero
comps=[(p,q) for p in range(1,12) for q in range(p,12) if p+q<=12]
def forests(n, start=0):
    if n==0: yield (); return
    for i in range(start,len(comps)):
        p,q=comps[i]
        if p+q<=n:
            for rest in forests(n-p-q,i): yield ((p,q),)+rest
for n in range(8,13):
    seen={}
    for f in forests(n):
        for iso in range(0,n+1):
            pass
    # build all forests with isolated vertices to total n
    sq=set()
    for used in range(0,n+1):
        for f in forests(used):
            vals=[]
            for p,q in f: vals+= [p*q,p*q]+[0]*(p+q-2)
            vals+= [0]*(n-used)
            sq.add(tuple(sorted(vals)))
    found=[]
    for r in (1,2,3,4):
        F=defaultdict(list)
        for s in sq: F[round(sum(math.sqrt(a+4*r) for a in s),9)].append(s)
        found+=[(r,v) for v in F.values() if len(v)>1]
    print(f"n={n}: squared spectra={len(sq)}, collisions r<=4: {len(found)}", found[:1])

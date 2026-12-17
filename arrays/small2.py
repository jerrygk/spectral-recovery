import math, itertools
from fractions import Fraction
def Ms(t1,t2):
    D=t2*t2-t1*t1; out=[]
    for u in range(1,math.isqrt(D)+1):
        if D%u==0:
            v=D//u
            if (u^v)&1 or u==v: continue
            y1=(v-u)//2
            if y1>t1: out.append(y1*y1-t1*t1)
    return sorted(set(out))
best=[]
for t2 in range(2,121,2):
    for t1 in range(0,t2,2):
        M=Ms(t1,t2)
        for trip in itertools.combinations(M,3):
            r1=[math.isqrt(m+t1*t1)-t1 for m in trip]; r2=[math.isqrt(m+t2*t2)-t2 for m in trip]
            # null vector of 2x3: cross product
            w=[r1[1]*r2[2]-r1[2]*r2[1], r1[2]*r2[0]-r1[0]*r2[2], r1[0]*r2[1]-r1[1]*r2[0]]
            g=math.gcd(*w); w=[x//g for x in w]
            if 0 in w: continue
            nG=sum((m+1)*x for m,x in zip(trip,w) if x>0); nH=sum((m+1)*-x for m,x in zip(trip,w) if x<0)
            best.append((max(nG,nH),t1*t1//4,t2*t2//4,trip,w))
best.sort(); 
for b in best[:6]: print("n=%d  r=(%d,%d)  m=%s  w=%s"%b)

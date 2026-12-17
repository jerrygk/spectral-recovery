import numpy as np
rng=np.random.default_rng(7)
def ringcor(A,r):
    n=len(A);N=n*(r+1);B=np.zeros((N,N));B[:n,:n]=A
    for i in range(n):
        b=n+i*r
        for k in range(r):
            B[i,b+k]=B[b+k,i]=1; x,y=b+k,b+(k+1)%r; B[x,y]=B[y,x]=1
    return B
E=lambda M: np.abs(np.linalg.eigvalsh(M)).sum()
Ec=lambda r: np.abs(2*np.cos(2*np.pi*np.arange(r)/r)).sum()
worst=0
for trial in range(300):
    n=rng.integers(2,8); p=rng.random()
    A=np.triu((rng.random((n,n))<p).astype(float),1); A=A+A.T
    if trial%50==0: A=np.ones((n,n))-np.eye(n)   # K_n
    mu=np.linalg.eigvalsh(A)
    for r in range(max(3,2*n-2), 2*n+4):
        pred=np.sqrt((mu-2)**2+4*r).sum()+n*(Ec(r)-2)
        worst=max(worst,abs(E(ringcor(A,r))-pred))
print("max abs error, r>=max(3,2n-2):",worst)
# below threshold the formula can fail: K_6, r=3 (2*mu=10>3)
A=np.ones((6,6))-np.eye(6); mu=np.linalg.eigvalsh(A); r=3
print("K6 r=3 error:", E(ringcor(A,r))-(np.sqrt((mu-2)**2+4*r).sum()+6*(Ec(r)-2)))

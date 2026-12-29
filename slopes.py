"""Exact arithmetic in Q(zeta_15,zeta_229) for the figure-eight surgery slope.
Tests only the Kirby colour projection. No knot value is assumed here.
Integer arrays index coefficients of zeta_229^i zeta_15^j times 1 or sqrt(229).
"""
import numpy as np
from itertools import product
if not __debug__: raise RuntimeError("Run without -O")
a=[(i,j) for i,j in product(range(15),repeat=2) if (i,j)<((-i)%15,(-j)%15)]
h=list(range(1,115))
n=2+len(a)+len(h)
assert n==228 and len(a)==112
def zero():return np.zeros((2,229,15),dtype=np.int64)
one=zero();one[0,0,0]=1
r=zero();r[1,0,0]=1
def rt(v):return np.stack([229*v[1],v[0]])
def twist(v,m):
    y=list(v[:2])
    for t,(g,i) in zip(v[2:],a):y.append(np.roll(t,m*g*i,axis=2))
    for t,i in zip(v[114:],h):y.append(np.roll(t,2*m*i*i,axis=1))
    return y
def check(v):
    # l1 norm per vector, estimated in weights 1,sqrt(229)<16.
    a=max(int(abs(u[0]).sum()+16*abs(u[1]).sum()) for u in v)
    print("maximum weighted L1",a,flush=True)
    assert a*1000000<2**62
def apply(v):
    """Multiply by 30 sqrt(229) S. Form T^m separately."""
    check(v)
    p,b=v[:2];aa=v[2:114];hh=v[114:]
    common=rt(p+b+2*sum(aa));diff=15*(b-p)+30*sum(hh)
    y=[common+diff,common-diff]
    for g,i in a:
        t=p+b
        for (k,j),u in zip(a,aa):
            l=i*k+j*g
            t+=np.roll(u,l,axis=2)+np.roll(u,-l,axis=2)
        y.append(2*rt(t))
    for i in h:
        t=p-b
        for j,u in zip(h,hh):
            l=4*i*j
            t-=np.roll(u,l,axis=1)+np.roll(u,-l,axis=1)
        y.append(30*t)
    return y
def reduce(v):
    # Replace r by the full quadratic Gauss sum for 229 = 1 (mod 4).
    b=v[0].copy()
    for t in range(229):b+=np.roll(v[1],t*t,axis=0)
    b=b[:-1]-b[-1:]
    phi=np.array([1,-1,0,1,-1,1,0,-1,1],dtype=np.int64)
    for k in range(14,7,-1):
        b[:,k-8:k+1]-=b[:,k:k+1].copy()*phi
    assert not b[:,8:].any()
    return b[:,:8]
assert not reduce(rt(r)-229*one).any()
f0=[r-15*one,r+15*one]+[2*r]*112+[30*one]*114
y=apply(twist(apply(twist(f0,2)),1718))
check(y)
print("Checking (30r S)T^1718(30r S)T^2(30r S)e0 = (30r)^3 e_beta.")
for i,vec in enumerate(y):
    assert not reduce(vec-(27000*229*r if i==1 else 0)).any(),i
print("Verified on 228 labels x 1824 rational coordinates.")
assert 1718*2-1==3435 and (1718*4)%3435==2
print("Negative continued fraction [0,1718,2] gives -2/3435. The chain has determinant -2.")

"""Exact closed expression for the figure-eight value.
Compute at every root of the splitting polynomial modulo 55021^6.
All matrix operations use Python arbitrary precision integers.
Only the seven rational rows from the manuscript are read.
"""
import numpy as np
from itertools import permutations,product
import json
from pathlib import Path
from math import isqrt
from time import perf_counter
if not __debug__: raise RuntimeError("Require assertions")
p=55021
assert all(p%i for i in range(2,isqrt(p)+1))
power=6
P=p**power
def div(a): return pow(int(a),-1,P)
def lift(f,g,r=None):
    if r is None:r=next(i for i in range(p) if f(i)%p==0)
    assert f(r)%p==0
    n=1
    while n<power:
        r=(r-f(r)*div(g(r)))%P
        n*=2
    assert f(r)%P==0
    return r
def qroot(A,B):return lift(lambda z:z*z-A*z+B,lambda z:2*z-A)
def init(x,b):
    d=(6-4*x+4*b-3*x*x*b)%P
    u=(1+5*x+4*x*x+2*b+4*x*b+x*x*b)%P
    h=(3+x-3*x*x+b-2*x*b)%P
    w=(22+57*x+18*x*x+8*b+23*x*b+13*x*x*b)%P
    v=qroot(h,-w);y=qroot(v,d);z=qroot(u,d)
    s=qroot(0,-div(d));c=qroot(0,-(1+d*d)*div(d**3))
    m=[1,x,x*x%P]
    for gen in b,v,y,z:m+=[i*gen%P for i in m]
    rows=json.loads(Path(__file__).with_name("rows.json").read_text(encoding="utf-8-sig"))
    r=[-1,-1]+[sum(i*j for i,j in zip(m,r))*div(t)%P for t,r in rows]
    r+=r[2:8][::-1]
    B=np.full((15,15),-1,dtype=object);B[0,0]=d-2
    for i in range(1,15):
        for j in range(i+1,15):
            B[i,j]=r[j] if i==1 else B[i-1,j-1]*r[j]*div(r[i])%P
            B[j,i]=d*div(B[i,j])%P
    assert B[5,10]==z and B[3,6]==y
    return d,s,c,B*div(d-1)%P
S=range(15); C=range(16); I=15
def crossing(A,d,c):
    H=np.empty_like(A)
    for i,j in product(S,repeat=2):
        H[i,j]=sum(A[(i+k)%15,(j+k)%15]*A[i-k,j-k] for k in S)%P
    E=np.zeros((16,16,16,16),dtype=object)
    for a in C:E[a,I,a,a]=1
    for a,b,t in product(C,S,C):
        if I in (a,t):
            E[a,b,t,b]=(-div(d*d))%P if a==t else c
        else:
            m=(a+t)*8%15
            E[a,b,t,:15]=np.roll(H[(b-m)%15],m)
            if m==b:E[a,b,t,I]=1
    return E,H
def overlaps(A,d,s):
    U=np.zeros((16,16,16,16,16),dtype=object)
    row=np.add.outer(S,S)
    for a,b,c in product(S,repeat=3):
        k=(b-a-c)%15
        block=U[a,b,c]
        block[:15,:15]=A[(row-a-c)%15,k]
        if k==0:
            block[I,:]=s;block[:,I]=s;block[I,I]=div(d)
    for a,b in product(S,repeat=2):
        U[I,a,b,a,0]=U[a,I,b,a,b]=U[a,b,I,0,b]=1
    U[I,I,0,I,0]=U[0,I,I,0,I]=U[I,0,I,0,0]=1
    return U
def noninvertible(A,d,s,E,Ec,H):
    # Cache the two recouplings around a negative second crossing.
    # For all nonunit constituents γ=p-b-c and λ=a-b-p give
    # p-(a+c)/2=(γ-λ)/2.  Rotating q by (a+c)/2 removes the fourth
    # variable.  Only 225 reference products of size 16 remain.
    U=overlaps(A,d,s); V=overlaps(A.T,d,s)
    W=np.zeros((15,15,16,16),dtype=object)
    for g,l in product(S,repeat=2):
        f=(g-l)*8%15
        coeff=np.zeros(16,dtype=object)
        coeff[:15]=H[:,f]
        if f==0: coeff[I]=1
        W[g,l]=(V[0,g,0]*coeff[None,:])@U[0,l,0].T%P
    def sel(a,b,c,t):
        # matrix sum_q V[b,t,c;r,q] Ec[a,t,c,q] U[b,a,t;l,q]
        g=(t-b-c)%15;l=(a-b-t)%15
        m=(a+c)*8%15
        i=np.arange(16)[None,:]
        j=(m-b-c)[:,None];k=(m-b-t)[:,None]
        ir=(i+j)%15;il=(i+k)%15
        ir[:,15]=15;il[:,15]=15
        return W[g[:,None,None],l[:,None,None],ir[:,:,None],il[:,None,:]]
    def generic(a,b,c,t):
        return ((V[b,t,c]*Ec[a,t,c][:,None,:])@U[b,a,t].transpose(0,2,1))%P
    ans=0
    # Use the cache on the interior, sparsity of U on all boundary strata.
    a,b,c,t=np.indices((16,)*4).reshape(4,-1)
    outer=(a==I)|(b==I)|(c==I)|(t==I)
    for boundary in [False,True]:
        indices=np.flatnonzero(outer==boundary)
        for k in range(0,len(indices),512):
            ids=indices[k:k+512]
            i,j,h,f=(z[ids] for z in (a,b,c,t))
            if not boundary:
                m=sel(i,j,h,f); n=sel(j,i,f,h)
                if k%8192==0:
                    assert np.array_equal(m,generic(i,j,h,f))
                    assert np.array_equal(n,generic(j,i,f,h))
                ans+=int((m*n.transpose(0,2,1)*E[i,j,f][:,:,None]*E[j,i,h][:,None,:]).sum())
            else:
                # Each unit input puts three of the four U blocks on a single path.
                # Iterate only the existing entries.
                for a0,b0,c0,t0 in zip(i,j,h,f):
                    z=0
                    l1=V[b0,t0,c0];l2=U[b0,a0,t0];l3=V[a0,c0,t0];l4=U[a0,b0,c0]
                    blocks=[l1,l2,l3,l4]
                    fixed=[None]*4
                    ok=True
                    for it,idx in enumerate([(b0,t0,c0),(b0,a0,t0),(a0,c0,t0),(a0,b0,c0)]):
                        if I not in idx: continue
                        rows,cols=np.nonzero(blocks[it])
                        if not len(rows):ok=False;break
                        assert len(rows)==1
                        for spot,val in zip([(0,1),(2,1),(2,3),(0,3)][it],(rows[0],cols[0])):
                            if fixed[spot] is not None and fixed[spot]!=val:ok=False;break
                            fixed[spot]=val
                        if not ok:break
                    if not ok:continue
                    r,q,l,w=fixed
                    assert None not in fixed
                    ans+=l1[r,q]*l2[l,q]*l3[l,w]*l4[r,w]*E[a0,b0,t0,r]*Ec[a0,t0,c0,q]*E[b0,a0,c0,l]*Ec[b0,c0,t0,w]
            ans%=P
    return ans
def invertible(E,Ec):
    def valid(i,j,k,h):
        z=[l for l in (i,j,k) if l!=I]
        if len(z)==3:return True
        if len(z)==2:return (z[0]-z[1])%15==h
        return len(z)==0 and h==0
    a,b,c,t=np.indices((16,16,16,16)).reshape(4,-1)
    val=0
    for j in S:
        ok=np.array([valid(i,k,h,j) for i,k,h in product(C,repeat=3)]).reshape([16]*3)
        inds=ok[a,b,c]&ok[b,t,c]&ok[b,a,t]&ok[a,c,t]
        i,k,h,p1=[q[inds] for q in (a,b,c,t)]
        r,l=np.where(h==I,I,(h+j)%15),np.where(p1==I,I,(p1+j)%15)
        q,w=np.where(k==I,I,(k-j)%15),np.where(i==I,I,(i-j)%15)
        val+=int((E[i,k,p1,r]*Ec[i,p1,h,q]*E[k,i,h,l]*Ec[k,h,p1,w]).sum())
    return val%P
def check(x,b):
    d,s,c,A=init(x,b)
    E,H=crossing(A,d,c)
    Ec,Hc=crossing(A.T,d,c)
    assert np.array_equal(Hc,H.T)
    a=invertible(E,Ec)
    t=noninvertible(A,d,s,E,Ec,H)
    result=(a+15*d*t)%P
    target=(13351+41220*x+18840*x*x+6240*b+22320*x*b+10185*x*x*b)%P
    print(x%p,b%p,"alpha",a,"X0",t,"f",result,"candidate",target,flush=True)
    assert result==target
if __name__=='__main__':
    t0=perf_counter()
    roots=[lift(lambda t:t**3-4*t-1,lambda t:3*t*t-4,i) for i in range(p) if (i**3-4*i-1)%p==0]
    assert len(roots)==3
    for x,b in permutations(roots,2):
        check(x,b)
        print("Elapsed",round(perf_counter()-t0,2),flush=True)
    print("Verified at all six reductions modulo",P)


"""Independent reduction of the beta-coloured figure-eight in six embeddings.
Input data: seven rows only.  Work in the right-associated basis, crossing
the left pair by a change of basis.  Take actual inverses by Gauss-Jordan.
Use a direct sum over invertible outputs (no hidden multiplicity factor).
"""
from pathlib import Path
from itertools import product,permutations
from math import isqrt
import json, numpy as np
if not __debug__: raise RuntimeError('Assertions required')
N=15
P=55021
assert all(P%p for p in range(2,isqrt(P)+1))
group=range(N); colors=range(16)
I=N  # unit constituent or grouped invertible channel
rows=json.loads(Path(__file__).with_name("rows.json").read_text(encoding="utf-8-sig"))
def inv(x):return pow(int(x),-1,P)
def matrix_inverse(B):
    n=len(B)
    eye=np.eye(n,dtype=np.int64)
    m=np.column_stack((B,eye))
    for k in range(n):
        i=next(i for i in range(k,n) if m[i,k])
        m[[k,i]]=m[[i,k]]
        m[k]=m[k]*inv(m[k,k])%P
        v=m[:,k].copy();v[k]=0
        m=(m-v[:,None]*m[k])%P
    t=m[:,n:]
    assert np.array_equal(B@t%P,eye) and np.array_equal(t@B%P,eye)
    return t
def reduce_HI(x,b):
    d=(6-4*x+4*b-3*x*x*b)%P
    u=(1+5*x+4*x*x+2*b+4*x*b+x*x*b)%P
    h=(3+x-3*x*x+b-2*x*b)%P
    w=(22+57*x+18*x*x+8*b+23*x*b+13*x*x*b)%P
    # choose roots independently, including the larger root for each auxiliary square root
    root=lambda n:max(j for j in range(P) if (j*j-n)%P==0)
    quad=lambda a,c:max(j for j in range(P) if ((j-a)*j+c)%P==0)
    v=quad(h,-w)
    y=quad(v,d)
    z=quad(u,d)
    m=[1,x,x*x%P]
    for t in b,v,y,z:m+=[l*t%P for l in m]
    row=[-1,-1]+[inv(t)*sum(i*j for i,j in zip(m,c))%P for t,c in rows]
    row+=[row[i] for i in range(7,1,-1)]
    B=np.full((N,N),-1,dtype=np.int64)
    B[0,0]=d-2
    for g in range(1,N):
        for j in range(g+1,N):
            r=row[j] if g==1 else int(B[g-1,j-1])*row[j]*inv(row[g])%P
            B[g,j]=r;B[j,g]=d*inv(r)%P
    assert B[3,6]==y and B[5,10]==z and (B[5,10]+B[10,5])%P==u
    A=B*inv(d-1)%P
    H=np.empty_like(A)
    for k in group:
        diag=[int(A[i,(i+k)%N]) for i in group]
        # Direct cyclic convolution, slot a+b=2i.
        line=[0]*N
        for i,j in product(group,repeat=2):line[(i+j)*8%N]+=diag[i]*diag[j]
        for i in group:H[i,(i+k)%N]=line[i]%P
    return d,root(inv(d)),root((1+d*d)*inv(d**3)),A,H
def recouple(d,s,A,j):
    # From right-associated basis to left, and back.
    F=np.zeros((16,16,16,16,16),dtype=np.int64)
    G=np.zeros_like(F)
    for p,q in product(group,repeat=2):
        n=16 if q==0 else 15
        M=np.full((n,n),s,dtype=np.int64)
        M[:15,:15]=A[(np.add.outer(group,group)-p)%15,q]
        if n==16:M[-1,-1]=inv(d)
        rev=matrix_inverse(M)
        assert np.array_equal(rev[:N,:N],A[q,(np.add.outer(group,group)-p)%15])
        for a in group:
            c=(p-a)%N;b=(p+q-j)%N
            F[a,b,c,:n,:n]=M;G[a,b,c,:n,:n]=rev
    # A missing factor means an actual tensor unit.
    for a,b,c in product(colors,repeat=3):
        if I not in (a,b,c):continue
        if (a,b,c).count(I)==3:continue
        if (a,b,c).count(I)==2 and j not in (a,b,c):continue
        r=j if c==I else a if b==I else b
        q=j if a==I else c if b==I else b
        if a==b==I:r=I
        if b==c==I:q=I
        F[a,b,c,r,q]=G[a,b,c,q,r]=1
    return F,G
def exchange(d,c,H):
    # E[a,b,p,r]: (a,b) -> (b,p) at fixed channel r.
    # W[b,p,a,r]: (b,p) -> (a,b) at fixed channel r.
    E=np.zeros((16,16,16,16),dtype=np.int64)
    W=np.zeros_like(E)
    for a in colors:E[a,I,a,a]=W[I,a,a,a]=1
    for b in group:
        # Invertible output alpha_{a-b}.
        for a in group:E[a,b,(2*b-a)%N,I]=W[b,(2*b-a)%N,a,I]=1
        for r in group:
            n=16 if b==r else 15
            M=np.full((n,n),c,dtype=np.int64)
            k=(8*np.add.outer(group,group))%N
            M[:N,:N]=H[(b-k)%N,(r-k)%N]
            if b==r:M[I,I]=-inv(d*d)%P
            E[:n,b,:n,r]=M
            W[b,:n,:n,r]=matrix_inverse(M)
            assert np.array_equal(W[b,:15,:15,r],H[(r-k)%N,(b-k)%N])
    return E,W
def evaluate(x,b,j):
    d,s,c,A,H=reduce_HI(x,b)
    F,G=recouple(d,s,A,j)
    E,W=exchange(d,c,H)
    # Enumerate colour paths (a,b,h)->(b,t,h)->(b,a,t)->(a,h,t)->(a,b,h).
    # In right association, W is diagonal in the internal channel.
    # M carries w to q in the first positive crossing. L carries q to w in the second.
    tr=0
    b0,h0,t0=np.indices((16,16,16)).reshape(3,-1)
    for a in colors:
        q0=(G[b0,t0,h0]*E[a,b0,t0][:,None,:])%P
        m=(q0@F[a,b0,h0])%P
        q1=(G[a,h0,t0]*E[b0,a,h0][:,None,:])%P
        l=(q1@F[b0,a,t0])%P
        m=m*W[t0,h0,a][:,:,None]%P
        l=l*W[h0,t0,b0][:,:,None]%P
        tr+=int((m*l.transpose(0,2,1)%P).sum())
    # Total alpha_k. There is a single fusion path or none. Enumerate valid
    # triples by the number of X-constituents and compute q on the right.
    def path(a,b,t,k):
        xs=[i for i in (a,b,t) if i!=I]
        if len(xs)==0:return k==0
        if len(xs)==1:return False
        if len(xs)==2:return (xs[0]-xs[1]-k)%N==0
        return True
    a,b0,h,t=np.indices((16,16,16,16)).reshape(4,-1)
    alg=np.zeros((N,16,16,16),dtype=bool)
    for k,i,g,l in product(group,colors,colors,colors):alg[k,i,g,l]=path(i,g,l,k)
    vals=[]
    for k in group:
        ok=alg[k,a,b0,h]&alg[k,b0,t,h]&alg[k,b0,a,t]&alg[k,a,h,t]
        a1,b1,h1,t1=(r[ok] for r in (a,b0,h,t))
        r=np.where(h1==I,I,(h1+k)%N);z=np.where(t1==I,I,(t1+k)%N)
        q=np.where(b1==I,I,(b1-k)%N);w=np.where(a1==I,I,(a1-k)%N)
        a2=E[a1,b1,t1,r]*E[b1,a1,h1,z]%P
        b2=W[t1,h1,a1,q]*W[h1,t1,b1,w]%P
        vals.append(int((a2*b2%P).sum())%P)
    assert int(F.any(-1).sum())==51528 and int(alg.sum())==51301
    assert (N*d*51528+51301-d**6)%P==0
    result=(tr*N*d+sum(vals))%P
    tv=result*inv(15*(1+d*d))%P
    print("x,b,d =",x,b,d,"channel X_"+str(j),tr%P,"sum alpha",sum(vals)%P,"knot",result,"TV",tv,flush=True)
    assert result==(13351+41220*x+18840*x*x+6240*b+22320*x*b+10185*x*x*b)%P
    return result,tv
if __name__=="__main__":
    root=[i for i in range(P) if (i**3-4*i-1)%P==0]
    assert len(root)==3
    # Verify different representatives of the equivalent X_j trace summands.
    findings=[evaluate(x,b,j) for (x,b),j in zip(permutations(root,2),[1,2,3,7,10,14])]
    assert len({x for x,y in findings})==len({y for x,y in findings})==6
    print("All six residues are distinct in each normalization.")


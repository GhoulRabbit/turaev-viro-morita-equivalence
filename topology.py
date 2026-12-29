"""Finite checks of surgery matrices, the torus word and the two tables.
Use Python >= 3.10 with NumPy. All matrix entries are Python integers.
These tests do not certify the topological existence or reconstruction proofs.
"""
from pathlib import Path
from itertools import product, permutations
from random import Random
from collections import Counter
import json, re
import numpy as np
if not __debug__: raise RuntimeError("Use Python with assertions enabled")
root=Path(__file__).resolve().parent
rows=json.loads((root/'rows.json').read_text(encoding='utf-8-sig'))
appendix=(root/'paper.tex').read_text(encoding='utf-8-sig').split(r'\appendix')[1]
blocks=re.findall(r'j=(\d+),\\quad m_(\d+)=(\d+).*?\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}',appendix,re.S)
assert len(blocks)==len(rows)==7
for i,(pair,block) in enumerate(zip(rows,blocks),2):
    j,k,m,t=block
    assert int(j)==int(k)==i
    assert [int(m),list(map(int,re.findall(r'-?\d+',t)))]==pair
print("All 7 denominators and 336 integer entries in the source appendix match rows.json.")
R=Random(190503)
def anymat(n,m):
    return np.array([R.randint(-5,5) for i in range(n*m)],dtype=object).reshape(n,m)
def sym(n):
    A=anymat(n,n)
    return A+A.T-np.diag(np.diag(A))
def eye(n):return np.eye(n,dtype=object)
def z(n,m):return np.zeros((n,m),dtype=object)
def same(x,y):return np.array_equal(x,y)
def det(M):
    # Exact Bareiss elimination
    M=M.copy()
    s=prev=1
    for k in range(len(M)-1):
        if M[k,k]==0:
            j=next((j for j in range(k+1,len(M)) if M[j,k]!=0),None)
            if j is None:return 0
            M[[k,j]]=M[[j,k]]
            s*=-1
        A=M[k,k]*M[k+1:,k+1:]-M[k+1:,k:k+1]@M[k:k+1,k+1:]
        assert np.all(A%prev==0)
        M[k+1:,k+1:]=A//prev
        prev=M[k,k]
    return s*M[-1,-1] if len(M) else 1
def test(m,b,e,mode):
    # B may have radical. U=BZ is required integrally, including for singular B.
    B=sym(m)
    if mode==1 and m:
        B[0]=B[:,0]=0
    if mode==2:B=z(m,m)
    Q=np.block([[B,e*eye(m)],[e*eye(m),z(m,m)]])
    assert det(Q)==(-e*e)**m
    assert same(Q@np.block([[z(m,m),e*eye(m)],[e*eye(m),-B]]),e*e*eye(2*m))
    n=b-1
    H=np.ones((b,1),dtype=object)
    V=np.block([[eye(n),-H[:n]]])
    Z=anymat(m,b)
    U=B@Z
    v=Z@H
    w=anymat(n,1)
    P=sym(b)
    P+=np.diag((U.T@v+V.T@w-P@H).ravel())
    eps=[1,-1]*(b//2)
    R.shuffle(eps)
    D=e*np.diag(np.array(eps,dtype=object))
    X=np.block([[B,z(m,n),U,z(m,b)],
                [z(n,m),z(n,n),V,z(n,b)],
                [U.T,V.T,P,eye(b)],
                [z(b,m),z(b,n),eye(b),D]])
    # Perform the change of generators and eliminate the paired summands.
    A=eye(len(X))
    A[:m,m+n:m+2*n]=-Z[:,:n]
    A[:m,m+2*n]=-v[:,0]
    A[m:m+n,m+2*n]=-w[:,0]
    A[m+n:m+2*n,m+2*n]=1
    A[m:m+n,m+2*n+1:m+2*n+1+n]=-eye(n)
    assert abs(det(A))==1
    Y=A.T@X@A
    t=m+2*n
    assert same(Y[:m,:m],B) and not Y[:m,m:].any()
    assert same(Y[m:m+n,m+n:t],eye(n)) and not Y[m:m+n,m:m+n].any()
    assert not Y[:t,t:].any()
    W=np.block([[z(1,1),H.T],[H,D]])
    assert same(Y[t:,t:],W)
    # Eliminate the two unit pivots in W independently. The remaining matrix
    # divided by e has rank b-2, a primitive kernel and a unit (b-2)-minor.
    S=W[np.ix_([0,b],[0,b])]
    Si=np.array([[-e*eps[-1],1],[1,0]],dtype=object)
    assert same(Si@S,eye(2))
    E=W[1:b,:][:,[0,b]]
    C=W[1:b,1:b]-E@Si@E.T
    assert not (C%e).any()
    C//=e
    assert not (C@np.array(eps[:-1],dtype=object)).any()
    assert abs(det(C[:-1,:-1]))==1
    h=7+mode
    g=e*h+(e-1)*(b//2-1)
    assert 2-2*g-b==e*(2-2*h-b)
    assert (g+b//2-1)%e==0
grid=list(product([0,1,2,4],[2,4,6,10],[1,2,3,4,15,3435],range(3)))
for a in grid:test(*a)
print(len(grid),"integral congruences and residual cokernel checks, including singular surgery matrices.")
# Odd prime cyclic metric group, theta_i=u^(a*i*i). Use exact coefficient
# arrays modulo 1+u+...+u^(p-1), where p is prime.
def reduce_counts(A,p):
    v=[A[j] for j in range(p)]
    return tuple(x-v[-1] for x in v[:-1])
count=0
for p in (3,5,7,11,13):
    for a in range(1,p):
        for i,j in product(range(p),repeat=2):
            # T Q T Q* T = G Q, Q=sqrt(p) S, G=sqrt(p) xi.
            left=Counter((a*(i*i+j*j+k*k+2*(i-j)*k))%p for k in range(p))
            right=Counter((a*(k*k+2*i*j))%p for k in range(p))
            assert left==right
            # In the square, Q^2=p C. Thus (T S T S^-1 T)^2=xi^2 C.
            q2=Counter(2*a*(i+j)*k%p for k in range(p))
            assert reduce_counts(q2,p)==reduce_counts(Counter({0:p*int((i+j)%p==0)}),p)
            count+=1
print(count,"exact matrix entries for the torus identity at five odd primes.")
# Independent verification of the archived lifted congruences, reading only
# the printed intermediate traces. This check does not rerun largeprime.py.
p=55021
P=p**6
def lift(r):
    for _ in range(3):
        r=(r-(r**3-4*r-1)*pow(3*r*r-4,-1,P))%P
    assert (r**3-4*r-1)%P==0
    return r
seen=set()
for line in (root/"largeprime.log").read_text(encoding='utf-8-sig').splitlines():
    if ' alpha ' not in line:continue
    a,b,L,T,f,c=map(int,re.findall(r'\b\d+\b',line))
    x,y=lift(a),lift(b)
    assert a!=b and x%p==a and y%p==b
    d=(6-4*x+4*y-3*x*x*y)%P
    assert (d*d-15*d-1)%P==0
    assert (L+15*d*T)%P==f==c==(13351+41220*x+18840*x*x+6240*y+22320*x*y+10185*x*x*y)%P
    assert (f-1-15*(453+12*x-88*x*x-(13+156*x+80*x*x)*pow(d,-1,P)))%P==0
    seen.add((a,b))
assert seen==set(permutations([15043,18723,21255],2))
print("All six archived trace pairs give the announced formula modulo 55021^6.")


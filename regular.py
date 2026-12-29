"""Independent exact order-15 test. Requires numpy. Reads only the seven rows.
Build regular representations by companion blocks, reconstruct B recursively,
then check GSY (E1),(E2),(E3),(C) over Z in the regular representation.
The companion blocks do not use an assumption that the total ring is a field.
"""
import numpy as np
import json, hashlib
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import lcm
if not __debug__: raise ValueError('run with assertions enabled')
def eye(n): return np.eye(n,dtype=object)
def eq(a,b): return np.all(a==b)
def div(a,b):
    assert eq(a%b,0), (b,max(abs(a%b)))
    return a//b
def extend(A,B): # generator t with t^2=A+Bt
    E=eye(len(A))
    return np.block([[0*E,A],[E,B]])
def dup(A,n=2): return np.kron(eye(n),A)
X0=np.array([[0,0,1],[1,0,4],[0,1,0]],dtype=object)
B0=extend(4*eye(3)-X0@X0,-X0)
X=dup(X0); H=eye(6)
assert eq(X@B0,B0@X) and eq(B0@B0@B0,4*B0+H)
assert eq(X@X+X@B0+B0@B0,4*H)
d=6*H-4*X+4*B0-3*X@X@B0
u=H+5*X+4*X@X+2*B0+4*X@B0+X@X@B0
assert eq(d@d,15*d+H)
assert eq((2*X+B0)@(X+2*B0)@(B0-X),2*d-15*H)
assert eq((229*u),-193*H+41*d+(1193*H-98*d)@X+(788*H-44*d)@X@X)
assert eq(u@u@u+(d-25*H)@u@u+(3*d-18*H)@u+68*H-6*d,0)
A=22*H+57*X+18*X@X+8*B0+23*X@B0+13*X@X@B0
C=3*H+X-3*X@X+B0-2*X@B0
V=extend(A,C)
Y=extend(-dup(d),V)
Z=extend(-dup(d,4),dup(u,4))
I=eye(48)
X,B,D,U,alpha,chi=[dup(a,8) for a in [X,B0,d,u,A,C]]
V=dup(V,4); Y=dup(Y)
assert eq(V@V,alpha+chi@V) and eq(Y@(V-Y),D) and eq(Z@(U-Z),D)
assert all(eq(a@b,b@a) for a,b in product((X,B,V,Y,Z), repeat=2))
def basis(v=V,y=Y,z=Z):
    t=[I,X,X@X]
    for m in (B,v,y,z): t=t+[a@m for a in t]
    return t
base=basis()
T=np.array(base,dtype=object).reshape((48,48*48))
assert eq(np.array([a[:,0] for a in base]),I)
def substitution(v,y,z):
    return np.array([a[:,0] for a in basis(v,y,z)],dtype=object).T.copy()
bar=substitution(V,V-Y,U-Z)
assert eq(bar@bar,I)
def reg(t):return (t@T).reshape((48,48))
rows=Path(__file__).with_name("rows.json").read_bytes()
print("rows SHA256",hashlib.sha256(rows).hexdigest(),flush=True)
r=json.loads(rows.decode("utf-8-sig"))
L=lcm(*(a for a,_ in r))
one=I[:,0]
p=[-L*one,-L*one]+[np.array(b,dtype=object)*(L//a) for a,b in r]
p += p[2:8][::-1]
N=range(15)
M=[[(-L)*one for j in N] for i in N]
M[0][0]=L*(D-2*I)[:,0]
M[1]=p
dinv=D-15*I
P=[reg(a) for a in p]
invP=[dinv@reg(bar@a) for a in p]
for i in range(2,15):
    assert eq(invP[i]@P[i],L*L*I)
    for j in range(i+1,15):
        # B_ij = B_{i-1,j-1} B_{1j}/B_{1i}; B has already been scaled by L.
        M[i][j]=div(invP[i]@(P[j]@M[i-1][j-1]),L*L)
for i,j in product(N,repeat=2):
    if i>j:M[i][j]=bar@M[j][i]
    if i>0 and i<j:assert eq(reg(M[i][j])@(bar@M[i][j]),L**2*D[:,0])
assert eq(M[5][10]+M[10][5],L*U[:,0]) and eq(M[5][10],L*Z[:,0])
assert eq(M[3][6]+M[6][3],L*V[:,0]) and eq(M[3][6],L*Y[:,0])
for k in (1,2,4,7,8,11,13,14):
    s,t,w=M[3*k%15][6*k%15],M[6*k%15][3*k%15],M[5*k%15][10*k%15]
    vn,yn,zn=reg(div(s+t,L)),reg(s),reg(div(w,L))
    assert eq(vn@vn,alpha+chi@vn) and eq(yn@(L*vn-yn),L**2*D) and eq(zn@(U-zn),D)
    f=substitution(vn,yn,zn); f[:,0:12]*=L; f[:,24:36]*=L
    if k==2: assert eq(vn,chi-V) and eq(zn,U-Z)
    if k==4: assert eq(vn,V) and eq(yn,L*(V-Y)) and eq(zn,Z)
    if k==11: assert eq(yn,L*Y) and eq(zn,U-Z)
    for i,j in product(N,repeat=2):assert eq(f@M[i][j],L*M[i*k%15][j*k%15])
print("All 8 units tested at 225 entries each. Marked Y,V,Z,U recovered.",flush=True)
# S already scales A, not B. All entries and products below use Python integers.
S=15*L
Q=[[tuple((D-14*I)@M[i][j]) for j in N] for i in N]
assert eq((D-I)@(D-14*I),15*I)
vals=list(dict.fromkeys(a for r in Q for a in r))
ids={v:i for i,v in enumerate(vals)}
Q=[[ids[t] for t in r] for r in Q]
data=[np.array(v,dtype=object) for v in vals]
mat=[reg(a) for a in data]
assert len(data)==40 and S==3413250
for i,j in product(N,repeat=2): assert Q[i][j]==Q[-j][i-j]==Q[j-i][-i]
assert eq(sum(data[Q[r][0]] for r in N),-S*dinv[:,0])
pair=[[a@b for b in data] for a in mat]
for h,k in product(N,repeat=2):
    target=(int(h==0)*one-int(k==0)*dinv[:,0])*S**2
    assert eq(sum(pair[Q[(h+r)%15][k]][Q[k][r]] for r in N),target)
print("GSY (E1), (E2), (E3) all passed. Scale for A =",S,flush=True)
@lru_cache(None)
def tri(a,b,c):return mat[a]@pair[b][c]
cube=S**3*dinv[:,0]
count=0
for g,h,k,l in product(N,repeat=4):
    target=pair[Q[(g+l)%15][k]][Q[(h+k)%15][l]]*S
    if g==h==0:target-=cube
    total=sum(tri(*sorted([Q[m][(g+h)%15],Q[g][(k+m)%15],Q[h][(l+m)%15]])) for m in N)
    assert eq(total,target),(g,h,k,l)
    count+=1
print("All",count,"GSY (C) equations pass in 48 integer coordinates.",tri.cache_info(),flush=True)


# Faddeev--LeVerrier check for all 38 distinct regular entries.
for v in set(tuple(M[i][j]) for i in range(15) for j in range(15) if i*j and i!=j):
    A=reg(np.array(v,dtype=object))
    W=I.copy()
    cs=[1]
    for k in range(1,49):
        W=A@W
        c,rem=divmod(-sum(W[j,j] for j in range(48)),k)
        assert not rem and c%(L**k)==0
        W+=c*I
        cs.append(c//L**k)
    assert eq(W,0) and abs(cs[-1])==1
    assert sum(abs(cs[k])*256**(48-k) for k in range(1,49))<256**48
print("All 38 characteristic polynomials integral, unit constant and strict root bound 256.")

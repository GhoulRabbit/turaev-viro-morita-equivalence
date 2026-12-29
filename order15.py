"""Exact certificate for the order-fifteen example, Python 3.10+.
No external packages, floating point or numerical input are used.
Run next to the accompanying rows.json (coefficients from the appendix).
"""
from functools import cache
from itertools import product
from math import gcd, lcm
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError("Run without -O to enable exact assertions.")

# The exponents are ordered x,b,v,y,z, with x varying fastest.
powers = [p[::-1] for p in product(range(2), range(2), range(2), range(2), range(3))]
index = {a:i for i,a in enumerate(powers)}
n = len(powers)
def pad(a): return tuple(a)+(0,)*(n-len(a))
one = pad([1])
d = pad([6,-4,0,4,0,-3])
u = pad([1,5,4,2,4,1])
vv = pad([22,57,18,8,23,13,3,1,-3,1,-2,0])
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def times(a,x): return tuple(a*b for b in x)
def sub(x,y): return add(x,times(-1,y))
def mono(i): return pad([0]*i+[1])
v,y,z = mono(6),mono(12),mono(24)
relations = [pad([1,4]),pad([4,0,-1,0,-1]),vv,sub(mono(18),d),
             add(times(-1,d),pad([0]*24+list(u[:6])))]
degrees=(3,2,2,2,2)
@cache
def normal(a):
    if a in index: return ((index[a],1),)
    j=max(i for i in range(5) if a[i]>=degrees[i])
    b=list(a); b[j]-=degrees[j]; out=[0]*n
    for i,t in enumerate(relations[j]):
        if not t:continue
        c=tuple(h+k for h,k in zip(b,powers[i]))
        for l,w in normal(c): out[l]+=t*w
    return tuple((l,w) for l,w in enumerate(out) if w)
# Multiply using a short convolution, then reduce its at most 405 monomials.
exps=list(product(range(5),range(3),range(3),range(3),range(3)))
pos={a:i for i,a in enumerate(exps)}
table=[[pos[tuple(h+k for h,k in zip(a,b))] for b in powers] for a in powers]
reds=[normal(a) for a in exps]
def mul(x,y):
    co=[0]*len(exps); ids=[(i,t) for i,t in enumerate(y) if t]
    for row,h in zip(table,x):
        if h:
            for i,t in ids:co[row[i]]+=h*t
    out=[0]*n
    for row,h in zip(reds,co):
        if h:
            for i,t in row:out[i]+=h*t
    return tuple(out)
def powr(x,k):
    a=one
    for _ in range(k):a=mul(a,x)
    return a

# Reduced fractions with a common positive denominator for all 48 entries.
class Value:
    def __init__(self,co,den=1):
        assert len(co)==n and den>0
        g=gcd(den,*co)
        self.c=tuple(a//g for a in co)
        self.e=den//g
    def __mul__(self,b):return Value(mul(self.c,b.c),self.e*b.e)
    def __add__(self,b):return Value(add(times(b.e,self.c),times(self.e,b.c)),self.e*b.e)
    def __neg__(self):return Value(times(-1,self.c),self.e)
    def __sub__(self,b):return self+-b
    def __eq__(self,b):return self.e==b.e and self.c==b.c
    def scaled(self,e):
        assert e%self.e==0
        return times(e//self.e,self.c)

O,D,U,V,Y,Z=map(Value,(one,d,u,v,y,z))
assert D*(D-Value(times(15,one)))==O
assert add(add(powr(u,3),mul(sub(d,times(25,one)),powr(u,2))),
           add(mul(sub(times(3,d),times(18,one)),u),sub(times(68,one),times(6,d))))==pad([])
assert V*V==Value(vv) and Y*(V-Y)==D and Z*(U-Z)==D
coeff=json.loads(Path(__file__).with_name("rows.json").read_text(encoding="utf-8-sig"))
assert len(coeff)==7 and all(len(row)==48 for e,row in coeff)
row=[-O,-O]+[Value(row,e) for e,row in coeff]
row.extend(reversed(row[2:8]))
assert len(row)==15
N=range(15)
# In the tower evaluation, reverse the two final quadratic generators.
# This substitution is complex conjugation at every positive embedding.
def substitute(a,V1,Y1,Z1):
    upper=[O,V1,Y1,V1*Y1,Z1,V1*Z1,Y1*Z1,V1*Y1*Z1]
    result=Value(pad([]))
    for j,b in enumerate(upper):
        result=result+Value(pad(a.c[6*j:6*j+6]),a.e)*b
    return result
def star(a):return substitute(a,V,V-Y,U-Z)
op=[star(a) for a in row]
assert all(row[i]*op[i]==D for i in range(2,15))
# No division by a possible zero divisor is required.
di=D-Value(times(15,one))
def accum(r):
    out=[O,O]
    for a in r[2:]:out.append(out[-1]*a)
    return out
Q=accum(row); iq=accum([a*di for a in op])
assert all(a*b==O for a,b in zip(Q,iq))
B=[[-O]*15 for _ in N]
B[0][0]=D-O-O
for i in range(1,15):
    for j in range(i+1,15):
        B[i][j]=Q[j]*iq[i]*iq[j-i]
        B[j][i]=D*iq[j]*Q[i]*Q[j-i]
assert B[1]==row
assert B[3][6]==Y and B[6][3]==V-Y and B[5][10]==Z and B[10][5]==U-Z
assert all(star(B[i][j])==B[j][i] for i,j in product(N,repeat=2))
print("Tower, cyclic normal form, Hermitian identities and distinguished entries verified.")

# The two units 2,11 generate (Z/15)^*. Their substitutions act on
# the entire matrix and cover all eight choices above each positive d,u.
for k in [2,11]:
    T=lambda i,j:B[k*i%15][k*j%15]
    a,b,c=T(3,6)+T(6,3),T(3,6),T(5,10)
    h=Value(pad(vv[6:12]))
    assert a==(h-V if k==2 else V)
    assert c==U-Z and (k!=11 or b==Y)
    assert a*a==Value(pad(vv[:6]))+h*a and b*(a-b)==D
    assert all(substitute(B[i][j],a,b,c)==T(i,j) for i,j in product(N,repeat=2))
assert B[12][9]==V-Y
print("Both relabeling identities verified on the 225 entries.")

# Clear one common denominator and check the symmetry and cubic equations.
A=[[a*Value(sub(d,times(14,one)),15) for a in r] for r in B]
assert (D-O)*Value(sub(d,times(14,one)),15)==O
scale=lcm(*(a.e for r in A for a in r))
values=sorted({a.scaled(scale) for r in A for a in r})
ids={a:i for i,a in enumerate(values)}
Q=[[ids[a.scaled(scale)] for a in r] for r in A]
for i,j in product(N,repeat=2):
    assert Q[i][j]==Q[-j][i-j]==Q[j-i][-i]
@cache
def two(i,j):return mul(values[i],values[j])
@cache
def three(i,j,k):return mul(two(i,j),values[k])
@cache
def rhs(i,j,correct):
    r=times(scale,two(i,j))
    return sub(r,times(scale**3,di.c)) if correct else r
total=0
for g,h,k,l in product(N,repeat=4):
    ab=(g+h)%15
    left=[three(*sorted((Q[m][ab],Q[g][(m+k)%15],Q[h][(m+l)%15]))) for m in N]
    right=rhs(Q[(g+l)%15][k],Q[(h+k)%15][l],g==h==0)
    assert tuple(map(sum,zip(*left)))==right,(g,h,k,l)
    total+=1
print("Distinct matrix entries:",len(values),"  Common denominator:",scale)
print("Cubic equations checked:",total,"  Coordinates checked per equation:",n)
print("All exact checks passed.")

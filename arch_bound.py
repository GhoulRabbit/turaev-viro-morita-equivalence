"""Archimedean norm bound by outward-rounded intervals on the negative branch."""
from math import isqrt
from itertools import permutations
from pathlib import Path
import json
M=10**55
class B:
    def __init__(self,x,y=None):
        if type(x)==B:self.a,self.b=x.a,x.b
        elif y is None:self.a=self.b=x*M
        else:self.a,self.b=x,y
        assert self.a<=self.b
    def __neg__(self):return B(-self.b,-self.a)
    def __add__(self,v):
        u=B(v);return B(self.a+u.a,self.b+u.b)
    __radd__=__add__
    def __sub__(self,v):return self+-B(v)
    def __rsub__(self,v):return B(v)+-self
    def __mul__(self,v):
        u=B(v)
        c=[x*y for x in (self.a,self.b) for y in (u.a,u.b)]
        return B(min(c)//M,-(-max(c)//M))
    __rmul__=__mul__
    def inv(self):
        assert self.a*self.b>0
        return B(M*M//self.b,-(-M*M//self.a))
    def __truediv__(self,w):return self*B(w).inv()
    def sqrt(self):
        assert self.a>0
        return B(isqrt(M*self.a),1+isqrt(M*self.b))
    def bound(self):return max(abs(self.a),abs(self.b))
def f(i):return i**3-4*i*M*M-M**3
def root(k):
    a=k*M;b=(k+1)*M
    assert f(a)*f(b)<0
    while b-a>1:
        t=(a+b)//2
        if f(a)*f(t)<0:b=t
        else:a=t
    return B(a,b)
X=[root(i) for i in (-2,-1,2)]
assert all(x.bound()<3*M for x in X)
rows=json.loads(Path(__file__).with_name('rows.json').read_text(encoding='utf-8-sig'))
hits=0
for x,e in permutations(X,2):
    d=6-4*x+4*e-3*x*x*e
    if d.a>0:continue
    hits+=1
    assert d.b<0 and d.bound()*15<M and d.inv().bound()<16*M
    u=1+5*x+4*x*x+2*e+4*x*e+x*x*e
    w=22+57*x+18*x*x+8*e+23*x*e+13*x*x*e
    h=3+x-3*x*x+e-2*x*e
    v=(h+(h*h+4*w).sqrt())/2
    y=(v+(v*v-4*d).sqrt())/2
    z=(u+(u*u-4*d).sqrt())/2
    m=[B(1),x,x*x]
    for t in e,v,y,z:m.extend([a*t for a in m])
    row=[B(-1),B(-1)]+[sum(a*b for a,b in zip(m,c))/den for den,c in rows]
    row+=row[2:8][::-1]
    mat=[[B(-1) for i in range(15)]for j in range(15)]
    mat[0][0]=d-2
    for i in range(1,15):
        for j in range(i+1,15):
            mat[i][j]=row[j] if i==1 else mat[i-1][j-1]*row[j]/row[i]
            mat[j][i]=d/mat[i][j]
    bound=max((t/(d-1)).bound() for r in mat for t in r)
    assert bound<25*M
    print("Negative embedding",hits,"max |A| < ",(bound*100//M+1)/100)
assert hits==3
assert 13351+41220*3+18840*9+6240*3+22320*9+10185*27<10**6
assert 16**6+10**6<2*10**7
assert (15*16**4+16**8)*10**16*25**4+10**6<10**32
u=15**36*(2*10**7)**3*(10**32)**3
assert u<55021**36
print("Norm bound:",u,"<",55021**36)

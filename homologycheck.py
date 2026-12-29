"""Independent exact, small-case cross-check. No external packages."""
def smith(A):
    a=[r[:] for r in A]; m=len(a); n=len(a[0])
    for k in range(min(m,n)):
        sels=[(abs(a[i][j]),i,j) for i in range(k,m) for j in range(k,n) if a[i][j]]
        if not sels:break
        _,i,j=min(sels)
        a[k],a[i]=a[i],a[k]
        for row in a:row[k],row[j]=row[j],row[k]
        while True:
            if a[k][k]<0: a[k]=[-v for v in a[k]]
            p=a[k][k]
            for i in range(k+1,m):
                if a[i][k]:
                    q=a[i][k]//p
                    a[i]=[x-q*y for x,y in zip(a[i],a[k])]
                    if a[i][k]: a[i],a[k]=a[k],a[i]
                    break
            else:
                for j in range(k+1,n):
                    if a[k][j]:
                        q=a[k][j]//p
                        for row in a:row[j]-=q*row[k]
                        if a[k][j]:
                            for row in a:row[k],row[j]=row[j],row[k]
                        break
                else:
                    row=next((i for i in range(k+1,m) if any(a[i][j]%p for j in range(k+1,n))),None)
                    if row is None:break
                    a[k]=[x+y for x,y in zip(a[k],a[row])]
    assert all(not v for i,r in enumerate(a) for j,v in enumerate(r) if i!=j)
    d=[abs(a[i][i]) for i in range(m)]
    assert all((v==0 or (u and v%u==0)) for u,v in zip(d,d[1:]))
    return [u for u in d if u!=1]
def test(B,b,e):
    m=len(B);n=m+3*b-1;r=m+b-1
    a=[[0]*n for _ in range(n)]
    def pair(i,j,w):a[i][j]=a[j][i]=w
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    for i in range(m):
        for j in range(m):pair(i,j,B[i][j])
    Z=[[((i*5-j*3+2*i*j)%7)-3 for j in range(b)] for i in range(m)]
    z=[sum(row) for row in Z]; w=[3-i*i for i in range(b-1)]
    for j in range(b):
        for i in range(m):pair(i,r+j,dot(B[i],[v[j] for v in Z]))
        for i in range(b-1):pair(m+i,r+j,-1 if j==b-1 else int(i==j))
        pair(r+j,r+b+j,1)
        pair(r+b+j,r+b+j,(-1)**j*e)
        for i in range(j):pair(r+i,r+j,(i*j+7*i-j)%11-5)
    for j in range(b):
        pair(r+j,r+j,dot(a[r+j][:r],z+w)-sum(a[r+j][r:r+b]))
    out=smith(a)
    direct=[row+[0]*(b-1) for row in B]+[[0]*(m+i)+[e]+[0]*(b-2-i) for i in range(b-2)]+[[0]*(m+b-1)]
    assert out==smith(direct),(B,b,e,out,smith(direct))
def main():
    mats=[[[0]],[[6]],[[2,-4,3],[-4,8,-6],[3,-6,2]],[[3,2,1],[2,-4,2],[1,2,7]]]
    n=0
    for e in (1,2,3,4,6,3435):
        for B in mats:
            for b in (2,4,6,8):
                test(B,b,e);n+=1
        for g in range(e*11+(e-1)**2,e*11+(e-1)**2+e):
            s=1+(-g)%e
            h,r=divmod(g-(e-1)*(s-1),e)
            assert not r and h>=11 and 1<=s<=e and (s==1)==(g%e==0)
            assert (2-2*g-2*s)==e*(2-2*h-2*s)
    print(n,'Smith comparisons and',sum((1,2,3,4,6,3435)),'genus residues pass')
if __name__=='__main__':main()

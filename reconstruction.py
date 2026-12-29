"""Independent small tests for signs, Witt obstruction, and a paired multiplicity-two channel."""
import numpy as np
from itertools import permutations, product
from collections import Counter

def same(x,y): return bool(np.all(np.asarray(x)==np.asarray(y)))

def root_sum(exponents,axis=-1):
    # Gaussian integers with exact machine representation (small integers only)
    return np.array([1,1j,-1,-1j])[exponents%4].sum(axis=axis)

def metric_group_tests(r):
    n=2**r
    bits=(np.arange(n)[:,None]>>np.arange(r)[None,:])%2
    plus=np.bitwise_xor.outer(np.arange(n),np.arange(n))
    parity=(bits@bits.T)%2
    tri=list(zip(*np.triu_indices(r,1)))
    h,j=np.triu_indices(n,1)
    pairs=np.array(list(product(range(4),range(4),range(2))),np.int64)
    x,y=np.indices((n,n)).reshape(2,-1)
    count=Counter()
    for diag,upper in product(product(range(4),repeat=r),product(range(2),repeat=len(tri))):
        # q takes values in Z/4, interpreted as powers of i.
        q=bits@np.array(diag)
        for (i,k),u in zip(tri,upper): q+=2*u*bits[:,i]*bits[:,k]
        q%=4
        m=(q[plus]-q[:,None]-q[None,:])%4
        assert same(m%2,0)
        if len(np.unique(m,axis=0))!=n: continue
        assert same(m[np.arange(n),np.arange(n)],2*q%4)
        count['forms']+=1
        # All ribbon structures on this fixed braided pointed category.
        th=(q[None,:]+2*parity)%4
        charges=root_sum(th)
        assert same((charges*np.conj(charges)).real,n)
        # m_1,m_2 modulo 4, linking number modulo 2.
        kirby=root_sum(pairs[None,:,0:1]*th[:,None,x]+pairs[None,:,1:2]*th[:,None,y]+pairs[None,:,2:3]*m[x,y][None,None,:])
        for a in range(n):
            eps=parity[a]
            g=int(np.flatnonzero((m==2*eps).all(axis=1))[0])
            assert same(m[g],2*eps)
            qg=int(q[g])
            count['self_'+str(qg)]+=1
            # Parity change of the braiding. Verify the four signs independently.
            change=(q+2*eps)%4
            assert same((change[plus]-change[None,:]-change[:,None])%4,m)
            assert same(qg%2,eps[g])
            # h in toric code uses coordinate bits (charge,flux).
            centralizer=[]
            for k,h0 in product(range(n),range(4)):
                a0,b0=h0%2,h0//2
                if same((m[k]+2*(a0+b0)*eps)%4,0):
                    centralizer.append((k,h0,(int(q[k])+2*a0*b0)%4))
            assert sorted(centralizer)==sorted([(0,0,0),(0,3,2),(g,1,qg),(g,2,qg)])
            assert (any(t==0 for _,_,t in centralizer[1:]))==(qg==0)
            # The assigned linear permutation for the simple-current equivalence.
            if qg%2==0:
                p=np.arange(n)^(eps*g)
                assert same(p[p],np.arange(n))
                assert same(p[plus],plus[np.ix_(p,p)])
                assert same(q[p],change if qg==0 else q)
            for j0 in range(n):
                j1=j0^a
                count['twist_pairs']+=1
                assert charges[j0]==[1,1j,-1,-1j][int(th[j0,g])]*charges[j1]
                assert same(charges[j0]==charges[j1],th[j0,g]==0)
                assert same(np.all(kirby[j0]==kirby[j1]),charges[j0]==charges[j1])
                count['surgery_comparisons']+=len(pairs)
                if charges[j0]==charges[j1]:
                    assert qg%2==0 and same(th[j0,p],th[j1])
                    count['same_charge']+=1
    print(f'F2^{r}',dict(count))
    return count

def coupon_test():
    # Purely electric simple V in Z(Vec_A4), with multiplicity two in V tensor V.
    # In SO(3), A4 is the determinant-one diagonal sign changes times cyclic permutations.
    groups=[]
    for a,b,c in product([-1,1],repeat=3):
        if a*b*c!=1: continue
        for k in range(3):
            groups.append(np.diag([a,b,c])@np.roll(np.eye(3,dtype=np.int64),k,0))
    assert len(groups)==12
    assert sum(int(np.trace(g))**2 for g in groups)==12
    assert sum(int(np.trace(g))**3 for g in groups)==24
    raw=np.zeros((3,3,3,2),np.int64)
    for i,j,k in permutations(range(3)):
        raw[i,j,k]=[1,1 if (i+1)%3==j else -1]
    U=raw.reshape(27,2)
    assert same(U.T@U,6*np.eye(2))
    gram=sum(np.kron(g,np.kron(g,g)) for g in groups)
    assert same(gram@gram,12*gram) and np.trace(gram)==24
    assert same(2*U@U.T,gram)
    H=np.array([[1,1j],[2,1+2j]])
    J=np.array([[1+2j,-1j],[-2,1]])
    assert same(H@J,np.eye(2)) and not same(H.conj().T,J)
    left=U@H
    right=J@U.T/2
    assert same(right@left,3*np.eye(2))
    assert same(4*(left@right),gram)
    assert not same(4*(left@left.conj().T/2),gram)
    # The bending/unbending identity on trivalent maps, including all cross terms.
    for i,j in product(range(2),repeat=2):
        p=right[i].reshape(9,3).T
        b=left[:,j].reshape(9,3)
        assert same(p@b,int(i==j)*np.eye(3))
    # Kirby color on a pure electric tensor has each group degree 12 times.
    assert same(12*gram,144*(left@right)/3)
    print('A4 multiplicity-two channel: 27 by 27 projector, factor 3/144, and all pairs correct. Adjoint substitution fails as expected.')

def test_sign_cases():
    # The pointed construction qg=1, -1, i, -i means exponents 0,2,1,3 mod 4.
    t=Counter()
    for r in [1,2,3]: t+=metric_group_tests(r)
    assert all(t['self_'+str(i)]>0 for i in range(4))
    print('Aggregated exact checks:',dict(t))

if __name__=='__main__':
    coupon_test()
    test_sign_cases()
    print('Passed.')


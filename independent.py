"""Independent subset recursion plus a correlated four-state clock-link estimator."""
from functools import lru_cache
import numpy as np


def timegroups(n):
    k=n//4
    s=n*(n-1)//2
    ss=n*(n-1)*(2*n-1)//6
    if n%4 or s%4 or ss%4:
        return ()
    @lru_cache(None)
    def masks(end,count,total,square):
        if count==0:
            return (0,) if total==0 and square==0 else ()
        if count>end or total<0 or square<0:
            return ()
        j=end-1
        return masks(j,count,total,square)+tuple(q | (1<<j) for q in
                                    masks(j,count-1,total-j,square-j*j))
    return masks(n,k,s//4,ss//4)


def count_covers(n):
    groups=timegroups(n)
    @lru_cache(None)
    def f(left):
        if not left: return 1
        first=left & -left
        return sum(f(left^g) for g in groups if g&first and (g&left)==g)
    return f((1<<n)-1)


def design(seq,win):
    n=len(seq)
    t=(np.arange(n)+.5)/n-.5
    basis=np.stack((np.ones(n),t,t*t+win*win/12),axis=1)
    signs=np.array([[1,(-1)**(v//2),(-1)**(v%2),(-1)**((v//2)+(v%2))] for v in seq])
    return np.einsum('ip,ik->ipk',signs,basis).reshape(n,12)


def estimator(x,cov):
    c=np.zeros(12);c[0]=1.
    z=np.linalg.solve(cov,x)
    return z@np.linalg.solve(x.T@z,c)


if __name__=='__main__':
    counts=[count_covers(n) for n in range(4,25,4)]
    assert counts==[0,0,0,0,0,1]
    print('independent dynamic program, unlabelled covers at 4..24 slots:',counts)
    seq=list(map(int,'012323130201013120232301'))
    n=len(seq);X=design(seq,1/n)
    rng=np.random.default_rng(411)
    coef=rng.normal(size=12);mean=X@coef
    red=.55**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
    for missing in ([],[1,8],[6,12,17]):
        ok=np.ones(n,dtype=bool);ok[missing]=False
        xx=X[ok];vv=red[np.ix_(ok,ok)]
        w=estimator(xx,vv)
        assert abs(w@mean[ok]-coef[0])<3e-13
        assert np.allclose(w@xx,[1.]+[0.]*11,atol=2e-13)
        print(f'{sum(ok)} slots, correlated unit-noise standard uncertainty {np.sqrt(w@vv@w):.6f}')
    w=estimator(X,np.eye(n))
    print(f'24 finite exposures, white-noise midpoint multiplier {np.linalg.norm(w):.8f}')
    # A complete observation vector is identical when an epoch is moved into the unreversed bias.
    true_epoch=3.0;fixed_delay=1.5
    assert np.allclose(mean+true_epoch+fixed_delay,mean+(true_epoch+1)+(fixed_delay-1),rtol=0,atol=2e-15)
    # Every second difference and hence any ordinary time deviation ignores a constant clock offset.
    phase=np.arange(128,dtype=float)**2
    assert np.array_equal(np.diff(phase,n=2),np.diff(phase+15,n=2))
    print('common bias gauge and constant-offset invisibility verified')

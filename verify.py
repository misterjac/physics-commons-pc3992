"""Exact reversal designs, midpoint weights and a worked external calibration budget."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, sqrt


def schedule(m,s,r):
    for j in range(2**m):
        a=(-1)**(bin((j&s)).count("1"))
        b=(-1)**(bin((j&r)).count("1"))
        yield (j,a,b)


def solve(A,b):
    rows=[list(v)+[w] for v,w in zip(A,b)]
    for i in range(len(b)):
        k=next(k for k in range(i,len(b)) if rows[k][i])
        rows[i],rows[k]=rows[k],rows[i]
        scale=rows[i][i]
        rows[i]=[x/scale for x in rows[i]]
        for k,r in enumerate(rows):
            if k!=i:
                f=r[i]
                rows[k]=[v-f*u for v,u in zip(r,rows[i])]
    return [r[-1] for r in rows]


def weights(slots, nslots, exposure=F(0)):
    # Times measured in units of one design window, centred on its midpoint.
    ts=[F(2*j+1-nslots,2*nslots) for j,a,b in slots]
    moments=[[F(1),t,t*t+exposure**2/12] for t in ts]
    ws=[F(0)]*len(ts)
    for s,r in product((-1,1),repeat=2):
        ii=[i for i,(_,a,b) in enumerate(slots) if (s,r)==(a,b)]
        gram=[[sum(moments[i][k]*moments[i][l] for i in ii) for l in range(3)] for k in range(3)]
        coeff=solve(gram,[F(1,4),F(0),F(0)])
        for i in ii:
            ws[i]=sum(v*moments[i][k] for k,v in enumerate(coeff))
    return ts,ws


def equal_partitions(n):
    total=sum(range(n))
    square=sum(i*i for i in range(n))
    if n%4 or total%4 or square%4:
        return [],[]
    choices=[s for s in combinations(range(n),n//4)
             if sum(s)==total//4 and sum(i*i for i in s)==square//4]
    def cover(left):
        if not left:
            yield []
            return
        for group in choices:
            if min(left) in group and left.issuperset(group):
                for rest in cover(left.difference(group)):
                    yield [group]+rest
    return choices,list(cover(set(range(n))))


def best_switching(n,partitions):
    best=None
    for partition in partitions:
        for encoded in permutations(range(4)):
            seq=tuple(next(encoded[i] for i,v in enumerate(partition) if j in v) for j in range(n))
            cost=sum(bin(a^b).count("1") for a,b in zip(seq,seq[1:]+seq[:1]))
            if best is None or (cost,seq)<best:
                best=(cost,seq)
    return best


if __name__=='__main__':
    for d in range(6):
        n=d+1;m=ceil(3*n/2)
        u=n//2
        # Columns (10),(01),(11) have balanced counts.
        a,b,c=u,n-u,n-u
        s=(1<<a)-1 | (((1<<c)-1)<<(a+b))
        r=(((1<<b)-1)<<a) | (((1<<c)-1)<<(a+b))
        assert a+b+c==m and min(bin(s).count("1"),bin(r).count("1"),bin((s^r)).count("1"))>=n
        seq=list(schedule(m,s,r))
        for k in range(d+1):
            for col in (1,2,3):
                assert sum(j**k*(A if col==1 else B if col==2 else A*B) for j,A,B in seq)==0
        print(f'drift degree {d}: shortest Walsh schedule {2**m} slots')
    for n in range(4,25,4):
        choices,partitions=equal_partitions(n)
        print(f'{n} slots: {len(choices)} feasible time groups, {len(partitions)} unlabelled partitions')
        assert bool(partitions)==(n==24)
        if n==16: print('  all candidate groups:',choices)
    cost,sequence=best_switching(24,partitions)
    slots24=[(j,(-1)**(v//2),(-1)**(v%2)) for j,v in enumerate(sequence)]
    ts24,w24=weights(slots24,24)
    assert all(sum(v*t**k*a**p*b**q for v,t,(_,a,b) in zip(w24,ts24,slots24))==(k==p==q==0)
               for k in range(3) for p,q in product((0,1),repeat=2))
    print('24-slot optimal cyclic switching:',cost,''.join(map(str,sequence)))
    print(f'24-slot midpoint noise multiplier {sqrt(float(sum(v*v for v in w24))):.8f}')
    print(f'24-slot cubic remainder prefactor {float(sum(abs(v*t**3) for v,t in zip(w24,ts24))/6):.8f}')
    exposure=F(1,24)
    ts24,ww=weights(slots24,24,exposure)
    def avg_abs_cube(t):
        hi,lo=t+exposure/2,t-exposure/2
        return (hi*abs(hi)**3-lo*abs(lo)**3)/(4*exposure)
    print(f'24 full exposures: midpoint noise multiplier {sqrt(float(sum(v*v for v in ww))):.8f}')
    print(f'24 full exposures: cubic remainder prefactor {float(sum(abs(v)*avg_abs_cube(t) for v,t in zip(ww,ts24))/6):.8f}')
    slots=list(schedule(5,19,28))
    ts,w=weights(slots,32)
    for k in range(3):
        for p,q in product((0,1),repeat=2):
            assert sum(v*t**k*a**p*b**q for v,t,(_,a,b) in zip(w,ts,slots)) == (k==p==q==0)
    print(f'independent per-slot noise multiplier, 32 slots: {sqrt(float(sum(v*v for v in w))):.8f}')
    print(f'centred cubic Taylor remainder prefactor: {float(sum(abs(v*t**3) for v,t in zip(w,ts))/6):.8f}')
    for omitted in (0,7,30):
        reduced=[x for x in slots if x[0]!=omitted]
        _,wr=weights(reduced,32)
        assert sum(wr)==1
    print('three single-slot dropouts refitted exactly')
    c=299792458.;Omega=7.292115e-5
    area=.12e-15*c*c/(2*Omega)
    potential=.15e-15*c*c/1e4
    print(f'.12 fs loop Sagnac allowance: {area:.1f} m², mean width on 113 km {area/113000:.3f} m')
    print(f'.15 fs over 10000 s: geopotential {potential:.6f} m²/s², height {potential/9.81*1000:.3f} mm')
    # Reference-plane uncertainties 0.20 fs each with correlation +0.30; differential sign.
    varsys=2*.20**2*(1-.30)+sum(u*u for u in (.23,.12,.15,.16))
    total=sqrt(varsys+.35**2)
    print(f'illustrative residual systematic standard uncertainty {sqrt(varsys):.5f} fs')
    print(f'combined standard uncertainty {total:.5f} fs; with deterministic remainder .06 fs, 2u+.06={2*total+.06:.5f} fs')

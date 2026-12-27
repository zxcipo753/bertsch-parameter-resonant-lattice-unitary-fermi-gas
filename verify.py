#!/usr/bin/env python3
"""Exact CPU checks for the local note. Standard library, no input or network."""
from fractions import Fraction as F
from itertools import product, combinations
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions on")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def twisted():
    # Up momenta (pi/2 or 3pi/2, 0 or pi, 0 or pi), down momenta their negatives.
    grid = list(product(range(2), repeat=3))
    q = [(F(1, 2), F(y), F(z)) for _, y, z in grid]
    V = len(q)
    v = [4*dot(x, x) for x in q]
    for t in [F(0), F(1, 16), F(1, 8)]:
        e = [4*sum(x) + t*w for x, w in zip(q, v)]
        psi = [1/(2*u) for u in e]
        I = sum(psi)/V
        Ip = -sum(w/(2*u**2) for w, u in zip(v, e))/V
        Ipp = sum(w**2/u**3 for w, u in zip(v, e))/V
        g, gp, gpp = 1/I, -Ip/I**2, 2*Ip**2/I**3-Ipp/I**2
        nu = [g*p/V for p in psi]
        r = [w/u for w, u in zip(v, e)]
        assert sum(nu) == 1 and gp == g*dot(nu, r)
        assert gpp == -2*g*(dot(nu, [a*a for a in r])-dot(nu, r)**2) < 0
        A = [[2*e[i]*(i==j)-g/V for j in range(V)] for i in range(V)]
        Ap = [[2*v[i]*(i==j)-gp/V for j in range(V)] for i in range(V)]
        assert all(dot(row, psi) == 0 for row in A)
        assert dot(psi, [dot(row, psi) for row in Ap]) == 0
        assert any(dot(row, psi) != 0 for row in Ap)
        nulls = []
        for mask in range(1, 1 << V):
            x = [p if mask >> j & 1 else F(0) for j, p in enumerate(psi)]
            y = dot(x, [dot(row, x) for row in A])
            assert y == sum(x)*(1-g*sum(x)/V) >= 0
            if not y:
                nulls.append(mask)
        assert nulls == [255]
        print(f"twist t={t}: g={g}, g'={gp}, g''={gpp}, null={nulls} of 255")
    # Full antiperiodic twist has a flat dispersion on this tiny grid.
    assert all(6 + 3*t == 4*sum(F(1,2)+t*F(1,4) for _ in range(3))
               for t in [F(0), F(1,16), F(1,8)])


def overlaps():
    # All momentum Slaters on Z_2^3 with 1,2 particles of each species.
    grid = range(8)
    e = [4*bin(k).count('1') for k in grid]
    for u, d in [(1,1), (2,1), (2,2)]:
        for U in combinations(grid, u):
            for W in combinations(grid, d):
                # Diagonal trace summed over pair center of mass P.
                bill = sum((e[k]+e[P^k])*(k in U)*((P^k) in W)
                           for P in grid for k in grid)
                assert bill == d*sum(e[k] for k in U)+u*sum(e[k] for k in W)
                if U == W == (0, 1):
                    assert bill == 16 and 2*sum(e[k] for k in U) == 8
    print("pair multiplicities checked on 1+1, 2+1 and 2+2 Slaters")


def lower_constant():
    xlo, xhi = F(62317,100000), F(62318,100000)
    def bounds(x):
        k=50
        partial = sum(x**(2*i+1)/(2*i+1) for i in range(k))
        lo = 1/(3*(1-x*x))-1 + x*partial
        hi = lo + x**(2*k+2)/((2*k+1)*(1-x*x))
        return lo,hi
    assert bounds(xlo)[1] < 0 < bounds(xhi)[0]
    assert xlo**10 > F(2067,10000)**3 and xhi**10 < F(2068,10000)**3
    print("floor relaxation: 0.62317 < root < 0.62318, 0.2067 < ratio < 0.2068")


# Integer outward rounding in units 1/D. All intervals below are closed.
D = 10**12


def root2(x, y):
    # sqrt((x/D)^2+(y/D)^2), in scaled units, rounded down
    return isqrt(x*x + y*y)


def radial(dlo, dhi):
    # d arguments in 1/D units. The two pieces use r in [0,1] and 1/r in [0,1].
    # On the tail divide out r^2 in W first, then rationalize both differences.
    n = 40000
    gap_lo = gap_hi = j_lo = j_hi = 0
    for i in range(n):
        u = i*i*D//(n*n)
        v = ((i+1)**2*D+n*n-1)//(n*n)
        # W = hypot(1-u,d), Y = hypot(1-u,d*u)
        w = root2(D-v, dlo)
        W = 1+root2(D-u, dhi)
        y = root2(D-v, dlo*u//D)
        Y = 1+root2(D-u, (dhi*v+D-1)//D)
        assert min(w,y)>0
        # gap integrand: 1-u/W + (-2+(1+d^2)u)/(Y*(1+Y)).
        a = -2*D**3 + (D**2+dlo**2)*u
        b = -2*D**3 + (D**2+dhi**2)*v
        lowden, highden = y*(D+y), Y*(D+Y)
        gap_lo += D - (v*D+ w-1)//w + a//(lowden if a<0 else highden)
        gap_hi += D - (u*D)//W - ((-b)//(highden if b<0 else lowden))
        # number integrand: u*(1+(1-u)/W)/2 + d^2/(2Y(Y+1-u))
        j_lo += u*(W+D-v)//(2*W) + dlo*dlo*D//(2*Y*(Y+D-u))
        j_hi += -((-v*(w+D-u))//(2*w))-((-dhi*dhi*D)//(2*y*(y+D-v)))
    return tuple(F(z,D*n) for z in (gap_lo,gap_hi,j_lo,j_hi))


def upper_constant():
    dl,du=11620*D//10000,11624*D//10000
    assert radial(dl,dl)[1]<0 and radial(du,du)[0]>0
    _,_,j0,j1=radial(dl,du)
    assert 0<j0<j1
    # 6*pi^2 J=3*j where j is the radial integral
    assert (3*j0)**2*F(591,1000)**3>1
    assert (3*j1)**2*F(590,1000)**3<1
    print("BCS gap: 1.1620 < d < 1.1624, 0.590 < ratio < 0.591")


def remove(mask,i):
    assert mask>>i & 1
    return mask ^ (1<<i), (-1)**bin(mask & ((1<<i)-1)).count("1")


def bits(mask):
    return [i for i in range(mask.bit_length()) if mask>>i & 1]


def pair_gram(basis,V):
    # Momentum group Z_2^k, two anticommuting species in up-then-down order.
    rows={}
    for j,(u,d) in enumerate(basis):
        for i in bits(u):
            uu,si=remove(u,i)
            for k in bits(d):
                dd,sk=remove(d,k)
                row=rows.setdefault((i^k,uu,dd),{})
                row[j]=si*sk*(-1)**len(bits(uu))
    G=[[F(0) for _ in basis] for _ in basis]
    for row in rows.values():
        for i,x in row.items():
            for j,y in row.items():
                G[i][j]+=F(x*y,V)
    return G


def positive(M):
    # Exact semidefinite LDL by successive Schur complements.
    for i in range(len(M)):
        assert M[i][i]>=0
        if M[i][i]==0:
            assert not any(M[i][i:])
            continue
        for j in range(i+1,len(M)):
            c=M[j][i]/M[i][i]
            if c:
                for k in range(i+1,len(M)):
                    M[j][k]-=c*M[i][k]


def pauli():
    V=4
    groups=[[x for x in range(1<<V) if len(bits(x))==k] for k in range(V+1)]
    for U,W in product(groups, repeat=2):
        basis=list(product(U,W))
        G=pair_gram(basis,V)
        for f in ([F(1)]*V, [F(1,17),F(2),F(11,3),F(9)]):
            z=sum(1/x for x in f)/(2*V)
            K=[z*sum(f[i] for x in pair for i in bits(x)) for pair in basis]
            positive([[K[i]*(i==j)-y for j,y in enumerate(row)]
                      for i,row in enumerate(G)])
    print("Pauli bill: 25 spin sectors x 2 weights on four orbitals, exact PSD")


def prod(xs):
    ans=F(1)
    for a in xs:
        ans*=a
    return ans


def projected():
    V=8
    t=[F(2*i+1,i+2) for i in range(V)]
    e=[F(bin(i).count('1')**2) for i in range(V)]
    for m in (1,2,3,7,8):
        sets=[x for x in range(1<<V) if len(bits(x))==m]
        coef=[prod(t[i] for i in bits(x)) for x in sets]
        norm=dot(coef,coef)
        G=pair_gram([(x,x) for x in sets],V)
        C=dot(coef,[dot(row,coef) for row in G])/norm
        T=2*sum(y*y*sum(e[i] for i in bits(x)) for x,y in zip(sets,coef))/norm
        c=F(m*(m-1),V)
        kin=F(0)
        for S in combinations(range(V),m-1):
            wt=prod(t[i]**2 for i in S)/norm
            c+=wt*sum(t[i] for i in range(V) if i not in S)**2/V
            kin+=2*wt*sum(e[i]*t[i]**2 for i in range(V) if i not in S)
        assert (C,T)==(c,kin)
    print("canonical formulas: direct CAR comparison at m=1,2,3,7,8 on eight orbitals")



def det(A):
    if not A:
        return F(1)
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]]) for j,x in enumerate(A[0]))


def exterior():
    # Direct checks of the exterior-power loss without computing square roots.
    # Y = wedge^m D.  N_x Y N_x <= D_xx * d(wedge^m)_D[P_x].
    V=4
    D0=[[F(int(i==j)*(i+2)+1) for j in range(V)] for i in range(V)]
    strict=0
    for m in range(1,V+1):
        basis=list(combinations(range(V),m))
        for x in range(V):
            def minor(I,J,add):
                return det([[D0[i][j]+add*(i==j==x) for j in J] for i in I])
            def loss(I,J):
                a=minor(I,J,0)
                return D0[x][x]*(minor(I,J,1)-a)-a*(x in I and x in J)
            L=[[loss(I,J) for J in basis] for I in basis]
            if m==1:
                assert not any(map(any,L))
            else:
                assert any(map(any,L))
                strict+=1
            positive(L)
    assert strict==12
    print("exterior inequality: 16 site/population checks, 12 nonzero losses")


def one_contact():
    # Grid unit b=1, positive auxiliary mass in the free resolvent, g arbitrary.
    V=8
    grid=range(V)
    e=[F(4*bin(i).count('1')) for i in grid]
    g=F(7)
    M=F(3,2)
    for P in grid:
        B=[M+2*t for t in e]
        K=[M+e[i]+e[P^i] for i in grid]
        d=1/g-sum(1/k for k in K)/V
        direct=1/g-sum(1/k for k in B)/V
        gap=sum((B[i]-B[P^i])**2/(2*B[i]*B[P^i]*(B[i]+B[P^i])) for i in grid)/V
        assert d==direct+gap and (gap==0)==(P==0)
        u=[F(2*i-3,i+1) for i in grid]
        trace=sum(u)/V
        q=sum(k*x*x for k,x in zip(K,u))/V-g*trace**2
        for f in [F(0),g*trace,F(-3,5)]:
            lhs=sum(k*(x-f/k)**2 for k,x in zip(K,u))/V+d*f*f
            assert lhs==q+(f-g*trace)**2/g
    print("one contact: 8 total momenta, 3 splits each, exact Schur identities")


def partition_check():
    # A rational finite version of the one-axis partition. Use the rational
    # quarter-circle parametrization. Verify agreement and the IMS sign.
    w=F(16)
    shifts=range(-16,17)
    sites=[-2,-1,0,1,2]
    def piece(X,z):
        n=len(X)
        b0=w/(1000*n)
        def ramp(s):
            return min(F(1),max(F(0),2-s))
        slots=[]
        for i,x in enumerate(X):
            d=F(min(abs(x-y) for j,y in enumerate(X) if i!=j))
            width=min(w/16,max(b0,d))
            y=x-z
            mask=1-ramp(d/b0)*ramp(abs(y)/b0)
            t=min(F(1),max(F(0),(1+y/width)/2))
            slots.append([mask*(1-t*t)/(1+t*t),mask*2*t/(1+t*t)])
        return [prod(v) for v in product(*slots)]
    vectors={}
    for x,y in product(sites,repeat=2):
        vec=[]
        for z in shifts:
            block=piece((x,y),z)
            if x==y:
                assert block[1]==block[2]==0
            vec.extend(block)
        vectors[x,y]=vec
    # Restrict IMS replay to collision configurations, all having equal norm.
    for x,y in product(sites,repeat=2):
        v,t=vectors[x,x],vectors[y,y]
        n2=dot(v,v)
        assert n2==dot(t,t)>0
        for hop in (F(-2),F(1,4)):
            assert hop*(dot(v,t)/n2-1)==-hop*sum((a-b)**2 for a,b in zip(v,t))/(2*n2)
    print("cut test: common labels at ties, signed partition identity (finite shifts)")


if __name__ == '__main__':
    twisted()
    overlaps()
    pauli()
    projected()
    lower_constant()
    upper_constant()
    exterior()
    one_contact()
    partition_check()

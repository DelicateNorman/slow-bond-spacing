"""Finite ring generator and exact current polynomials in r via modular matrix pencils."""
from itertools import combinations
from math import prod
from flint import fmpz, fmpz_poly as P,nmod_mat

def need(ok):
    if not ok:raise ValueError('failed exact check')

def data(n,d):
    nsites=2*n;U=set(range(nsites))
    # Reflection of the ring followed by exchanging particles and holes.
    def rep(S):
        p=frozenset((d+1-i)%nsites for i in U-S)
        return min(tuple(sorted(S)),tuple(sorted(p)))
    states=sorted({rep(frozenset(i)) for i in combinations(range(nsites),n)})
    index={s:i for i,s in enumerate(states)}
    A=[]
    for s in states:
        S=frozenset(s)
        A.append([(index[rep(S-{i}|{(i+1)%nsites})],int(i in (0,d)))
                   for i in s if (i+1)%nsites not in S])
    return A

def residues(A,p,num):
    N=len(A)
    M=nmod_mat(N,N,p)
    live=[i for i,row in enumerate(A) if any(y and i!=j for j,y in row)]
    L=nmod_mat(len(live),N,p)
    for i,row in enumerate(A):
        M[i,0]=sum(y for j,y in row) if num else 1
        for j,y in row:
            if i==j:continue
            if i:M[i,i]+=1
            if j:M[i,j]-=1
    for z,i in enumerate(live):
        for j,y in A[i]:
            if y and i!=j:
                if i:L[z,i]+=1
                if j:L[z,j]-=1
    c=int(M.det())
    need(c)
    # det(M+(r-1) E L) = c det(I+(r-1)L M^-1 E)
    E=nmod_mat(N,len(live),p)
    for j,i in enumerate(live):E[i,j]=1
    co=(L*M.solve(E)).charpoly().coeffs()
    return [int(v)*c*(-1)**i%p for i,v in enumerate(co[::-1])]

def polynomials(n,d):
    A=data(n,d)
    # At most 2 choices in the replaced column, with arbitrary outgoing choices
    # at each other vertex. Each tree of degree j contributes 2^j at r=2.
    N=len(A);B=N*2*prod(sum(1+y for j,y in row) for row in A)
    T=1; vals=[None,None];p=2**60
    while T<=B:
        p-=1+p%2
        while not fmpz(p).is_prime():p-=2
        for i in range(2):
            v=residues(A,p,i)
            x=vals[i] or [0]*len(v)
            inv=pow(T,-1,p)
            vals[i]=[a+T*((b-a)*inv%p) for a,b in zip(x,v,strict=True)]
        T*=p
    D,U=[P(v)(P([-1,1])) for v in vals]
    need(D(1)>0 and U(1)>0)
    need(all(x>=0 for x in D.coeffs()+U.coeffs()))
    return U,D

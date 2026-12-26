"""Full labelled chains, without the reflected-state reduction or determinant formula."""
from math import comb
from functools import cache
from fractions import Fraction as F
from itertools import product
from flint import nmod_mat
import json

def need(t):
    if not t:raise ArithmeticError('independent comparison failed')

@cache
def delay(i,j):
    if i*j==0:return F(i+j)
    return (1+delay(i-1,j)+delay(i,j-1))/2

def full(n,d,u,v):
    N=2*n
    states=[s for s in product('01',repeat=N) if s.count('1')==n]
    # Use the convention where the slow moves cross the cuts after sites d and 2n.
    states=[''.join(s) for s in states]
    idx={x:i for i,x in enumerate(states)}
    jumps={}
    counts=0
    for state in states:
        out=[]
        for i in range(N):
            j=(i+1)%N
            if state[i]+state[j]=='10':
                y=list(state);y[i],y[j]=y[j],y[i]
                out.append((i+1,''.join(y)))
        jumps[state]=out
    @cache
    def G(x):
        k=x[:d].count('1')
        fast=[y for i,y in jumps[x] if i not in (d,N)]
        b=sum(((d-k) if i==N else k) for i,y in jumps[x] if i in (d,N))
        if not fast:
            need(k in range(d+1) and b==d)
            return F(0)
        return (F(d-b,d+1)+sum(G(y) for y in fast))/len(fast)
    avg=F(0)
    for x in states:
        a,b=x[:d],x[d:]
        k=a.count('1')
        blocked=F(0)
        D=0
        for s,t,h in [(a,b,d-k),(b,a,k)]:
            D+=s[:s.count('0')].count('1')
            if h:
                blocked+=F(h,d+1)*delay(len(s)-len(s.lstrip('1')),len(t)-len(t.rstrip('0')))
        need(G(x)==blocked and G(x)<=6*D)
        if not D:
            avg+=sum(G(y) for i,y in jumps[x])/(d+1)
        counts+=1
    C=F((d-1)*(3*d+4),2*(d+1)**2)
    if n==d:C+=F(2*(d-1)*comb(2*d-2,d-1),(d+1)**2*4**(d-1))
    need(avg==C)
    # Three modular stationary solves, entirely independent of the determinant reconstruction.
    def evalpoly(co,r,p):
        y=0
        for z in reversed(co):y=(y*r+z)%p
        return y
    for a,b,p in [(1,2,1000000007),(1,1000,1000000009),(79,83,998244353)]:
        r=a*pow(b,-1,p)%p
        m=len(states)
        A=nmod_mat(m,m,p)
        z=nmod_mat(m,1,p)
        z[0,0]=1
        for x,j in idx.items():
            A[0,j]=1
            for i,y in jumps[x]:
                t=r if i in (d,N) else 1
                if idx[y]:A[idx[y],j]+=t
                if j:A[j,j]-=t
        sol=A.solve(z)
        J=r*sum(int(sol[j,0]) for x,j in idx.items() if x[-1]+x[0]=='10')%p
        den=evalpoly(v,r,p)
        need(den and (2*J*den-r*evalpoly(u,r,p))%p==0)
    return counts
if __name__=='__main__':
    total=0
    rows=json.load(open('current.json'))
    for n,d,u,v in rows:
        total+=full(n,d,u,v)
    print('fast recurrences',total,'full-chain modular comparisons',3*len(rows))

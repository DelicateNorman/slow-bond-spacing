"""Recompute all current polynomials and certify strict spacing differences."""
from pathlib import Path
import json,sys
from math import comb
from fractions import Fraction as Q
from pencil import need, P, polynomials

def load(path):
    return json.loads(Path(path).read_text())

def build():
    rec=[]
    for n in range(2,7):
        for d in range(1,n+1):
            U,D=polynomials(n,d)
            rec.append([n,d,list(map(int,U.coeffs())),list(map(int,D.coeffs()))])
    return rec

def decode(record,n,d):
    need(type(record) is list and len(record)==4)
    a,b,u,v=record
    need(type(a) is type(b) is int and (a,b)==(n,d))
    for z in (u,v):
        need(type(z) is list and z and all(type(y) is int and y>=0 for y in z) and z[-1]>0)
    return P(u),P(v)

def check_pairs(n,pairs):
    need(len(pairs)==n)
    for d,(u,v) in enumerate(pairs,1):
        # Homogeneous current and first two strong-slowing coefficients
        need((2*n-1)*u(1)==n*v(1))
        a,b=u.coeffs(),v.coeffs()
        i=next(j for j,y in enumerate(b) if y)
        need(i==d//2 and all(y==0 for y in a[:i]))
        a+=[0];b+=[0]
        need((d+1)*a[i]==2*d*b[i])
        C=Q((d-1)*(3*d+4),2*(d+1)**2)
        if d==n:C+=Q(2*(d-1)*comb(2*d-2,d-1),(d+1)**2*4**(d-1))
        need(Q(int(a[i]*b[i+1]-b[i]*a[i+1]),int(2*b[i]**2))==C)
    out=[]
    for j in range(1,n):
        a,b=pairs[j-1];c,d=pairs[j]
        Z=c*b-a*d
        if j<n-1:
            e,f=pairs[j+1]
            Z=Z*f-(e*d-c*f)*b
        # (1+x)^deg Z Z(1/(1+x)) computed by reversing then shifting
        W=P(Z.coeffs()[::-1])(P([1,1]))
        vals=W.coeffs()
        need(len(vals)>2 and vals[:2]==[0,0] and all(y>0 for y in vals[2:]))
        out.append(len(vals)-1)
    return out

def check(rows,verbose=True):
    need(type(rows) is list and len(rows)==20)
    i=0
    for n in range(2,7):
        pairs=[]
        for d in range(1,n+1):
            pair=decode(rows[i],n,d);i+=1
            need(pair==polynomials(n,d))
            pairs.append(pair)
        degrees=check_pairs(n,pairs)
        if verbose: print(2*n,'sites, transformed degrees',degrees,flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['--build']:
        print(json.dumps(build(),separators=(',',':')))
    else:
        check(load(sys.argv[1] if len(sys.argv)>1 else 'current.json'))

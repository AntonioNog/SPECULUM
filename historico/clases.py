"""Finite composition: QROM of unreduced products, reversible arithmetic reduction."""
from math import gcd,isqrt
from itertools import product
from e2 import compile_reducer
from qrom import lookup
from comun import simulate,planes
from composicion import bez,raw

def forms(D):
    for a in range(1,isqrt(-D//3)+1):
        for b in range(1-a,a+1):
            c,r=divmod(b*b-D,4*a)
            if not r and c>=a and (a!=c or b>=0) and gcd(a,b,c)==1:yield a,b,c

def triple(f,g):
    a,b,c=f;A,B,_=g
    h,i,j=bez(a,A)
    d,q,z=bez(h,(b+B)//2)
    assert raw(f,g,-23)==d
    l=(a//d)*(A//d)
    H=b+2*(a//d)*(q*i*((B-b)//2)-z*c)
    return l,H,(H*H+23)//(4*l)

def audit():
    R=[(1,1,6),(2,1,3),(2,-1,3)]
    assert set(forms(-23))==set(R)
    V=[triple(R[i%3],R[j%3]) for j in range(4) for i in range(4)]
    w=max(max(a,c) for a,b,c in V).bit_length()
    u,W,stream=compile_reducer(w)
    def pack(t):return sum((v%(1<<u))<<(u*i) for i,v in enumerate(t))
    table=list(map(pack,V))
    assert all(4*a*c-b*b==23 and abs(b)<1<<(u-1) for a,b,c in V)
    load=lookup(4,table,3*u)
    def wire(i):return i if i<4+3*u else i+W-3*u
    load=[tuple(map(wire,g)) for g in load]
    def seq():
        yield from load
        for gate in stream():yield tuple(v+4 for v in gate)
        yield from reversed(load)
    src=list(range(16))
    initial=planes(src,4)+[0]*(3*u)+[65535*(i%2) for i in range(3*u)]
    expected=planes([pack(R[((k%4)+(k//4))%3]) for k in src],3*u)
    stats=simulate(W+7,seq(),dict(enumerate(initial)),dict(enumerate(expected,4+3*u)),16)
    print('Cl(-23) addresses valid_pairs w wires X CX CCX depth')
    print(16,9,w,*stats)
    for N in (15,21,143,1147,3599,10403,11021,16637,36041):
        fs=list(forms(-4*N))
        amb=[(a,b,c) for a,b,c in fs if b==0 or a==b or a==c]
        div=set()
        for a,b,c in amb:
            z=a if b==0 else a-b//2 if a==c else a//2
            assert N%z==0
            if 1<z<N:div.add(tuple(sorted((z,N//z))))
        assert len(div)==1 and len(amb)==(2 if N%4==3 else 4)
        print(N,len(fs),len(amb),*div.pop())
if __name__=='__main__':audit()

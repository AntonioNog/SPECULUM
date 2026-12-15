"""Gate-level reference, Python 3.10+. Little endian. No external dependencies."""
from math import gcd
from collections import Counter
from itertools import product
import sys
def build(w,triple):
    # inputs (M,x) or (a1,a2,abs(s)). Targets (inv,valid,gcd) or (d,A1,A2,S).
    k=3 if triple else 2
    size=4*w if triple else 2*w+1
    Z=k*w+size
    U=Z+1
    top=U+1
    gates=[(U,)]
    def bit(*terms):
        nonlocal top
        dst=top;top+=1
        for t in terms:
            if isinstance(t,int):gates.append((t,dst))
            else:
                a,b=t
                gates.append((a,dst) if a==b else (a,b,dst))
        return dst
    def NOT(a):return bit(U,a)
    def AND(a,b):return bit((a,b))
    def nz(A):
        c=Z
        for a in A:c=bit(a,c,(c,a))
        return c
    def mux(q,A,B):
        assert len(A)==len(B)
        return [bit(b,(q,bit(a,b))) for a,b in zip(A,B)]
    def add(A,B,sub=False):
        assert len(A)==len(B)
        c=U if sub else Z
        R=[]
        for a,b in zip(A,B):
            if sub:b=NOT(b)
            t=bit(a,b);R.append(bit(t,c));c=bit((a,b),(c,t))
        return R
    n=w+2
    def const(a,m=n):return [U if a>>i&1 else Z for i in range(m)]
    def shr(A):return A[1:]+[A[-1]]
    def divide(A,B):
        # unsigned, B nonzero, quotient truncated to w bits
        R=const(0);Q=[]
        for a in reversed(A):
            R=[a]+R[:-1];D=add(R,B,True)
            Q.append(NOT(D[-1]));R=mux(D[-1],R,D)
        return Q[::-1][:w]
    def core(F,G,inverse=False):
        flags=[]
        for _ in range(w):
            q=AND(NOT(F[0]),NOT(G[0]));flags.append(q)
            F,G=mux(q,shr(F),F),mux(q,shr(G),G)
        swap=NOT(F[0]);P=mux(swap,G,F);Y=mux(swap,F,G)
        f,g=P,Y
        T=(49*w+(80 if w<46 else 57))//17
        h=(T+1).bit_length()+1
        D=const(1,h)
        one=[P[0]]+const(0,n-1)
        def reduce_once(A):
            B=add(A,P,True)
            return mux(B[-1],A,B)
        if inverse:v,r=const(0),reduce_once(one)
        for _ in range(T):
            c=AND(g[0],AND(nz(D[:-1]),NOT(D[-1])))
            D=add(const(1,h),mux(c,add(const(0,h),D,True),D))
            if inverse:
                dif=add(r,v,True)
                R=mux(c,add(dif,mux(dif[-1],P,const(0))),
                      reduce_once(add(r,mux(g[0],v,const(0)))))
                v,r=mux(c,r,v),shr(add(R,mux(R[0],P,const(0))))
            f,g=mux(c,g,f),shr(mux(c,add(g,f,True),add(g,mux(g[0],f,const(0)))))
        d=mux(f[-1],add(const(0),f,True),f)
        for q in flags:d=mux(q,[Z]+d[:-1],d)
        if not inverse:return d
        ok=AND(d[0],NOT(nz(d[1:]+g)))
        z=mux(AND(f[-1],nz(v)),add(P,v,True),v)
        # swapped branch y = M - (M*z-1)/x, special x=1
        mul=const(0,2*n)
        for i,b in enumerate(z[:w]):
            mul=add(mul,mux(b,([Z]*i+Y+const(0,2*n))[:2*n],const(0,2*n)))
        Q=divide(add(mul,const(1,2*n),True),P)+[Z,Z]
        y=mux(nz(P[1:]),add(Y,Q,True),const(1))
        return mux(ok,mux(swap,y,z),const(0))[:w]+[ok]+d[:w]
    A=[list(range(i*w,(i+1)*w))+[Z,Z] for i in range(k)]
    if triple:
        d=core(core(A[0],A[1]),A[2])
        out=d[:w]+sum((divide(a,d) for a in A),[])
    else:out=core(*A,True)
    assert len(out)==size
    return top,gates+[(a,k*w+i) for i,a in enumerate(out)]+gates[::-1]
def audit(w,triple):
    N,G=build(w,triple)
    rng=range(1,1<<w)
    cases=list(product(rng,rng,range(1<<w))) if triple else [(m,x) for m in rng for x in range(m) if m>1]
    def binary(x,n=w):return [(x>>i)&1 for i in range(n)]
    def target(a,b,*rest):
        d=gcd(a,b,*rest)
        if rest:return binary(d)+binary(a//d)+binary(b//d)+binary(rest[0]//d)
        return binary(pow(b,-1,a) if d==1 else 0)+[int(d==1)]+binary(d)
    def pack(rows):return [int(''.join(map(str,col)),2) for col in zip(*rows)]
    inp=pack([sum(map(binary,t),[]) for t in cases])
    out=pack([target(*t) for t in cases])
    one=(1<<len(cases))-1
    # Nonzero targets also test XOR rather than overwriting.
    mask=[one if i%2 else 0 for i in range(len(out))]
    zeros=[0]*(N-len(inp)-len(out))
    W=inp+mask+zeros;D=[0]*N
    for gate in G:
        assert len(gate)==len(set(gate))
        t=max(D[i] for i in gate)+1
        for i in gate:D[i]=t
        v=one
        for i in gate[:-1]:v &= W[i]
        W[gate[-1]]^=v
    assert W==inp+[a^b for a,b in zip(mask,out)]+zeros
    C=Counter(map(len,G))
    print('d' if triple else 'inv',w,len(cases),sum(gcd(*t)>1 for t in cases),N,C[1],C[2],C[3],max(D))
    if '--export' in sys.argv:
        with open(f"{'d' if triple else 'inv'}-{w}.txt",'w') as fp:
            for gate in G:print(*gate,file=fp)
if __name__=='__main__':
    print('mode w cases gcd_gt_1 wires X CX CCX depth')
    for mode in (False,True):
        for w in range(2,6 if mode else 9):audit(w,mode)

"""Python 3.10+. Bit-parallel gate simulation. Wire indices start at zero."""
from collections import Counter
from math import gcd,isqrt
import sys
def run(w,reuse):
    steps=2*w
    n=w+(4*w).bit_length()+2
    L=6*n
    Z=3*w+1; U=Z+1; base=U+1
    M=list(range(w))+[Z]*(n-w)
    X=list(range(w,2*w))+[Z]*(n-w)
    block=isqrt(steps) if reuse else 1
    groups=(steps+block-1)//block
    states=groups+block
    def word(k,m=n):return [U if k>>j&1 else Z for j in range(m)]
    def state(i):return list(range(base+i*L,base+(i+1)*L))
    start=base+states*L
    def synth(A,B,finish=False):
        gates=[]; top=start
        def bit(*args):
            nonlocal top
            z=top;top+=1
            for a in args:
                if isinstance(a,int):gates.append((a,z))
                else:
                    x,y=a
                    gates.append((x,z) if x==y else (x,y,z))
            return z
        def mux(c,X,Y):return [bit(y,(c,bit(x,y))) for x,y in zip(X,Y)]
        def add(X,Y,sub=False):
            c=U if sub else Z; out=[]
            for x,y in zip(X,Y):
                if sub:y=bit(U,y)
                t=bit(x,y);out.append(bit(t,c));c=bit((x,y),(t,c))
            return out
        def nz(X):
            v=Z
            for x in X:v=bit(v,x,(v,x))
            return v
        def inv(x):return bit(U,x)
        def AND(a,b):return bit((a,b))
        def half(X):return X[1:]+X[-1:]
        f,g,a,b,c,d=[A[i:i+n] for i in range(0,L,n)]
        if finish:
            ok=AND(AND(f[0],inv(nz(f[1:]))),inv(AND(inv(M[0]),inv(X[0]))))
            # |b| <= w*m + 1, use descending shifted trial subtractions
            R=mux(b[-1],add(word(0),b,True),b)
            for k in reversed(range(w.bit_length())):
                H=add(R,([Z]*k+M)[:n],True)
                R=mux(H[-1],R,H)
            R=mux(AND(b[-1],nz(R)),add(M,R,True),R)
            out=mux(ok,R,word(0))[:w]+[ok]
        else:
            diff=add(f,g,True)
            active=nz(diff)
            both=AND(f[0],g[0])
            left=bit(inv(f[0]),AND(both,inv(diff[-1])))
            def update(F,G,A,B,C,D,enable):
                def delta(u,v):return mux(both,add(u,v,True),u)
                j,k=delta(A,C),delta(B,D)
                fix=nz([j[0],k[0]])
                r=half(add(j,mux(fix,X,word(0))))
                t=half(add(k,mux(fix,M,word(0)),True))
                return [mux(enable,z,y) for z,y in zip([half(delta(F,G)),r,t],[F,A,B])]
            F,J,K=update(f,g,a,b,c,d,AND(active,left))
            G,H,I=update(g,f,c,d,a,b,AND(active,inv(left)))
            out=F+G+J+K+H+I
        return gates+list(zip(out,B))+gates[::-1],top
    seq,size=synth(state(0),state(1))
    last,end=synth(state(groups),range(2*w,Z),True)
    peak=max(size,end)
    init=[(U,)]+[(x,y) for x,y in zip(M+X+word(1)+word(0)*2+word(1),state(0)) if x!=Z]
    from random import Random
    rng=Random(2026+w)
    pairs=[(m,x) for m in (2,3,1<<(w-1),(1<<w)-2,(1<<w)-1) for x in (1,m//2,m-1)]
    while len(pairs)<1024:
        m=rng.randrange(2,1<<w)
        pairs.append((m,rng.randrange(1,m)))
    ones=(1<<len(pairs))-1
    def planes(vals):
        return [int("".join(str((x>>i)&1) for x in reversed(vals)),2) for i in range(w)]
    inputs=planes([m for m,x in pairs])+planes([x for m,x in pairs])
    wires=inputs+[0]*(peak-2*w);depth=[0]*peak;counts=Counter()
    file=open(f'variable-{w}-{block}.txt','w') if '--export' in sys.argv else None
    plan=[]
    for j in range(groups):
        length=min(block,steps-j*block)
        path=[j]+list(range(groups+1,groups+length))+[j+1]
        stage=list(zip(path,path[1:]))
        plan.extend(stage+stage[:-1][::-1])
    def stream():
        yield init
        for i,j in plan:yield synth(state(i),state(j))[0]
        yield last
        for i,j in reversed(plan):yield synth(state(i),state(j))[0][::-1]
        yield init[::-1]
    for seq in stream():
        for gate in seq:
            counts[len(gate)]+=1
            if file:print(*gate,file=file)
            t=1+max(depth[q] for q in gate)
            for q in gate:depth[q]=t
            y=ones
            for q in gate[:-1]:y &= wires[q]
            wires[gate[-1]]^=y
    if file:file.close()
    assert counts[3]==2*(2*steps-groups)*(78*n+16)+2*((9+3*w.bit_length())*n+3)
    valid=[gcd(x,m)==1 for m,x in pairs]
    result=planes([pow(x,-1,m) if ok else 0 for (m,x),ok in zip(pairs,valid)])
    flag=int("".join(str(int(t)) for t in reversed(valid)),2)
    assert wires==inputs+result+[flag]+[0]*(peak-Z)
    print(w,block,len(pairs),sum(valid),sum(o and m%2==0 for (m,x),o in zip(pairs,valid)),peak,counts[1],counts[2],counts[3],max(depth),flush=True)
print('w block pairs units even_units wires X CX CCX depth')
for w in (16,32,64):
    for reuse in (False,True):run(w,reuse)

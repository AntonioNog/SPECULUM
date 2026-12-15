"""Python 3.10+. Bit-parallel gate simulation. Wire indices start at zero."""
from collections import Counter
from math import gcd
import sys
def run(p,block):
    w=p.bit_length(); n=w+2; d=6; L=d+4*n; steps=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 20
    # input, output, shared zero and one, permanent and temporary states
    states=steps+1 if block==1 else 1+steps//block+block-1
    base=2*w+2; Z=2*w; U=Z+1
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
        def mod(X):
            H=add(X,word(p),True)
            return mux(H[-1],X,H)
        def half(X):return X[1:]+X[-1:]
        D=A[:d];f,g,v,r=[A[i:i+n] for i in range(d,L,n)]
        if finish:
            out=mux(f[-1],add(word(p),v,True),v)[:w]
        else:
            nz=Z
            for q in D[:-1]:nz=bit(q,nz,(q,nz))
            c=bit((g[0],bit((nz,bit(D[-1],U)))))
            def mask(q,X):return mux(q,X,word(0))
            delta=add(word(1,d),mux(c,add(word(0,d),D,True),D))
            G=mux(c,add(g,f,True),add(g,mask(g[0],f)))
            diff=add(r,v,True)
            R=mux(c,add(diff,mask(diff[-1],word(p))),mod(add(r,mask(g[0],v))))
            R=half(add(R,mask(R[0],word(p))))
            out=delta+mux(c,g,f)+half(G)+mux(c,r,v)+R
        return gates+list(zip(out,B))+gates[::-1],top
    # stream compute, copy, uncompute; reuse temporary registers
    plan=[];peak=start
    for j in range(steps//block):
        local=[]
        for h in range(block):
            a=j if h==0 else steps//block+h
            b=j+1 if h==block-1 else steps//block+h+1
            seq,k=synth(state(a),state(b));peak=max(peak,k);local.append(seq)
        plan+=local+[s[::-1] for s in local[:-1][::-1]]
    last,k=synth(state(steps//block),range(w,2*w),True);peak=max(peak,k)
    init=[(U,)]
    for x,y in zip(word(1,d)+word(p)+list(range(w))+[Z,Z]+word(0)+word(1),state(0)):
        if x!=Z:init.append((x,y))
    xs=[x for x in range(1,p) if gcd(x,p)==1]; ones=(1<<len(xs))-1
    def planes(vals):return [sum(((x>>i)&1)<<j for j,x in enumerate(vals)) for i in range(w)]
    wires=planes(xs)+[0]*(peak-w);depth=[0]*peak;counts=Counter()
    file=open(f'gates-{p}-{block}.txt','w') if '--export' in sys.argv else None
    for seq in [init]+plan+[last]+[s[::-1] for s in reversed(plan)]+[init[::-1]]:
        for gate in seq:
            counts[len(gate)]+=1
            if file:print(*gate,file=file)
            t=1+max(depth[q] for q in gate)
            for q in gate:depth[q]=t
            y=ones
            for q in gate[:-1]:y &= wires[q]
            wires[gate[-1]]^=y
        if seq is last:
            A=state(steps//block)
            for j,x in enumerate(xs):
                def val(i):return sum(((wires[q]>>j)&1)<<h for h,q in enumerate(A[i:i+n]))
                assert val(d) in (1,2**n-1) and val(d+n)==0,(p,x,val(d),val(d+n))
    if file:file.close()
    assert wires==planes(xs)+planes([pow(x,-1,p) for x in xs])+[0]*(peak-2*w)
    print(p,len(xs),block,peak,counts[1],counts[2],counts[3],max(depth))
print('p units block wires X CX CCX depth')
for p in (13,21,31,61,127):
    for b in (1,4):run(p,b)

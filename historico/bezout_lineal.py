"""Exact reversible Bezout circuit. Little endian, signed coefficients.
Input m,x positive, w bits each. XOR output gcd (w), A and B (u bits each).
The optional extract=False contract requires at least one odd argument.
"""
from math import gcd
from comun import planes,simulate,audit_qiskit
import sys

def circuit(w,extract=True):
    assert w>=2
    u=w+w.bit_length()+4
    top=0
    def alloc(n):
        nonlocal top
        top+=n
        return list(range(top-n,top))
    m,x=alloc(w),alloc(w)
    dest=alloc(w+2*u)
    Z,U=alloc(2)
    M,X=alloc(w),alloc(w)
    marks=alloc(w if extract else 0)
    banks=[alloc(6*u),alloc(6*u)]
    history=alloc(8*w)
    base=top
    def left(q,row):
        seq=[]
        for i in range(len(row)-1,0,-1):
            a,b=row[i-1:i+1]
            seq.extend([(a,b),(q,b,a),(a,b)])
        return seq
    init=[(U,)]+list(zip(m+x,M+X))
    for bit in marks:
        inv=[(M[0],),(X[0],)]
        init+=inv+[(M[0],X[0],bit)]+inv+left(bit,M)[::-1]+left(bit,X)[::-1]
    P=M+[Z]*(u-w)
    Q=X+[Z]*(u-w)
    unit=[U]+[Z]*(u-1)
    init+=[(a,b) for a,b in zip(P+Q+unit+[Z]*(2*u)+unit,banks[0]) if a!=Z]

    def local(i,back):
        cursor=base
        gates=[]
        def bit(*args):
            nonlocal cursor
            z=cursor;cursor+=1
            for a in args:
                if isinstance(a,int):gates.append((a,z))
                elif a[0]==a[1]:gates.append((a[0],z))
                else:gates.append((*a,z))
            return z
        def inv(q):return bit(U,q)
        def both(a,b):return bit((a,b))
        def nz(row):
            q=Z
            for t in row:q=bit(q,t,(q,t))
            return q
        def choose(q,r,s):return [bit(b,(q,bit(a,b))) for a,b in zip(r,s)]
        def mask(q,r):return [both(q,a) for a in r]
        def add(r,s,minus=False):
            c=U if minus else Z;out=[]
            for a,b in zip(r,s):
                if minus:b=inv(b)
                v=bit(a,b)
                out.append(bit(v,c))
                c=bit((a,b),(v,c))
            return out
        def half(r):return r[1:]+r[-1:]
        def twice(r):return [Z]+r[:-1]
        src=banks[(i+back)%2]
        dst=banks[(i+1-back)%2]
        tape=history[4*i:4*i+4]
        f,g,a,b,c,d=[src[j:j+u] for j in range(0,6*u,u)]
        if back:
            act,sel,sub,cor=tape
        else:
            diff=add(f,g,True)
            act=nz(diff)
            odd=both(f[0],g[0])
            sel=both(act,bit(inv(f[0]),both(odd,inv(diff[-1]))))
            sub=both(act,odd)
        F,A,B=[choose(sel,r,s) for r,s in [(f,g),(a,c),(b,d)]]
        G,C,D=[choose(sel,r,s) for r,s in [(g,f),(c,a),(d,b)]]
        if back:
            t=twice(F)
            j=add(twice(A),mask(cor,Q),True)
            k=add(twice(B),mask(cor,P))
            values=[add(v,mask(sub,r)) for v,r in zip([t,j,k],[G,C,D])]
        else:
            t,j,k=[add(v,mask(sub,r),True) for v,r in zip([F,A,B],[G,C,D])]
            cor=both(act,nz([j[0],k[0]]))
            values=[half(t),half(add(j,mask(cor,Q))),half(add(k,mask(cor,P),True))]
        h,r,s=[choose(act,v,y) for v,y in zip(values,[F,A,B])]
        out=choose(sel,h+r+s,G+C+D)
        other=choose(sel,G+C+D,h+r+s)
        ordered=out[:u]+other[:u]+out[u:]+other[u:]
        copy=list(zip(ordered,dst))
        if not back:copy+=list(zip([act,sel,sub,cor],tape))
        return gates+copy+gates[::-1],cursor
    peak=max(local(0,b)[1] for b in (0,1))
    f=banks[0][:w]
    grow=[g for mark in marks for g in left(mark,f)]
    read=grow+list(zip(f+banks[0][2*u:4*u],dest))+grow[::-1]
    def stream():
        yield from init
        for i in range(2*w):
            for b in (0,1):yield from local(i,b)[0]
        yield from read
        for i in reversed(range(2*w)):
            for b in (1,0):yield from reversed(local(i,b)[0])
        yield from reversed(init)
    return u,peak,stream

def reference(m,x):
    # Independent integer calculation, no fixed clock.
    p,q=m,x
    while not (p|q)&1:p//=2;q//=2
    f,g=p,q;a,b,c,d=1,0,0,1
    while f!=g:
        if f%2==0 or (g%2 and f>g):
            if f%2:f-=g;a-=c;b-=d
            if (a|b)&1:a+=q;b-=p
            f//=2;a//=2;b//=2
        else:
            if g%2:g-=f;c-=a;d-=b
            if (c|d)&1:c+=q;d-=p
            g//=2;c//=2;d//=2
    assert m*a+x*b==gcd(m,x)
    return gcd(m,x),a,b

def audit(w,extract):
    u,width,stream=circuit(w,extract)
    pairs=[(i,j) for i in range(1,1<<w) for j in range(1,1<<w) if extract or (i|j)&1]
    vals=[reference(*t) for t in pairs]
    assert all(-2**(u-1)<=x<2**(u-1) for row in vals for x in row)
    count=len(pairs)
    initial=planes([i+(j<<w) for i,j in pairs],2*w)+[((1<<count)-1)*(i%2) for i in range(w+2*u)]
    output=planes([g for g,a,b in vals],w)+planes([a for g,a,b in vals],u)+planes([b for g,a,b in vals],u)
    stats=simulate(width,stream(),dict(enumerate(initial)),dict(enumerate(output,2*w)),count)
    assert width==73*u+13*w+12+w*int(extract)
    assert stats[3]==4*w*(126*u+14)+int(extract)*2*w*(3*w-2)
    if '--qiskit' in sys.argv and w==2:
        qc=audit_qiskit(width,list(stream()))
        assert qc.depth()==stats[-1]
    print(w,int(extract),count,8*w,w*int(extract),*stats,flush=True)
if __name__=='__main__':
    print('w extract pairs history extra wires X CX CCX depth')
    for w in range(2,9):
        for mode in (False,True):audit(w,mode)

"""SPECULUM 6.4. Python 3.10+, sin -O. Sin dependencias.
Simulación entera de ventanas y red lógica separada para el evaluador de P.
No extrapola recuentos de una ventana a la composición completa.
"""
from math import gcd,isqrt
from collections import Counter,defaultdict
from random import Random
from itertools import product
import json,sys
sys.setrecursionlimit(10000)
assert __debug__
I=(1,0,0,1)
def mm(P,Q):
    p,q,r,s=P;u,v,x,y=Q
    return p*u+q*x,p*v+q*y,r*u+s*x,r*v+s*y
def act(F,P):
    a,b,c=F;p,q,r,s=P
    return (a*p*p+b*p*r+c*r*r,2*a*p*q+b*(p*s+q*r)+2*c*r*s,a*q*q+b*q*s+c*s*s)
def pair(P,x,y):
    p,q,r,s=P
    return p*x+q*y,r*x+s*y
def fits(P,b):
    return min(P)>=-(1<<(b-1)) and max(P)<1<<(b-1)
def select(flag,x,y):
    return tuple(v+int(flag)*(u-v) for u,v in zip(x,y))
def corners(F,b):
    # Prefijos con escala común. División con suelo, también para negativos.
    k=max(0,max(abs(x).bit_length() for x in F)-(2*b+2))
    # Multiplicar los vértices por 2**k no afecta a las decisiones.
    # Intervalo cerrado conservador de una unidad cuando se truncan bits.
    return tuple(product(*[(v>>k,(v>>k)+1) if k else (v,) for v in F]))
def exact(F):
    a,y,c=F
    q=(a-y)//(2*a)
    z=c+q*y+q*q*a
    swap=int(z<a or (z==a and y+2*q*a<0))
    return select(swap,(q,-1,1,0),(1,q,0,1)),z>=a
def window(F,b):
    # La misma decisión en todos los vértices certifica desigualdades
    # afines para q fijo. Se conservan sólo intercambios estrictos.
    box=corners(F,b);P=I;count=0;live=1
    for _ in range(b):
        rows=[act(v,P) for v in box]
        a,y,_=rows[0]
        q=(a-y)//(2*max(1,a))
        Q=mm(P,(q,-1,1,0))
        ok=live & int(fits(Q,b))
        for x,t,z in rows:
            ok &= int(x>0 and -x<t+2*q*x<=x and z+q*t+q*q*x<x)
        P=select(ok,Q,P);count+=ok;live=ok
    R,stop=exact(F)  # siempre se evalúa el respaldo de palabra completa
    U=select(count>0,P,R)
    assert U[0]*U[3]-U[1]*U[2]==1
    return act(F,U),U,count,(count==0 and stop)
def reduce_form(F,b,w,stats,static=False):
    D=4*F[0]*F[2]-F[1]**2
    assert D>0 and 0<F[0]<1<<(2*w)
    done=False;total=0
    for _ in range(2*w+1):
        if done and not static:break  # omite identidades sólo en el modo rápido
        G,U,n,stop=window(F,b)
        active=not done
        if active:
            stats['form_windows']+=1
            stats['fallback']+=int(n==0)
            stats['wide_fallback']+=int(not fits(U,b))
            stats['short_progress']+=int(not stop and G[0]*(1<<(b//2))>F[0])
            stats['max_block']=max(stats['max_block'],n)
            total+=max(n,int(not stop))
            assert 4*G[0]*G[2]-G[1]**2==D and (stop or G[0]<F[0])
        F=select(active,G,F)
        done=done or stop
    assert done
    stats['max_swaps']=max(stats['max_swaps'],total)
    return F
def bezblock(x,y,b):
    box=corners((x,y),b)
    P=I;count=0;live=1
    for _ in range(b):
        v=[pair(P,*row) for row in box]
        u,t=v[0];q=u//max(1,t)
        Q=mm((0,1,1,-q),P)
        ok=live & int(fits(Q,b))
        for f,g in v:ok &= int(g>0 and 0<=f-q*g<g)
        P=select(ok,Q,P);count+=ok;live=ok
    R=(0,1,1,-(x//max(1,y)))
    return select(y!=0,select(count>0,P,R),I),count
def bez(a,c,b,w,stats,static):
    x,y=a,c;P=I
    for _ in range(2*w+2):
        if not y and not static:break
        Q,n=bezblock(x,y,b)
        stats['bez_windows']+=int(y!=0)
        stats['bez_fallback']+=int(y!=0 and n==0)
        stats['bez_wide']+=int(not fits(Q,b))
        P=mm(Q,P);x,y=pair(Q,x,y)
        assert pair(P,a,c)==(x,y) and min(x,y)>=0
    assert y==0 and x==gcd(a,c) and abs(P[0]*P[3]-P[1]*P[2])==1
    return x,P[0],P[1]
def compose(row,b,stats,static=False):
    a,y,c,e,f,g=row;w=max(a,c,e,g).bit_length()
    D=4*a*c-y*y
    assert D==4*e*g-f*f>0
    s=(y+f)//2;t=(f-y)//2
    h,u,v=bez(a,e,b,w,stats,static)
    d,j,z=bez(h,abs(s),b,w,stats,static)
    z*=1-2*int(s<0)
    assert j*(u*a+v*e)+z*s==d
    A=(a//d)*(e//d)
    B=(y+2*(a//d)*(u*j*t-z*c)+A-1)%(2*A)-A+1
    C,m=divmod(D+B*B,4*A)
    assert not m and max(A,C)<1<<(2*w)
    return d,(A,B,C),reduce_form((A,B,C),b,w,stats,static)

# Referencia literal de composicion_lineal.py
def reference(a,b,c):
    D=4*a*c-b*b
    assert D>0
    while True:
        b=(b+a-1)%(2*a)-a+1
        c=(D+b*b)//(4*a)
        if a<=c:return a,abs(b) if a==c else b,c
        a,b=c,-b

def forms(w):
    buckets=defaultdict(list)
    for a in range(1,1<<w):
        for c in range(a,1<<w):
            for b in range(1-a,a+1):
                if (a!=c or b>=0) and gcd(a,b,c)==1:
                    buckets[b*b-4*a*c].append((a,b,c))
    return [f+g for fs in buckets.values() for f,g in product(fs,repeat=2)]

def expected(row):
    # Independent ideal-lattice construction. Find generator (x,1) by Euclidean gcd.
    a,b,c,e,f,g=row
    D=b*b-4*a*c
    assert D==f*f-4*e*g
    s=(b+f)//2;t=(f-b)//2;d=gcd(a,e,s)
    cols=[(a*e,0),(-a*t,a),(0,e),(-a*c,-s)]
    cols=[(x//d,y//d) for x,y in cols]
    A=gcd(*(x*v-y*u for x,y in cols for u,v in cols))
    def eg(a,b):
        if b==0:return abs(a),1 if a>=0 else -1,0
        h,x,y=eg(b,a%b);return h,y,x-(a//b)*y
    X=Y=0
    for x,y in cols:
        Y,i,j=eg(Y,y);X=i*X+j*x
    assert Y==1 and all((x-X*y)%A==0 for x,y in cols)
    B=(b-2*X+A-1)%(2*A)-A+1
    C,r=divmod(B*B-D,4*A)
    assert not r
    return d,(A,B,C),reference(A,B,C)


w=1024
H=1<<1023
def valid(a,b,c):
    return 0<a<=c<2**w and -a<b<=a and (a<c or b>=0) and gcd(a,b,c)==1
def long_pair():
    """Reconstruct a product by 403 inverse descents from an exact terminal form."""
    from math import isqrt
    a,e=H-1,H-2
    A=a*e
    B=2*(isqrt(2*A*A)-A)+284*H//257
    C=B**2//(4*A)+1
    D=4*A*C-B**2
    assert D.bit_length()==2048
    # Compute terminal coefficients by a single change of basis.
    qs=[0]+[2*(-1)**(i+1) for i in range(1,402)]+[-3,-1]
    p,q,r,s=1,0,0,1
    for i,k in enumerate(qs):
        q+=p*k;s+=r*k
        if i<403:p,q,r,s=q,-p,s,-r
    assert p*s-q*r==1
    x=A*p*p+B*p*r+C*r*r
    y=2*A*p*q+B*(p*s+q*r)+2*C*r*s
    z=A*q*q+B*q*s+C*s*s
    assert -x<y<=x<=z
    for i in range(403,-1,-1):
        k=qs[i]
        if i<403:
            x,y,z=z,-y,x
            assert x>z
        assert -x<y<=x
        y,z=y-2*k*x,z-k*y+k*k*x
        assert 4*x*z-y*y==D
    assert (x,y,z)==(A,B,C)
    def split(t):
        b=(y+t-1)%(2*t)-t+1
        c,rem=divmod(D+b*b,4*t)
        assert not rem and valid(t,b,c)
        return t,b,c
    row=split(a)+split(e)
    assert expected(row)[:2]==(1,(A,B,C))
    return row

def batch():
    for a in [H-3,2*H-4]:
        yield 'extremo',(a,1,a+3,a+1,3,a+2)
    yield 'd_s0',(H-2,0,H-1)*2
    yield 'd_s0',(H-2,1,H-1,H-2,-1,H-1)
    yield 'inverso403',long_pair()
    for _ in range(59):
        while True:
            a=r.randrange(3*H//4,7*H//8)
            x,y=[r.randrange(2,2**508,2) for _ in range(2)]
            z,v=[r.randrange(2**509+1,2**510,2) for _ in range(2)]
            q=x*y
            j=z*v
            t=(x*z+y*v)//2
            u=(y*v-x*z)//2
            pair=(a,2*u,a+q+j,a+q,2*t,a+j)
            if valid(*pair[:3]) and valid(*pair[3:]) and (4*a*(a+q+j)-4*u*u).bit_length()==2048:break
        yield 'aleatorio',pair

def samples():
    global r
    r=Random(20261214)
    high=[v for _,v in batch()]
    rows=Random(403).sample(forms(5),9936)+high
    assert len(set(rows))==10000
    return rows

def test():
    # The last inequality in section 7.6.1 is rational, not a floating comparison.
    assert 241421**804*3*441>100000**804*159*2**1025
    rows=samples()
    ref=[expected(row) for row in rows]
    assert ref[9940][1][0]==(H-1)*(H-2)
    for b in (32,64):
        stats=Counter()
        for i,row in enumerate(rows):
            result=compose(row,b,stats)
            assert result==ref[i],(i,b)
            if i<4 or i==9940:
                assert compose(row,b,Counter(),True)==result
        assert stats['max_swaps']==403
        print(json.dumps(dict(b=b,unique=len(rows),d_gt1=sum(z[0]>1 for z in ref),**stats)),flush=True)

# Subcircuitos X/CX/CCX. Matrices disponibles en los puertos, no constantes.
def kernel(kind,N,b):
    """Producto XOR modular. P de 4 palabras b, datos y destino de N bits."""
    assert kind in ('form','bez') and N>=2 and b>=2
    top=0
    def reg(n):
        nonlocal top
        top+=n
        return list(range(top-n,top))
    P=[reg(b) for _ in range(4)]
    m=3 if kind=='form' else 6
    data=[reg(N) for _ in range(m)]
    dest=[reg(N) for _ in range(m)]
    R=[reg(N) for _ in range(4)] if m==3 else []
    S=[reg(N) for _ in range(m)]
    tmp=reg(N)
    zero,carry=reg(2)
    # MAD: generar y retirar cada máscara; la última fila tiene signo negativo.
    ops=[]
    if m==3:
        mat=[data[0],data[1],data[1],data[2]]
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    ops.append((mat[2*i+k],P[2*k+j],R[2*i+j]))
        for destid,(i,j) in enumerate(((0,0),(0,1),(1,1))):
            for k in range(2):
                ops.append((R[2*k+j],P[2*k+i],S[destid]))
    else:
        for i in range(2):
            for j in range(3):
                for k in range(2):
                    ops.append((data[3*k+j],P[2*i+k],S[3*i+j]))
    def emit():
        for rev in (False,True):
            for x,y,z in (reversed(ops) if rev else ops):
                for j in (reversed(range(b)) if rev else range(b)):
                    row=([zero]*j+x)[:N]
                    mask=[(y[j],l,t) for l,t in zip(row,tmp)]
                    triples=list(zip(tmp,z,[carry]+tmp[:-1]))
                    chain=[]
                    for l,r,k in triples:chain.extend(((l,r),(l,k),(k,r,l)))
                    for l,r,k in reversed(triples):chain.extend(((k,r,l),(l,k),(k,r)))
                    yield from mask
                    yield from (reversed(chain) if (j==b-1)^rev else chain)
                    yield from reversed(mask)
            if not rev:
                for a,d in zip(S,dest):yield from zip(a,d)
    return top,emit

def resources(kind,N,b):
    assert kind in ('form','bez')
    m=3 if kind=='form' else 6
    p=14 if m==3 else 12
    return dict(W=(14 if m==3 else 19)*N+4*b+2,
                CCX=8*p*N*b,CX=8*p*N*b+m*N,X=0)

def audit_kernel(kind,N,b):
    rng=Random(649)
    W,emit=kernel(kind,N,b)
    m=3 if kind=='form' else 6
    a=[0]*W;goal=[0]*W
    for lane in range(64):
        def signed(k):return rng.randrange(-(1<<(k-1)),1<<(k-1))
        P=tuple(signed(b) for j in range(4))
        x=[signed(N) for j in range(m)]
        if m==3:
            x[0]*=2;x[2]*=2
            u,v,t=act((x[0]//2,x[1],x[2]//2),P)
            val=[2*u,v,2*t]
        else:
            val=[P[2*i]*x[j]+P[2*i+1]*x[j+3] for i in range(2) for j in range(3)]
        y=[signed(N) for j in range(m)]
        start=list(P)+x+y
        end=list(P)+x+[l^r for l,r in zip(y,val)]
        for seq,arr in ((start,a),(end,goal)):
            pos=0
            for idx,v in enumerate(seq):
                for j in range(b if idx<4 else N):
                    arr[pos]|=((v>>j)&1)<<lane
                    pos+=1
    num=Counter()
    for g in emit():
        assert len(set(g))==len(g)
        num[len(g)]+=1
        a[g[-1]]^=a[g[0]] if len(g)==2 else a[g[0]]&a[g[1]]
    assert a==goal
    assert resources(kind,N,b)==dict(W=W,CCX=num[3],CX=num[2],X=num[1])
    return resources(kind,N,b)
if __name__=='__main__':
    for kind in ['form','bez']:
        for N,b in [(9,4),(20,32),(20,64)]:
            print(kind,N,b,'gates verified',audit_kernel(kind,N,b),flush=True)
        for b in [32,64]:
            N=2050 if kind=='form' else 1039
            print(kind,N,b,'formula only',resources(kind,N,b),flush=True)
    test()

from math import gcd
from random import Random
def reduce_form(a,b,N):
    path=[]
    while True:
        b=(b+a-1)%(2*a)-a+1
        c,r=divmod(b*b+4*N,4*a)
        assert not r
        path.append((a,b,c))
        if a<=c:
            if a==c: path[-1]=(a,abs(b),c)
            return path
        a,b=c,-b
rng=Random(23)
for i in range(10000):
    u,v,t=[rng.randrange(300000,600000) for _ in range(3)]
    t=rng.randrange(u*v); N=3*u*v+(-t*t)%(u*v)
    if N<=max(u,v)**2 or gcd(u,v)>1 or N%2==0:continue
    x,y=[reduce_form(a,2*t,N)[0] for a in (u,v)]
    if any(gcd(*z)>1 for z in (x,y)):continue
    # CRT composition of coprime leading coefficients
    path=reduce_form(u*v,2*t,N)
    if len(path)>7:
        print(N,x,y,path)
        break
else: raise AssertionError
def window(a,b,N):
    start=a
    for h in range(2):
        b=(b+a-1)%(2*a)-a+1
        c=(b*b+4*N)//(4*a)
        if c<a:a,b=c,-b
    b=(b+a-1)%(2*a)-a+1
    c=(b*b+4*N)//(4*a)
    if a==c:b=abs(b)
    assert a<=c or 2*a<=start
    return a,b,c
def check(a,b,N):
    ref=reduce_form(a,b,N)
    for _ in range(((4*N).bit_length()+1)//2):
        a,b,c=window(a,b,N)
    assert (a,b,c)==ref[-1]
check(u*v,2*t,N)
count=0
for N in range(1,257):
    for a in range(1,4*N+1):
        for t in range(1-a, a+1):
            if t%2==0 and (t*t+4*N)%(4*a)==0:
                check(a,t,N); count+=1
print(count,'normalized forms')

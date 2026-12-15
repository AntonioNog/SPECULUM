"""Reproducción del lote de 64 pares y del reloj entero. Python 3.10+, sin -O."""
from math import gcd
from random import Random
import json,sys
from pathlib import Path
from speculum_qualtran import Speculum,expected
sys.setrecursionlimit(5000)
w=1024
H=2**1023
r=Random(20261214)
def valid(a,b,c):
    return 0<a<=c<2**w and -a<b<=a and (a<c or b>=0) and gcd(a,b,c)==1
def batch():
    for a in [H-3,2*H-4]:
        yield 'extremo',(a,1,a+3,a+1,3,a+2)
    yield 'd_s0',(H-2,0,H-1)*2
    yield 'd_s0',(H-2,1,H-1,H-2,-1,H-1)
    for _ in range(60):
        while True:
            a=r.randrange(3*H//4,7*H//8)
            u=r.randrange(1,H//128)
            k=r.randrange(2,7)
            q=r.randrange(1,H//128)
            t=u+k*q
            j=k*(t+u)
            pair=(a,2*u,a+q+j,a+q,2*t,a+j)
            if valid(*pair[:3]) and valid(*pair[3:]) and (4*a*(a+q+j)-4*u*u).bit_length()==2048:break
        yield 'aleatorio',pair

def clock(a,b,c):
    D=4*a*c-b*b
    rounds=swaps=0
    while True:
        A,B,C=a,b,a
        while abs(b)>2*A:
            A*=2;B*=2;C*=4;rounds+=1
        rounds+=1
        while True:
            assert max(A,abs(B),C,a,abs(b),c)<2**(2*w+4)
            e=int(b>A)-int(b<=-A)
            b,c,B=b-2*e*A,c-e*B+e*e*C,B-2*e*C
            rounds+=1
            assert -A<b<=A and 4*a*c-b*b==D and B*a==b*A
            if a==A:break
            assert not (A%2 or B%2 or C%4)
            A//=2;B//=2;C//=4
        rounds+=1
        if a<=c:break
        a,b,c=c,-b,a
        swaps+=1
    return rounds,swaps,(a,abs(b) if a==c else b,c)
rows=[];log=[]
for category,pair in batch():
    a,b,c,e,f,g=pair
    assert valid(a,b,c) and valid(e,f,g) and b*b-4*a*c==f*f-4*e*g
    d,abc,out=expected(pair)
    assert abc[0]==a*e//(d*d) and max(abc[0],abc[2])<2**(2*w)
    n,s,result=clock(*abc)
    assert n<=14*w and result==out
    rows.append(pair)
    log.append(dict(category=category,D_bits=(4*a*c-b*b).bit_length(),A_bits=abc[0].bit_length(),d=d,zero=b+f==0,rounds=n,swaps=s))
assert len(set(rows))==64
print(log[:2],sum(t['D_bits']==2048 for t in log),max(t['rounds'] for t in log),max(t['swaps'] for t in log),flush=True)
Path('casos.json').write_text(json.dumps(log,indent=2))
for shared in (True,False):
    stats=Speculum(w,shared=shared).audit(rows)
    name='shared' if shared else 'comp'
    old=json.loads(Path(name+'1024.json').read_text())
    assert all(stats[key]==v for key,v in old.items() if key!='lanes')
    print(name,stats['W'],stats['D'],stats['CCX'],'OK',flush=True)

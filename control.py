"""Testigos enteros, certificación del calendario y comparación independiente."""
import aritmetica_compacta as ar
import speculum_rapido as opt
import composicion_lineal as base
import bezout_lineal as bz
from math import gcd
from collections import Counter
import json

def unsigned_total(values,width):
    return base.planes(values,width)
for w in range(2,9):
    rows=[(i,j) for i in range(1,1<<w) for j in range(1,1<<w)]
    u=w+w.bit_length()+4
    ins=base.planes([i+(j<<w) for i,j in rows],2*w)
    outs=sum((base.planes(col,m) for col,m in zip(zip(*(bz.reference(i,j) for i,j in rows)),[w,u,u])),[])
    expected=dict(enumerate(outs,len(ins)))
    init=ins+[((1<<len(rows))-1)*(n%2) for n in range(len(outs))]
    obj=opt.Speculum(w,'bezout')
    rep=base.simulate(obj.plan()[0],obj.gates(),dict(enumerate(init)),expected,len(rows))
    assert 2*rep[3]==opt.breakdown(w)['bezout']
    print('Bézout',w,len(rows),rep,flush=True)
for w in range(2,4097):
    ell=w.bit_length()
    assert ar.costs(w,True)[0]==297*w+38*ell+417
    assert opt.costs(w,True)[0]==147*w+26*ell+304+8*opt.clock(w)
    assert ar.costs(w,True)[1]-opt.costs(w,True)[1]==sum(ar.breakdown(w)[k]-opt.breakdown(w)[k] for k in ['reducer','bezout'])
for m in [2,3,4,5]:
    records=Counter()
    for row in base.forms(m):
        _,(a,b,c),_=base.expected(row)
        D=4*a*c-b*b
        active=swaps=0
        while True:
            A=a; k=0
            while abs(b)>2*A:A*=2;k+=1
            active+=2*k+3
            b=(b+a-1)%(2*a)-a+1
            c=(D+b*b)//(4*a)
            if c>=a:break
            a,b,c=c,-b,a
            swaps+=1
        assert active<=opt.clock(m)
        records[active]+=1
    print('clock',m,max(records),opt.clock(m),flush=True)
for file in ('casos','casos2'):
    cases=json.load(open(file+'.json'))
    assert len(cases)==64 and max(c['rounds'] for c in cases)<=opt.clock(1024)
    print(file,max(t['rounds'] for t in cases),max(t['swaps'] for t in cases))
for w in (1024,2048):
    for f in (ar,opt):
        print(w,f.__name__,f.costs(w,True),f.breakdown(w))
n=2048
for name,C in [('v1',base.costs(n)[1]),('R',ar.costs(n)[1]),('R+',opt.costs(n)[1])]:
    for c in (1,4,5,6):
        m,r=divmod(n,c)
        q=lambda j:4*max(0,j-1)*(1<<j)
        F=(m+int(r!=0))*2*C+m*q(c)+q(r)
        print(name,c,F,2*F,round(2*F/(8*n**3),4))

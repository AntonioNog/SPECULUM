import aritmetica_compacta as s, composicion_lineal as c
for w in (2,3,4,5):
    rows=c.forms(w)
    n=2*w+5
    out=[c.expected(t)[2] for t in rows]
    count=len(rows)
    inputs=sum((c.planes(col,m) for col,m in zip(zip(*rows),[w,w+1,w]*2)),[])
    initial=inputs+[((1<<count)-1)*(k%2) for k in range(3*n)]
    goal=sum((c.planes(col,n) for col in zip(*out)),[])
    for mode in (False,True):
        obj=s.Speculum(w,shared=mode)
        stats=c.simulate(obj.plan()[0],obj.gates(),dict(enumerate(initial)),dict(enumerate(goal,len(inputs))),count)
        r=obj.audit()
        assert stats==tuple(r[k] for k in ('W','X','CX','CCX','D'))
        print('exhaustive',w,mode,count,sum(e[0]>1 for e in map(c.expected,rows)),stats,flush=True)

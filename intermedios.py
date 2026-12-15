"""Comparación directa con el índice del ideal producto antes de reducir."""
from composicion_lineal import forms, expected, planes
from aritmetica_compacta import Speculum as R
from speculum_rapido import Speculum as Plus, traversal
for w in range(2,6):
    rows=forms(w)
    nb=len(rows)
    inputs=sum((planes(col,m) for col,m in zip(zip(*rows),[w,w+1,w]*2)),[])
    n=2*w+5
    expected_abc=sum((planes(col,n) for col in zip(*(expected(row)[1] for row in rows))),[])
    for impl in (R,Plus):
        block=impl(w,shared=True)
        a=inputs+[0]*(block.plan()[0]-len(inputs))
        for name,p,seq,rev in block.groups():
            if name=='reducer':
                assert [a[i] for i in p[:3*n]]==expected_abc
                assert not any(a[i] for i in p[3*n:])
                break
            for g in traversal(seq,rev):
                a[p[g[-1]]]^=((1<<nb)-1 if len(g)==1 else a[p[g[0]]] if len(g)==2 else a[p[g[0]]]&a[p[g[1]]])
        else:raise AssertionError('missing reducer')
        print(impl.__module__,w,nb,'ABC and private pool OK',flush=True)

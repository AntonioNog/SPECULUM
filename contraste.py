"""Contraste independiente con la referencia original y casos adversarios."""
import composicion_lineal as base
import lehmer_comprimido as l
import json
from pathlib import Path
rows=l.samples()
assert all(l.expected(v)==base.expected(v) for v in rows)
print('10000 exact references OK',flush=True)
for b in (32,64):
    t=1<<180
    G,P,n,stop=l.window((4*t,4*t,t+1),b)
    assert not n and not stop and G==(t+1,-4*t,4*t)
    assert l.exact(G)[1]==False and G[0]*(1<<(b//2))>4*t
    print('fallback, second swap OK',b,flush=True)
    for kind,N in [('form',2050),('bez',1039)]:
        print(kind,N,b,l.audit_kernel(kind,N,b),flush=True)

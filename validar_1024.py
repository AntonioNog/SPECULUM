"""Auditoría v1-R. Reutiliza exactamente las entradas de los dos ensayos de v1."""
from pathlib import Path
import json,time,resource,sys
from aritmetica_compacta import Speculum
sys.setrecursionlimit(10000)
seen=set()
for filename in ('profundos','adversarios'):
    # Sólo las definiciones de la batería original, sin repetir el simulador antiguo.
    import ast
    defs=ast.parse(Path(filename+'.py').read_text())
    defs.body=defs.body[:next(i for i,n in enumerate(defs.body) if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rows' for t in n.targets))]
    ns={}
    exec(compile(defs,filename,'exec'),ns)
    rows=[v for _,v in ns['batch']()]
    assert len(set(rows))==64
    seen.update(rows)
    start=time.monotonic()
    result=Speculum(1024,shared=True).audit(rows)
    Path('compacta_'+filename+'.json').write_text(json.dumps(result,indent=2)+'\n')
    print(filename,{k:v for k,v in result.items() if k!='parts'},round(time.monotonic()-start,3),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
assert len(seen)==124 and sum((4*a*c-b*b).bit_length()==2048 for a,b,c,*rest in seen)==123
print('124 unique OK')

"""Ensayo adicional. 2048 bits de coeficiente, dominios separados por discriminante."""
import json,sys
from math import gcd
from pathlib import Path
from speculum_rapido import Speculum
sys.setrecursionlimit(15000)
H=2**2047
rows=[]
for m in (1023,2047):
    h=1<<m
    a=h-3
    n=h*h-7
    if n.bit_length()<=2048:
        rows.extend([(1,0,n)*2,(1,0,n,3,0,n//3)])
    rows.extend([(a,1,a+3,a+1,3,a+2),(h-2,0,h-1)*2,
                 (h-2,1,h-1,h-2,-1,h-1)])
for a,b,c,e,f,g in rows:
    assert gcd(a,b,c)==gcd(e,f,g)==1
    assert 0<a<=c<2*H and 0<e<=g<2*H and -a<b<=a and -e<f<=e
    D=4*a*c-b*b
    assert D==4*e*g-f*f and D.bit_length() in (2048,4096)
assert len(rows)==8
result=Speculum(2048,shared=True).audit(rows)
Path('rapido_2048.json').write_text(json.dumps(result,indent=2)+'\n')
print({k:v for k,v in result.items() if k!='parts'})

"""Run the published deterministic tests and compare complete output."""
from pathlib import Path
import sys,subprocess
if not __debug__:raise RuntimeError("run without -O")
root=Path(__file__).resolve().parent
for name in ('bezout_lineal','clases','gauss','composicion','qrom','inversion','variable','divsteps','e1','e2','e3'):
    args=[sys.executable,name+'.py']
    if name in ('bezout_lineal','e2','e3') and '--qiskit' in sys.argv:args+=['--qiskit']
    actual=subprocess.check_output(args,cwd=root,text=True)
    if actual!=(root/(name+'.txt')).read_text():
        raise AssertionError('Unexpected output in '+name)
    print(name,'OK',flush=True)

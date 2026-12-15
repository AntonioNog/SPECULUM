from canon import Contract
from comun import simulate,planes,audit_qiskit
from fractions import Fraction
from itertools import product
import sys
def transposition(x,i):
    return x^(3<<i) if ((x>>i)^(x>>(i+1)))&1 else x
def check(h):
    domain=range(1<<h)
    generators=tuple(tuple(transposition(x,i) for x in domain) for i in range(h-1))
    for bad in (lambda x:0,lambda x:x):
        try:Contract(h,generators,bad).build()
        except ValueError:pass
        else:raise AssertionError("bad invariant accepted")
    c,G,stats=Contract(h,generators,int.bit_count).build()
    assert all(c[x]==(1<<x.bit_count())-1 for x in domain)
    allxy=list(product(domain,repeat=2))
    initial=dict(enumerate(planes([x+(y<<h) for x,y in allxy],2*h)))
    goal=dict(enumerate(planes([c[x] for x,y in allxy],h),h))
    assert simulate(stats[0],G,initial,goal,len(allxy))==stats
    if '--qiskit' in sys.argv:
        qc=audit_qiskit(stats[0],G)
        assert qc.depth()==stats[-1]
    # copy x to a fresh history register. Explicitly check that this negative control violates cleanliness.
    leak=[(j,stats[0]+j) for j in range(h)]
    try:simulate(stats[0]+h,G+leak,initial,goal,len(allxy))
    except AssertionError:pass
    else:raise AssertionError("leak not caught")
    simulate(stats[0]+h,G+leak+leak[::-1],initial,goal,len(allxy))
    fiber=[x for x in domain if x.bit_count()==h//2]
    def fidelity(history):
        return Fraction(sum(history(x)==history(y) for x in fiber for y in fiber),len(fiber)**2)
    assert fidelity(lambda x:c[x])==1 and fidelity(lambda x:x)==Fraction(1,len(fiber))
    print(h,len(allxy),*stats,fidelity(lambda x:c[x]),fidelity(lambda x:x))
if __name__=='__main__':
    print('h pairs wires X CX CCX depth orbit path')
    for h in range(3,7):check(h)

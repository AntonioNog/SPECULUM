"""Finite oracle compiler: canonical section of a permutation group on all h-bit strings."""
from dataclasses import dataclass
from comun import simulate,planes
@dataclass(frozen=True)
class Contract:
    h:int
    generators:tuple
    invariant:object
    representative:object=min
    def build(self):
        h=self.h
        if not 2<=h<=12:raise ValueError("finite backend supports h=2..12")
        N=1<<h; domain=set(range(N))
        for g in self.generators:
            if len(g)!=N or set(g)!=domain:raise ValueError("invalid permutation")
        # Orbits are computed independently of the proposed invariant
        seen=set();c=[None]*N;labels=set()
        for x in range(N):
            if x in seen:continue
            orb={x};todo=[x]
            while todo:
                t=todo.pop()
                for g in self.generators:
                    u=g[t]
                    if u not in orb:orb.add(u);todo.append(u)
            label=self.invariant(x)
            if label in labels or any(self.invariant(t)!=label for t in orb):
                raise ValueError("incomplete or non-invariant label")
            labels.add(label)
            k=self.representative(frozenset(orb))
            if k not in orb:raise ValueError("bad section")
            for t in orb:c[t]=k
            seen.update(orb)
        gates=[]
        for x,y in enumerate(c):
            flip=[(j,) for j in range(h) if not x>>j&1]
            path=[];u=0
            for j in range(1,h):
                path.append((u,j,2*h+j-1));u=2*h+j-1
            gates+=flip+path+[(u,h+j) for j in range(h) if y>>j&1]+path[::-1]+flip[::-1]
        stats=simulate(3*h-1,gates,dict(enumerate(planes(range(N),h))),
                       dict(enumerate(planes(c,h),h)),N)
        assert stats[:4]==(3*h-1,h*N,sum(x.bit_count() for x in c),2*(h-1)*N)
        return c,gates,stats

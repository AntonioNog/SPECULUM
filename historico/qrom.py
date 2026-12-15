"""Audit a generic classical word table with both load and unload."""
def lookup(h,rows,b):
    assert len(rows)==1<<h and h>=1
    G=[]
    for i,value in enumerate(rows):
        assert 0<=value<1<<b
        flip=[(j,) for j in range(h) if not ((i>>j)&1)]
        ladder=[]
        ctrl=0
        for j in range(1,h):
            anc=h+b+j-1
            ladder.append((ctrl,j,anc))
            ctrl=anc
        G+=flip+ladder+[(ctrl,h+j) for j in range(b) if value>>j&1]+ladder[::-1]+flip[::-1]
    return G
def test(h):
    b=9
    table=[(i*137+3)%(1<<b) for i in range(1<<h)]
    G=lookup(h,table,b)
    cost=2*sum(len(g)==3 for g in G)
    assert cost==4*(h-1)*2**h
    for a,value in enumerate(table):
        v=a
        for seq,target in [(G,a+(value<<h)),(G[::-1],a)]:
            for g in seq:
                if all((v>>i)&1 for i in g[:-1]):v ^= 1<<g[-1]
            assert v==target
    print(h,len(table),cost,h-1)
if __name__=='__main__':
    for h in range(1,7):test(h)

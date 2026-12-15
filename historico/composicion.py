"""Independent lattice test for primitive positive definite reduced input forms."""
from math import gcd,isqrt
from itertools import product,combinations
def bez(a,b):
    if b==0:return abs(a),1 if a>0 else -1,0
    g,u,v=bez(b,a%b)
    return g,v,u-(a//b)*v
def raw(f,g,D):
    a,b,c=f; A,B,C=g
    s=(b+B)//2;t=(B-b)//2
    h,i,j=bez(a,A)
    d,q,z=bez(h,s);u,v=q*i,q*j
    assert d==u*a+v*A+z*s==gcd(a,A,s)
    L=(a//d)*(A//d)
    assert (u*a*t-z*a*c)%d==0
    k=(u*a*t-z*a*c)//d
    H=b+2*k
    assert (H*H-D)%(4*L)==0
    J=(H*H-D)//(4*L)
    assert gcd(L,H,J)==1
    # lattice basis in (1,theta1). Check both inclusion and equality of index.
    cols=[(a*A,0),(-a*t,a),(0,A),(-a*c,-s)]
    assert all(x%d==y%d==0 and (x+k*y)%(L*d)==0 for x,y in cols)
    assert gcd(*(x*Y-y*X for (x,y),(X,Y) in combinations(cols,2)))==L*d*d
    return d
if __name__=='__main__':
    count=common=even=odd=0
    for D in range(-512,0):
        forms=[]
        for a in range(1,isqrt((-D)//3)+1):
            for b in range(1-a,a+1):
                c,r=divmod(b*b-D,4*a)
                if r or c<a or (a==c and b<0) or gcd(a,b,c)>1:continue
                forms.append((a,b,c))
        for f,g in product(forms,repeat=2):
            d=raw(f,g,D)
            count+=1;common+=d>1;even+=d%2==0;odd+=d>1 and d%2==1
    print('pairs common even odd_gt_1',count,common,even,odd)

"""Tiles for search.rs: python3 tiles.py N spec out.   Rectangles in rows; all points in lattice coordinates (u,v) = u(1,0)+v(1/2,sqrt3/2),
squared length u^2+uv+v^2, periods Z^2.  Everything that matters is checked in fractions in cover()."""
import sys
from fractions import Fraction as Q
from itertools import product
def cross(a,b): return a[0]*b[1]-a[1]*b[0]
def sub(a,b): return (a[0]-b[0],a[1]-b[1])
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def dot(a,b): return a[0]*b[0]+a[1]*b[1]                       # plain pairing with an edge normal, no lengths
def q2(a): return a[0]*a[0]+a[0]*a[1]+a[1]*a[1]                # squared length
def mod1(p): return (p[0]%1,p[1]%1)
def brick(a,b,sh):
    """b rows of a rectangles, 1/a wide and sqrt3/(2b) high in the plane; odd rows shifted by sh/a.  Corner (X,v) has u=X-v/2."""
    x,y=Q(1,2*a),Q(1,2*b); H=[(X-v/2,v) for X,v in ((-x,-y),(x,-y),(x,y),(-x,y))]
    cen=[mod1((Q(i,a)+Q(sh)*(j%2)/a-Q(j,2*b),Q(j,b))) for j in range(b) for i in range(a)]; cen.sort(key=lambda c:(c!=(0,0),c)); return H,cen
def cover(H,cen,f):
    """Exact: convex tiles, diameter<f, areas add up to 1, interiors pairwise disjoint modulo Z^2 (and each tile from its own translates)
    => the closed tiles cover the torus (their union is closed and has full measure)."""
    n=len(H); assert all(cross(sub(H[(i+1)%n],H[i]),sub(H[(i+2)%n],H[(i+1)%n]))>0 for i in range(n)) and 3<=n<=6 # n<=6 left turns < pi each and angle-sorted about 0
    assert all(cross(H[i],H[(i+1)%n])>0 for i in range(n)) # star-shaped about 0, once around
    assert max(q2(sub(p,q)) for p in H for q in H)<f*f
    assert len(cen)*sum(cross(H[i],H[(i+1)%n]) for i in range(n))/2==1 # areas in units of the torus
    ext=[(max(dot(e,q) for q in H),min(dot(e,q) for q in H),e) for i in range(n) for e in [(H[(i+1)%n][1]-H[i][1],H[i][0]-H[(i+1)%n][0])]]
    ds={sub(c,d) for c in cen for d in cen}
    for d in ds:
        for s in product(range(-2,3),repeat=2):
            w=add(d,s)
            if w!=(0,0): assert any(dot(e,w)>=hi-lo for hi,lo,e in ext),w # separated along an edge normal
    return True
def mm(A,B): return (A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3])
D6=[(1,0,0,1)]
for _ in range(5): D6.append(mm((0,-1,1,1),D6[-1]))            # turns by 60 degrees: e1->e2, e2->e2-e1
D6+=[mm(A,(0,1,1,0)) for A in D6]                              # and the reflection that swaps e1, e2
assert len(set(D6))==12 and all(q2((A[0],A[2]))==1==q2((A[1],A[3])) and q2((A[0]+A[1],A[2]+A[3]))==3 for A in D6)
def perms(H,cen):
    """matrices of D6 that carry the tile set onto itself: list of permutations"""
    out=[]; pos={c:i for i,c in enumerate(cen)}
    for A in D6:
        g=lambda p:(A[0]*p[0]+A[1]*p[1],A[2]*p[0]+A[3]*p[1])
        if {g(q) for q in H}!=set(H): continue
        pi=[pos.get(mod1(g(c))) for c in cen]
        if None in pi: continue
        assert sorted(pi)==list(range(len(cen))) and pi[0]==0
        if pi!=list(range(len(cen))): out.append(pi)
    return out
def write(N,f,H,cen,file):
    P=perms(H,cen); o=[f"{N} {f} {len(cen)} {len(P)}"]
    for c in cen: o.append(f"{len(H)} "+" ".join(repr(float(x)) for q in H for x in add(c,q)))
    o+=[" ".join(map(str,p)) for p in P]; open(file,"w").write("\n".join(o)+"\n"); return len(P)
F={2:"0.57735",3:"0.57735",4:"0.4999999",5:"0.396143",6:"0.377964",7:"0.377964",8:"0.333333",9:"0.333333",10:"0.291797",11:"0.288675",12:"0.288675",14:"0.2520198",15:"0.2499999",17:"0.229699",18:"0.229415",20:"0.218217"}
def spec(w): w=w.split(","); assert w[0]=="brick"; return brick(int(w[1]),int(w[2]),Q(w[3]))
if __name__=="__main__":
    N=int(sys.argv[1]); H,cen=spec(sys.argv[2]); cover(H,cen,Q(F[N])); print("cover ok N=%d %s tiles=%d perms=%d"%(N,sys.argv[2],len(cen),write(N,F[N],H,cen,sys.argv[3])))

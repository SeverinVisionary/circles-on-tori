"""Tiles for search.rs: python3 tiles.py N f T [pick] > tiles.txt.   Hexagons {p,p-u,p-v,-p,u-p,v-p}+l, l in a lattice L of index T over Z^2,
with p = circumcentre of (0,u,v) moved to a coarse rational grid.  Everything that matters is checked in fractions in cover()."""
import sys
from fractions import Fraction as Q
from itertools import product
def cross(a,b): return a[0]*b[1]-a[1]*b[0]
def sub(a,b): return (a[0]-b[0],a[1]-b[1])
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def dot(a,b): return a[0]*b[0]+a[1]*b[1]
def lattices(T):
    for a in range(1,T+1):
        if T%a: continue
        b=T//a                      # rows y = r/b, a points in a row, shift k/T from row to row, b*k/T = integer multiple of 1/a
        for k in range(b): yield a,b,k
def reduced(a,b,k):
    T=a*b; u=(Q(1,a),Q(0)); v=(Q(k,T),Q(1,b))
    while True:
        if dot(u,u)>dot(v,v): u,v=v,u
        m=round(dot(u,v)/dot(u,u)); 
        if m==0: break
        v=(v[0]-m*u[0],v[1]-m*u[1])
    if dot(u,v)<0: v=(-v[0],-v[1])
    if cross(u,v)<0: u,v=v,u
    d=2*cross(u,v); p=((v[1]*dot(u,u)-u[1]*dot(v,v))/d,(u[0]*dot(v,v)-v[0]*dot(u,u))/d)
    return u,v,p
def table(T): return sorted(((4*float(dot(p,p)))**.5,L) for L in lattices(T) for u,v,p in [reduced(*L)])
def mod1(p): return (p[0]%1,p[1]%1)
def build(a,b,k,grid=None):
    u,v,p=reduced(a,b,k)
    if grid: p=(Q(round(p[0]*grid),grid),Q(round(p[1]*grid),grid))
    H=[]
    for q in (p,sub(p,u),sub(p,v),(-p[0],-p[1]),sub(u,p),sub(v,p)):
        if q not in H: H.append(q)
    H.sort(key=lambda q:__import__('math').atan2(q[1],q[0]))
    cen=[mod1((Q(i,a)+Q(j*k,a*b),Q(j,b))) for j in range(b) for i in range(a)]; cen.sort(key=lambda c:(c!=(0,0),c))
    return H,cen
def brick(a,b,sh):
    """a x b rectangles, odd rows shifted by sh/a"""
    x,y=Q(1,2*a),Q(1,2*b); H=[(-x,-y),(x,-y),(x,y),(-x,y)]
    cen=[mod1((Q(i,a)+Q(sh)*(j%2)/a,Q(j,b))) for j in range(b) for i in range(a)]; cen.sort(key=lambda c:(c!=(0,0),c)); return H,cen
def cover(H,cen,f):
    """Exact: convex tiles, diameter<f, areas add up to 1, interiors pairwise disjoint modulo Z^2 (and each tile from its own translates)
    => the closed tiles cover the torus (their union is closed and has full measure)."""
    n=len(H); assert all(cross(sub(H[(i+1)%n],H[i]),sub(H[(i+2)%n],H[(i+1)%n]))>0 for i in range(n)) and 3<=n<=6 # n<=6 left turns < pi each and angle-sorted about 0
    assert all(cross(H[i],H[(i+1)%n])>0 for i in range(n)) # star-shaped about 0, once around
    assert max(dot(sub(p,q),sub(p,q)) for p in H for q in H)<f*f
    assert len(cen)*sum(cross(H[i],H[(i+1)%n]) for i in range(n))/2==1
    ext=[(max(dot(e,q) for q in H),min(dot(e,q) for q in H),e) for i in range(n) for e in [(H[(i+1)%n][1]-H[i][1],H[i][0]-H[(i+1)%n][0])]]
    ds={sub(c,d) for c in cen for d in cen}
    for d in ds:
        for s in product(range(-2,3),repeat=2):
            w=add(d,s)
            if w!=(0,0): assert any(dot(e,w)>=hi-lo for hi,lo,e in ext),w # separated along an edge normal
    return True
D4=[(a,0,0,d) for a in (1,-1) for d in (1,-1)]+[(0,b,c,0) for b in (1,-1) for c in (1,-1)]
def perms(H,cen):
    """matrices of D4 that carry the tile set onto itself: list of permutations"""
    out=[]; pos={c:i for i,c in enumerate(cen)}
    for A in D4:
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
F={5:"0.447213",6:"0.400405",8:"0.366025",9:"0.343723",10:"0.316227",11:"0.305448",12:"0.300462",13:"0.278148",14:"0.276178",15:"0.274873",16:"0.258819",17:"0.245116",18:"0.243049"}
def spec(w):
    w=w.split(","); return brick(int(w[1]),int(w[2]),Q(w[3])) if w[0]=="brick" else build(*map(int,w[1:5]))
if __name__=="__main__":
    if sys.argv[1]!="table": # tiles.py N spec out
        N=int(sys.argv[1]); H,cen=spec(sys.argv[2]); cover(H,cen,Q(F[N])); print("cover ok N=%d %s tiles=%d perms=%d"%(N,sys.argv[2],len(cen),write(N,F[N],H,cen,sys.argv[3]))); sys.exit()
    if sys.argv[1]=="table":
        for N,f in F.items():
            print(N,f,[(T,round(d,4),L) for T in range(N,37) for d,L in table(T)[:1] if d<float(f)][:6])

"""check.py N spec tiles.txt log cert.json : exact verification (fractions only; scipy proposes multipliers).
1 tiles, 2 log completeness, 3 certificate: root, contacts, all other distances, 4 own isolation radius, 5 matching, 5b presence of all images, 6 inequivalence, 7 the numbers of the JSON."""
if not __debug__: raise SystemExit("run without -O: the checks are asserts")
import sys,json,gzip
from fractions import Fraction as Q
from itertools import product
from math import comb,sqrt,floor
import tiles as T
import numpy as np
from scipy.optimize import linprog
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def padd(a,b,c=1): n=max(len(a),len(b)); return trim([(a[i] if i<len(a) else 0)+c*(b[i] if i<len(b) else 0) for i in range(n)])
def pmul(a,b):
    r=[Q(0)]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return trim(r)
def pmod(a,p):
    a=trim(a)
    while len(a)>=len(p):
        c=a[-1]/p[-1]; k=len(a)-len(p); a=trim([x-(c*p[i-k] if i>=k else 0) for i,x in enumerate(a[:-1])])
    return a
def ev(p,t):
    r=Q(0)
    for c in reversed(p): r=r*t+c
    return r
class I: # closed interval with rational ends
    def __init__(s,a,b=None): s.a=Q(a); s.b=Q(a if b is None else b); assert s.a<=s.b
    def __add__(s,o): o=iv(o); return I(s.a+o.a,s.b+o.b)
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o): return s+(-iv(o))
    def __mul__(s,o): o=iv(o); v=[s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b]; return I(min(v),max(v))
    def mag(s): return max(abs(s.a),abs(s.b))
    def sq(s): return I(0 if s.a<=0<=s.b else min(s.a**2,s.b**2),max(s.a**2,s.b**2))
def qi(x,y): return x.sq()+x*y+y.sq()       # squared length in lattice coordinates
def grad(x,y): return (x+x+y,y+y+x)           # derivative of it
def iv(x): return x if isinstance(x,I) else I(x)
def pev(p,t):
    r=I(0)
    for c in reversed(p): r=r*t+c
    return r
def coarse(x,D=10**40): return I(Q(floor(x.a*D),D),Q(-floor(-x.b*D),D))
def packing(c,f):
    p=trim([Q(x) for x in c["p"]]); t0,t1=map(Q,c["t"]); s0,s1=ev(p,t0),ev(p,t1); assert s0*s1<=0
    dp=[k*p[k] for k in range(1,len(p))]; e=pev(dp,I(t0,t1)); assert e.a>0 or e.b<0 # the root is unique in the interval
    while t1-t0>Q(1,10**45):
        m=(t0+t1)/2; v=ev(p,m)
        if v*s0>0: t0=m
        else: t1=m
    t=I(t0,t1); assert ev(p,t0)*ev(p,t1)<=0
    X=[[trim([Q(y) for y in z]) for z in x] for x in c["X"]]; m2=trim([Q(x) for x in c["m2"]]); N=len(X)
    assert pmod([Q(0)],p)==[]; mp=[]            # m2poly(m2(t)) = 0 mod p
    for k in reversed(c["m2poly"]): mp=pmod(padd(pmul(mp,m2),[Q(k)]),p)
    assert mp==[]
    x=[[coarse(pev(z,t)) for z in v] for v in X]; M=coarse(pev(m2,t)); assert f*f<M.a and M.b<(f+Q(1,10**6))**2 and M.b<Q(72,100) # a shift with a coordinate >=2 gives >= 3/4 0.98^2
    assert all(-Q(1,100)<z.a and z.b<Q(101,100) for v in x for z in v)
    con=[tuple(a) for a in c["contacts"]]; assert len(set(con))==len(con); S=set()
    for i,j,a,b in con:
        assert i>j; d=[padd(padd(X[i][k],X[j][k],-1),trim([Q((a,b)[k])])) for k in (0,1)]
        assert pmod(padd(padd(padd(pmul(d[0],d[0]),pmul(d[1],d[1])),pmul(d[0],d[1])),m2,-1),p)==[]; S.add((i,j,a,b))
    for i in range(N):
        for j in range(i):
            for s in product((-1,0,1),repeat=2):
                if (i,j)+s not in S: assert qi(x[i][0]-x[j][0]+s[0],x[i][1]-x[j][1]+s[1]).a>M.b
    W=[(i,j,grad(x[i][0]-x[j][0]+a,x[i][1]-x[j][1]+b)) for i,j,a,b in con]
    return N,x,M,W,(p,t)
def comb_row(N,W,lam): # sum lam_a row_a as interval coefficients of v_{i,k}, i>=1
    g=[[I(0),I(0)] for _ in range(N)]
    for (i,j,w),l in zip(W,lam):
        if l:
            for k in (0,1): g[i][k]=g[i][k]+w[k]*l; g[j][k]=g[j][k]-w[k]*l
    return g
def bound(N,W,lam,i,k,sg): # returns (1-r)/C ; r = sum of |coefficients of sum lam row + sg v_ik| (v_0=0), C=sum c_a lam_a
    g=comb_row(N,W,lam); g[i][k]=g[i][k]+sg; r=sum(z.mag() for v in g[1:] for z in v); C=sum(l*(3 if 0 in (a,b) else 12) for (a,b,_),l in zip(W,lam)); return (1-r)/C if r<1 else Q(0),r
def isolation(N,W):
    """Own bound.  With v_0=0, V=max|v_ik| in lattice coordinates, row = grad(w).(v_i-v_j): a contact gives row >= -|v_i-v_j|^2 >= -c V^2, c=12 in general
    (x^2+xy+y^2<=3 max(|x|,|y|)^2 with entries <=2V) and c=3 if one end is point 0 (entries <=V).  sg*v_ik = -sum lam row + rho <= C V^2 + r V.  At the coordinate with sg*v_ik=V: V=0 or V>=(1-r)/C.
    The multipliers minimise C (float LP, then rounded to fractions; the rounding error is in r)."""
    A=np.zeros((2*N,len(W)))
    for a,(i,j,w) in enumerate(W):
        for k in (0,1): A[2*i+k,a]+=float(w[k].a); A[2*j+k,a]-=float(w[k].a)
    c=[3 if 0 in (i,j) else 12 for i,j,_ in W]; R=Q(1)
    for i in range(1,N):
        for k in (0,1):
            for sg in (1,-1):
                b=np.zeros(2*N); b[2*i+k]=-sg; s=linprog(c,A_eq=A[2:],b_eq=b[2:],bounds=(0,None),method="highs"); assert s.status==0,(i,k,sg,s.message)
                q,_=bound(N,W,[Q(max(0,floor(z*2**60)),2**60) if z>1e-12 else Q(0) for z in map(float,s.x)],i,k,sg); R=min(R,q)
    assert R>0; return R
def json_numbers(N,W,c,pt): # the JSON's own multipliers (with the text's bound (1-r)/(12 Lambda)) and stress
    todo={(i,k,s) for i in range(1,N) for k in (0,1) for s in (1,-1)}; R=Q(1)
    for m in c["multipliers"]:
        lam=[Q(m.get(str(a),0)) for a in range(len(W))]; assert min(lam)>=0; g=comb_row(N,W,lam); i,k=max(((i,k) for i in range(1,N) for k in (0,1)),key=lambda z:g[z[0]][z[1]].mag()); s=-1 if g[i][k].a>0 else 1
        r=bound(N,W,lam,i,k,s)[1]; assert r<1; todo.discard((i,k,s)); R=min(R,(1-r)/(12*sum(lam)))
    p,t=pt; st=[trim([Q(z) for z in w]) for w in c["stress"]]; X=[[[Q(y) for y in z] for z in x] for x in c["X"]]; g=[[[],[]] for _ in range(N)]
    for (i,j,a,b),w in zip(c["contacts"],st):
        for k in (0,1): d=pmul(w,padd(padd(X[i][k],X[j][k],-1),trim([Q((a,b)[k])]))); g[i][k]=padd(g[i][k],d); g[j][k]=padd(g[j][k],d,-1)
    return R,not todo,all(pmod(z,p)==[] for v in g for z in v) and all(pev(w,t).a>0 for w in st)
def act(A,v): return (v[0]*A[0]+v[1]*A[1],v[0]*A[2]+v[1]*A[3])
def inv(A): d=A[0]*A[3]-A[1]*A[2]; assert d in (1,-1); return (A[3]*d,-A[1]*d,-A[2]*d,A[0]*d)
def match(B,P,fl): # B: list of boxes (Fractions x0 x1 y0 y1); returns packing index, max deviation
    N=len(B); mid=np.array([[float(b[0]+b[1])/2,float(b[2]+b[3])/2] for b in B])
    for n,(R,x) in enumerate(P):
        for A in T.D6:
            q=(fl[n]-fl[n][0])@np.array([[A[0],A[2]],[A[1],A[3]]],float)
            for e in range(N): # point 0 of the packing in box e
                D=mid[None]-mid[e]-q[:,None]; D-=np.round(D); D=abs(D).max(2); b=D.argmin(1)
                if D[range(N),b].max()>float(R) or len(set(b))<N or b[0]!=e: continue
                dev=Q(0)
                for i in range(1,N):
                    w=act(A,(x[i][0]-x[0][0],x[i][1]-x[0][1]))
                    z=[I(B[b[i]][2*k],B[b[i]][2*k+1])-I(B[e][2*k],B[e][2*k+1])-w[k] for k in (0,1)]; z=[t-round((t.a+t.b)/2) for t in z]
                    dev=max([dev]+[t.mag() for t in act(inv(A),[iv(t) for t in z])]) # turned back: the matrices do not keep the maximum norm
                if dev<R: return n,dev
    return None
def inequivalent(N,x,y):
    for A in T.D6:
        for a in range(N):
            ok=False
            for i in range(1,N):
                w=act(A,(x[i][0]-x[0][0],x[i][1]-x[0][1])); far=True
                for j in range(N):
                    near=True
                    for k in (0,1):
                        z=w[k]-(y[j][k]-y[a][k]); z=z-round((z.a+z.b)/2)
                        if z.a>0 or z.b<0: near=False
                    if near: far=False; break
                if far: ok=True; break
            if not ok: return False
    return True
def presence(N,cen,H,P,K,lv):
    """Every image (g, point a at 0) of every listed packing, with every way to assign its points to closed tiles one to one, whose tile set is the
    largest among its images, must lie in a logged box list of that tile set.  Returns (number of such assignments, number missing)."""
    eps=Q(1,10**30); nh=len(H); E=[(H[i],(H[(i+1)%nh][0]-H[i][0],H[(i+1)%nh][1]-H[i][1])) for i in range(nh)]; done=set(); cnt=miss=0
    for _,x,_,_,_ in K:
        for A in T.D6:
            for a in range(N):
                z=[act(A,((p[0].a+p[0].b)/2-(x[a][0].a+x[a][0].b)/2,(p[1].a+p[1].b)/2-(x[a][1].a+x[a][1].b)/2)) for i,p in enumerate(x) if i!=a]; op=[]
                for q in z:
                    o=[]
                    for t in range(1,len(cen)):
                        w=(q[0]-cen[t][0],q[1]-cen[t][1]); w=(w[0]-floor(w[0]+Q(1,2)),w[1]-floor(w[1]+Q(1,2)))
                        for s in product((-1,0,1),repeat=2):
                            y=(w[0]+s[0],w[1]+s[1])
                            if abs(y[0])<Q(1,2)+eps and abs(y[1])<Q(1,2)+eps and all(T.cross(e,(y[0]-h[0],y[1]-h[1]))>=-eps for h,e in E): o.append((t,(y[0]+cen[t][0],y[1]+cen[t][1])))
                    op.append(sorted(set(o)))
                st=[({0:(Q(0),Q(0))})]
                for o in sorted(op,key=len): st=[{**d,t:y} for d in st for t,y in o if t not in d]
                for d in st:
                    m=sum(1<<t for t in d); 
                    if any(sum(1<<p[t] for t in d)>m for p in P): continue
                    key=tuple(sorted((t,round(y[0]*10**12),round(y[1]*10**12)) for t,y in d.items()))
                    if key in done: continue
                    done.add(key); cnt+=1; ts=sorted(d)
                    if not any(all(b[0]<=d[t][0]<=b[1] and b[2]<=d[t][1]<=b[3] for t,b in zip(ts,B)) for B in lv.get(m,[])): miss+=1
    return cnt,miss
def main(N,spec,tf,log,cert,full=True):
    f=Q(T.F[N]); H,cen=T.spec(spec); T.cover(H,cen,f); P=T.perms(H,cen); import tempfile,os
    with tempfile.NamedTemporaryFile() as h: T.write(N,T.F[N],H,cen,h.name); assert open(h.name).read()==open(tf).read(),"tile file"
    L=(gzip.open(log,"rt") if log.endswith("gz") else open(log)).read().split("\n"); assert L[-2:]==["END",""]; hd=dict(z.split("=") for z in L[0].split())
    nt=len(cen); assert hd["f"]==T.F[N] and int(hd["tiles"])==nt and int(hd["N"])==N and int(hd["perms"])==len(P); assert int(hd["dropped"])+int(hd["kept"])==comb(nt-1,N-1)==int(hd["subsets"]) and hd["count_ok"]=="true"
    pat={}; lv=[]; by={}
    for l in L[1:-2]:
        w=l.split()
        if w[0]=="P":
            m=int(w[1]); assert w[4]=="done" and m not in pat and m&1 and bin(m).count("1")==N; pat[m]=int(w[3])
            on=[t for t in range(nt) if m>>t&1]; assert all(sum(1<<p[t] for t in on)<=m for p in P)
        else:
            m=int(w[1]); assert [int(z) for z in w[3::5]]==[t for t in range(nt) if m>>t&1]; pat[m]-=1; lv.append([[Q(z) for z in w[k:k+4]] for k in range(4,len(w),5)]); assert len(lv[-1])==N; by.setdefault(m,[]).append(lv[-1])
    assert len(pat)==int(hd["open"])==int(hd["kept"])-int(hd["sym_skipped"]) and not any(pat.values()) and len(lv)==int(hd["leaves"])
    C=json.load(open(cert))["packings"]; K=[packing(c,f) for c in C]; assert all(k[0]==N for k in K)
    assert len({(tuple(map(str,c["p"])),tuple(c["t"]),tuple(c["m2"])) for c in C})==1 # same root, same m
    Rs=[isolation(N,k[3]) for k in K]; js=[json_numbers(N,k[3],c,k[4]) for k,c in zip(K,C)]
    for a in range(len(K)):
        for b in range(a): assert inequivalent(N,K[a][1],K[b][1])
    PP=[(R,k[1]) for R,k in zip(Rs,K)]; fl=[np.array([[float(z.a) for z in v] for v in k[1]]) for k in K]; hit=[0]*len(K); un=0; md=Q(0)
    for B in lv:
        r=match(B,PP,fl)
        if r is None: un+=1
        else: hit[r[0]]+=1; md=max(md,r[1])
    pc,pm=presence(N,cen,H,P,K,by)
    print(f"N={N} m={float(K[0][2].a)**.5:.10f} contacts={[len(k[3]) for k in K]} tiles={nt} open={len(pat)} boxes={len(lv)} UNMATCHED={un} per_packing={hit} images={pc} MISSING={pm} max_dev={float(md):.6f} R={[round(float(r),5) for r in Rs]} | json: R={[round(float(j[0]),5) for j in js]} multipliers={all(j[1] for j in js)} stress={all(j[2] for j in js)}")
    ok=un==0 and all(hit) and pc>0 and pm==0; print("RESULT",N,"OK" if ok else "FAIL"); return ok
if __name__=="__main__": sys.exit(0 if main(int(sys.argv[1]),*sys.argv[2:6]) else 1)

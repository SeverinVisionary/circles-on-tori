"""controls.py searchbinary workdir certdir : (1) f above the optimum, (2) planted defects, (3) valid sets are never lost.  Prints a compact log."""
import sys,subprocess,random,json
from concurrent.futures import ThreadPoolExecutor
from math import hypot
from fractions import Fraction as Q
import tiles as T, check as K
B,W,C=sys.argv[1:4]; NEW=sys.argv[4:] # sizes given: only the parts without a full search (deleted lines, tracked sets), for these sizes
SP=dict(l.split()[:2] for l in open("cases.txt")); SM=dict((l.split()[0],l.split()[2]) for l in open("cases.txt"))
if NEW: SP={n:SP[n] for n in NEW}
def run(n,out,*a): return subprocess.run([B,f"{W}/t{n}.txt",out,*a],capture_output=True,text=True)
def field(s,k): return s.split(k+"=")[1].split()[0]
print("(1) f = optimum + 2e-6, boxes 1e-5: nothing may remain")
for n,m in () if NEW else (("5",.3961434957),("6",.3779644731),("8",.3333333334),("10",.2917975060),("11",.2886751346),("14",.2520198214),("15",.2500000001)):
    f="%.7f"%(m+2.1e-6); s=run(n,"-","f="+f,"small=1e-5","budget=1000000").stdout; ok=field(s,"leaves")=="0" and field(s,"count_ok")=="true" and field(s,"unfinished")=="0"; print(" N",n,"f",f,"open",field(s,"open"),"treenodes",field(s,"treenodes"),"leaves",field(s,"leaves"),"PASS" if ok else "FAIL")
print("(2) planted defects: the check must fail")
def verdict(n,log,cert):
    r=subprocess.run([sys.executable,"check.py",n,SP[n],f"{W}/t{n}.txt",log,cert],capture_output=True,text=True); return "accepted: FAIL" if r.returncode==0 else "rejected: PASS ("+(r.stdout+r.stderr).strip().split("\n")[-1][:60]+")"
for n in NEW or ("8","10","11"):
    cert=f"{C}/n{n}.json"
    for d,name in () if NEW else ((1,"forbidden distance 0.001 too large in the cuts"),(2,"linear rows 0.01 too strong"),(3,"one tile left out")):
        s=run(n,W+"/bad","small="+SM[n],f"defect={d}").stdout; print(" N",n,name,": leaves",field(s,"leaves"),"count_ok",field(s,"count_ok"),verdict(n,W+"/bad",cert))
    L=open(f"{W}/o{n}.txt").read().split("\n"); i=next(i for i,l in enumerate(L) if l[:1]=="L"); open(W+"/bad","w").write("\n".join(L[:i]+L[i+1:])); print(" N",n,"one box line deleted from the log:",verdict(n,W+"/bad",cert))
    c=json.load(open(cert)); c["packings"][0]["contacts"].pop(); json.dump(c,open(W+"/badc","w")); print(" N",n,"one contact deleted from the certificate:",verdict(n,f"{W}/o{n}.txt",W+"/badc"))
print("(3) tracked valid sets")
random.seed(7)
def near(a,b): return min(((x,y) for r in (-1,0,1) for s in (-1,0,1) for x,y in [((a[0]-b[0]+.5)%1-.5+r,(a[1]-b[1]+.5)%1-.5+s)]),key=lambda d:T.q2(d))
def mind(z): return min(T.q2(near(a,b)) for i,a in enumerate(z) for b in z[:i])**.5
def one(a):
    i,n,z,f,small=a; h=f"{W}/z{i}"; open(h,"w").write(" ".join(repr(x) for p in z for x in p)); r=run(n,"-","track="+h,"f="+repr(f),"small="+small,"threads=1","budget=100000"); return "clash" if "tile clash" in r.stderr else "ok" if "TRACKED ok" in r.stdout and field(r.stdout,"unfinished")=="0" and field(r.stdout,"leaves")=="1" else "LOST "+r.stdout[:80]+r.stderr[-200:]
jobs=[]; k=0
for n in SP:
    N=int(n); Ps=[K.packing(c,Q(T.F[N]))[1] for c in json.load(open(f"{C}/n{n}.json"))["packings"]]; Ps=[[[float(z.a) for z in v] for v in x] for x in Ps]
    for t in range(120):
        k+=1; x=random.choice(Ps); A=random.choice(T.D6); a=x[random.randrange(N)]; e=0 if t<40 else 10**random.uniform(-5,-1.5)
        z=[K.act(A,(p[0]-a[0],p[1]-a[1])) for p in x]
        if t>=100: # random dense set: random start, repeated push-apart
            z=[[random.random(),random.random()] for _ in x]
            for it in range(400):
                for i in range(N):
                    for j in range(i):
                        d=near(z[i],z[j]); l=T.q2(d)**.5+1e-12; g=max(0,float(T.F[N])*.99-l)/l*.5
                        for c in (0,1): z[i][c]+=d[c]*g; z[j][c]-=d[c]*g
        z=[[p[0]+random.uniform(-e,e)*(t<100),p[1]+random.uniform(-e,e)*(t<100)] for p in z]; o=min(z,key=lambda p:T.q2(near(p,(0,0)))); z=[[(p[0]-o[0])%1,(p[1]-o[1])%1] for p in [o]+[q for q in z if q is not o]]
        jobs.append((k,n,z,float(T.F[N]) if t<40 else mind(z)-1e-7,SM[n] if t<40 else "0.02"))
with ThreadPoolExecutor(3) as ex: R=list(ex.map(one,jobs))
for n in SP:
    r=[x for x,j in zip(R,jobs) if j[1]==n]; b=[x for x in r if x[:4]=="LOST"]; print(" N",n,"sets",len(r),"followed to a leaf",r.count("ok"),"two points in one tile (set not usable below the tile diameter)",r.count("clash"),"lost",len(b),"PASS" if not b else "FAIL "+b[0])
print("(4) the tracking of (3) does react to the defects (losses expected)")
def bad(a):
    i,d,f,small,n=a; r=run(n,"-",f"track={W}/z{i}","f="+repr(f),"small="+small,"threads=1","budget=100000",f"defect={d}"); return "LOST" in r.stdout
for d in (1,2):
    J=[(j[0],d,j[3],j[4],j[1]) for j in jobs if NEW or j[1] in ("8","10","11","14","15")]
    with ThreadPoolExecutor(3) as ex: r=list(ex.map(bad,J))
    print(" defect",d,"sets",len(J),"lost",sum(r),"PASS" if sum(r) else "FAIL")

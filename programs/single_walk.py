"""One walk through the whole tree of tile patterns, in one process, not sliced, for every case of the torus paper; then: is every open pattern
of this walk finished in the stored logs?  This removes the assumption that all slices of a sliced search number their cells (or finished patterns) alike.

The engine is the stored one.  Two things are changed in a copy: after the walk it writes the list of open patterns and stops; nothing else.
usage: single_walk.py <work folder> <case> ...      cases: sq9 ... sq18, tri8, tri10, tri11, tri14, tri15, tri17, tri18, tri20"""
import sys, os, re, glob, gzip, math, subprocess, time, hashlib
SRC, W = os.path.dirname(os.path.abspath(__file__)), sys.argv[1]; NEW = {"sq17", "sq18", "tri17", "tri18", "tri20"}
A = '  std::mt19937_64 g(20261224);'
DUMP = '  { FILE* d = fopen(v[4], "w"); for (u64 o : open_) fprintf(d, "%lu\\n", o); fclose(d); printf("WALK covered %lu open %zu\\n", covered, open_.size()); return 0; }\n'
def folder(case):
    k = "tri" if case.startswith("tri") else "sq"
    if case in NEW: r = os.path.join(SRC, "larger"); return os.path.join(r, k, "engine"), os.path.join(r, "results/first", case)
    r = os.path.join(SRC, "triangular_2_15" if k == "tri" else "square_5_16"); return os.path.join(r, "engine"), os.path.join(r, "results/logs")
for case in sys.argv[2:]:
    eng, logs = folder(case); N = int(re.sub(r"\D", "", case)); d = os.path.join(W, case); os.makedirs(d, exist_ok=True)
    subprocess.run(["sha256sum", "-c", "--quiet", "SHA256SUMS"], cwd=eng, check=True)
    src = open(os.path.join(eng, "torus.cpp")).read(); assert src.count(A) == 1
    open(os.path.join(d, "walk.cpp"), "w").write(src.replace(A, DUMP + A))
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-w", "-I", eng, "-o", os.path.join(d, "walk"), os.path.join(d, "walk.cpp")], check=True)
    runs = {}                                              # (tiles) -> log files; square 9 has two runs with different tiles
    for f in glob.glob(os.path.join(logs, f"n{N}_t*of*.log*")): runs.setdefault(int(re.search(r"_t(\d+)_", f).group(1)), []).append(f)
    for T, files in sorted(runs.items()):
        heads = set(); done = []; slices = set()
        for f in files:
            with (gzip.open(f, "rt") if f.endswith(".gz") else open(f)) as g:
                for l in g:
                    if l[0] == "H": h = dict(x.split("=") for x in l.split()[1:]); heads.add((h["N"], h["f"], h["T"], h["P"], h["mut"])); slices.add(h["slice"])
                    elif l[0] == "D": done.append(int(l.split()[2]))
        assert len(heads) == 1 and {len(files)} == {int(s.split("/")[1]) for s in slices} and len(slices) == len(files)
        (n, f, t, P, mut), = heads; assert int(n) == N and int(t) == T and mut == "0"; t0 = time.time(); o = os.path.join(d, f"open{T}.txt")
        env = {k: v for k, v in os.environ.items() if k not in ("MUT", "PAT", "WIDE")}; env.update(WLP="0.12" if case in NEW else "0.2", SPL="17", BUD="400000")
        out = subprocess.run([os.path.join(d, "walk"), n, f, os.path.join(logs, f"t{T}.txt"), o, "0/1"], env=env, capture_output=True, text=True, check=True).stdout.split()
        cov, op = int(out[2]), int(out[4]); walk = [int(x) for x in open(o)]; sw, sd = set(walk), set(done)
        ok = cov == math.comb(T - 1, N - 1) and len(sw) == len(walk) == op and len(sd) == len(done) and sw <= sd
        print(f"{case}: f = {f}, {T} tiles, one walk covers {cov} of C({T-1},{N-1}) = {math.comb(T-1, N-1)} patterns, open {op}; finished in the logs {len(done)} in {len(files)} slices; "
              f"open but not finished {len(sw - sd)}, finished but not open {len(sd - sw)}; list sha256 {hashlib.sha256(open(o, 'rb').read()).hexdigest()[:16]}; {'OK' if ok else 'FAILED'}; {time.time() - t0:.0f} s", flush=True)

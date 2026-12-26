"""merge.py out part...   joins the outputs of slices 0/m .. m-1/m of the second program (search.rs slice=i/m) into one log for check.py.
Part files must be named *_<i>of<m>.txt.  Only adds counters; check.py then demands dropped+kept = subsets, every pattern once, every box matched."""
import sys, re
SAME = ('N', 'f', 'tiles', 'perms', 'subsets'); ADD = ('dropped', 'kept', 'sym_skipped', 'open', 'unfinished', 'leaves', 'nodes', 'treenodes', 'lps', 'lpkill')
out, parts = sys.argv[1], sys.argv[2:]; got = {}; pat = []; lv = []; H = None; tot = {}; cpu = 0.0
for p in parts:
    i, m = map(int, re.search(r'_(\d+)of(\d+)\.txt$', p).groups()); L = open(p).read().split('\n'); assert L[-2:] == ['END', ''], p+' is cut off'
    h = dict(x.split('=') for x in L[0].split()); H = H or (h, m); assert m == H[1] and all(h[k] == H[0][k] for k in SAME) and i not in got, p; got[i] = 1
    for k in ADD: tot[k] = tot.get(k, 0)+int(h[k])
    cpu += float(h['cpu']); pat += [l for l in L[1:-2] if l[0] == 'P']; lv += [l for l in L[1:-2] if l[0] == 'L']; assert all(l[0] in 'PL' for l in L[1:-2]) and sum(l[0] == 'P' for l in L[1:-2]) == int(h['open'])
assert sorted(got) == list(range(H[1])), 'slices missing'; full = tot['dropped']+tot['kept'] == int(H[0]['subsets'])
key = lambda l: int(l.split()[1]); pat.sort(key=key); lv.sort(key=key)
head = ' '.join(f'{k}={H[0][k]}' for k in SAME)+' '+' '.join(f'{k}={tot[k]}' for k in ADD)+f' count_ok={"true" if full else "false"} cpu={cpu:.1f} slices={H[1]}'
open(out, 'w').write('\n'.join([head]+pat+lv+['END', ''])); print(head)

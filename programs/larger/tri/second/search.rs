// Second search program: point sets on the triangular torus (periods (1,0) and (1/2,sqrt3/2)) with all distances >= f.
// Works in ordinary orthogonal coordinates.  Files (tiles, track, boxes of the log) use lattice coordinates (u,v) = u(1,0)+v(1/2,sqrt3/2); cart() converts.
// Regions are f64 polygons.  Invariant (I): for every region with stored vertices p_0..p_{n-1} there are exact points p*_i,
// |p_i-p*_i| <= clips*2^-48, in weakly convex position in this cyclic order, and the packing point lies in conv(p*).
// clips <= 5*10^4 is asserted, so the error is < 2*10^-10 per region; every decision keeps a margin of >= 10^-9.
// README.md has the proofs of the four steps (clip, split, linear refutation, linear shrink).
use std::sync::{atomic::{AtomicUsize, Ordering::*}, Mutex};
use std::{env, fs, thread, time::Instant};
type P = [f64; 2];
const M: usize = 20;
const MAR: f64 = 1e-9;
#[derive(Clone, Copy)]
struct Reg { n: usize, clips: u32, p: [P; M] }
#[inline] fn d2(a: P, b: P) -> f64 { let x = a[0] - b[0]; let y = a[1] - b[1]; x * x + y * y }
#[inline] fn dot(a: P, b: P) -> f64 { a[0] * b[0] + a[1] * b[1] }
const H3: f64 = 0.866025403784438646763723170752936183; // sqrt3/2
fn cart(a: P) -> P { [a[0] + a[1] / 2., a[1] * H3] }
fn add(a: P, b: P) -> P { [a[0] + b[0], a[1] + b[1]] }
fn lerp(u: P, a: P, t: f64) -> P { [u[0] + t * (a[0] - u[0]), u[1] + t * (a[1] - u[1])] }
impl Reg {
    fn v(&self) -> &[P] { &self.p[..self.n] }
    fn sup(&self, g: P) -> f64 { self.v().iter().map(|&q| dot(g, q)).fold(f64::MIN, f64::max) }
    fn bx(&self) -> [f64; 4] { [-self.sup([-1., 0.]), self.sup([1., 0.]), -self.sup([0., -1.]), self.sup([0., 1.])] }
    fn lbx(&self) -> [f64; 4] { let (u, v) = ([1., -0.5 / H3], [0., 1. / H3]); let m = |g: P| [-g[0], -g[1]]; [-self.sup(m(u)), self.sup(u), -self.sup(m(v)), self.sup(v)] } // range of the lattice coordinates
    fn diam2(&self) -> f64 { let mut m = 0.; for i in 0..self.n { for j in 0..i { m = f64::max(m, d2(self.p[i], self.p[j])) } } m }
    fn mid(&self) -> P { let b = self.bx(); [(b[0] + b[1]) / 2., (b[2] + b[3]) / 2.] }
    fn has(&self, z: P) -> bool { // only for the tracking control: z in polygon up to 1e-8
        let v = self.v(); let n = v.len();
        for i in 0..n { let (a, b) = (v[i], v[(i + 1) % n]); let l = d2(a, b).sqrt();
            if l > 1e-7 && (b[0] - a[0]) * (z[1] - a[1]) - (b[1] - a[1]) * (z[0] - a[0]) < -1e-8 * l.max(1e-3) * 10. { return false } }
        let b = self.bx(); z[0] > b[0] - 1e-8 && z[0] < b[1] + 1e-8 && z[1] > b[2] - 1e-8 && z[1] < b[3] + 1e-8 }
}
enum Cut { No, Dead, Yes }
// Remove from r the parts conv(X,a..b,Y), for maximal runs a..b of vertices in the convex set {dead}; X on [u,a], Y on [b,w], both dead.
fn clip(r: &mut Reg, dead: &dyn Fn(P) -> bool, par: &dyn Fn(P, P) -> f64, minmove: f64) -> Cut {
    let n = r.n; let mut dd = [false; M]; let mut c = 0;
    for i in 0..n { dd[i] = dead(r.p[i]); c += dd[i] as usize }
    if c == 0 { return Cut::No } if c == n { return Cut::Dead }
    let end = |u: P, a: P| -> P { let mut t = par(u, a); for _ in 0..2 { t += 1e-10 + 1e-9 * t; if t >= 1. || t.is_nan() { return a } if t < 0. { t = 0. } let x = lerp(u, a, t); if dead(x) { return x } t += 1e-7 } a };
    let st = (0..n).find(|&i| !dd[i]).unwrap(); let mut out: [P; 2 * M] = [[0.; 2]; 2 * M]; let mut m = 0; let mut mv = 0f64; let mut k = 0;
    while k < n { let i = (st + k) % n; if !dd[i] { out[m] = r.p[i]; m += 1; k += 1; continue }
        let mut l = k; while l + 1 < n && dd[(st + l + 1) % n] { l += 1 }
        let (u, a, b, w) = (r.p[(i + n - 1) % n], r.p[i], r.p[(st + l) % n], r.p[(st + l + 1) % n]);
        let (x, y) = (end(u, a), end(w, b));
        let g = d2(x, a).max(d2(y, b)); // progress measure
        if g < minmove * minmove && l == k { out[m] = a; m += 1 } // keep the run: always allowed
        else if l == k && d2(x, a).min(d2(y, b)) < 1e-18 { out[m] = a; m += 1 } // sliver
        else { mv = mv.max(g); out[m] = x; out[m + 1] = y; m += 2 }
        k = l + 1 }
    if mv == 0. || m > M { return Cut::No }
    r.n = m; r.p[..m].copy_from_slice(&out[..m]); r.clips += 1; assert!(r.clips < 50000, "error budget");
    Cut::Yes
}
struct Cfg { n: usize, t: usize, f: f64, d: f64, dsq: f64, tiles: Vec<Reg>, near: Vec<Vec<(usize, P)>>, perms: Vec<Vec<usize>>, small: f64, budget: u64, defect: u32, track: Option<Vec<Option<P>>> }
#[derive(Default, Clone)]
struct Stat { drop: u128, kept: u128, sym: u128, nodes: u64, tree: u64, lps: u64, lpkill: u64, maxtree: u64 }
struct Leaf { mask: u64, kind: char, b: Vec<(usize, [f64; 4])> }
struct W<'a> { c: &'a Cfg, s: Stat, leaves: Vec<Leaf>, log: Vec<(u64, u64, usize, bool)> }
fn binom(n: usize, k: usize) -> u128 { if k > n { return 0 } let mut r = 1u128; for i in 0..k { r = r * (n - i) as u128 / (i + 1) as u128 } r }
fn against(c: &Cfg, q: &Reg, s: P, r: &mut Reg, mm: f64) -> Cut { // clip r by region q+s
    let mut v = [[0.; 2]; M]; for i in 0..q.n { v[i] = add(q.p[i], s) } let v = &v[..q.n]; let ds = c.dsq;
    clip(r, &|p| v.iter().all(|&w| d2(p, w) <= ds), &|u, a| { let e = [a[0] - u[0], a[1] - u[1]]; let l = dot(e, e); let mut t = 0f64;
        for &w in v { let g = [u[0] - w[0], u[1] - w[1]]; let b = dot(e, g); let k = dot(g, g) - ds; if k > 0. { t = t.max((-b - (b * b - l * k).max(0.).sqrt()) / l) } } t }, mm)
}
#[derive(Clone)]
struct St { r: Vec<Reg>, st: Vec<u8> } // 0 out, 1 undecided, 2 in
impl<'a> W<'a> {
    fn lost(&self, s: &St, why: &str) { if let Some(z) = &self.c.track { for t in 0..self.c.t { if s.st[t] == 2 { if let Some(p) = z[t] { if !s.r[t].has(p) { println!("LOST {} {}", why, t); std::process::exit(3) } } } } } }
    // propagate from the queue; false = an "in" region died.  Undecided regions that die are reported in `gone`.
    fn prop(&self, s: &mut St, mut q: Vec<usize>, mm: f64, gone: &mut Vec<usize>) -> bool {
        let c = self.c; let mut inq = vec![false; c.t]; for &t in &q { inq[t] = true } let mut h = 0; let mut steps = 0;
        while h < q.len() { let t = q[h]; h += 1; inq[t] = false; if s.st[t] != 2 { continue } let src = s.r[t]; steps += 1; if steps > 600 { break }
            for &(j, sh) in &c.near[t] { if s.st[j] == 0 || s.r[j].n == 0 { continue }
                match against(c, &src, sh, &mut s.r[j], mm) { Cut::No => {}, Cut::Dead => { if s.st[j] == 2 { return false } s.st[j] = 0; gone.push(j) }
                    Cut::Yes => if s.st[j] == 2 && !inq[j] { inq[j] = true; q.push(j) } } } }
        true }
    fn dfs(&mut self, mut s: St, k: usize, mut und: usize, new: Vec<usize>) { // k chosen, und undecided
        let c = self.c; let need = c.n - k; self.s.nodes += 1; let mut gone = vec![];
        let ok = self.prop(&mut s, new, 0.01, &mut gone);
        for &g in &gone { if need > 0 { self.s.drop += binom(und - 1, need - 1) } und -= 1; if let Some(z) = &c.track { if z[g].is_some() { println!("LOST undecided {}", g); std::process::exit(3) } } }
        if !ok || self.short(&s, need) { if c.track.is_some() { println!("LOST node"); std::process::exit(3) } self.s.drop += binom(und, need); return }
        self.lost(&s, "dfs");
        if need == 0 { self.s.kept += 1; self.pattern(s); return }
        if und < need { return }
        let u = (0..c.t).filter(|&t| s.st[t] == 1).min_by(|&a, &b| (s.r[a].diam2()).partial_cmp(&s.r[b].diam2()).unwrap()).unwrap();
        let inn = c.track.as_ref().map(|z| z[u].is_some());
        if inn != Some(false) { let mut a = s.clone(); a.st[u] = 2; self.dfs(a, k + 1, und - 1, vec![u]) } else { self.s.drop += binom(und - 1, need - 1) }
        if inn != Some(true) { s.st[u] = 0; self.dfs(s, k, und - 1, vec![]) } else { self.s.drop += binom(und - 1, need) } }
    fn short(&self, s: &St, need: usize) -> bool { // clique cover of the undecided tiles by mutually excluding regions
        if need == 0 { return false } let c = self.c; let mut left: Vec<usize> = (0..c.t).filter(|&t| s.st[t] == 1).collect(); if left.len() < need { return true } let mut cnt = 0;
        let ex = |a: usize, b: usize| c.near[a].iter().any(|&(j, sh)| j == b && s.r[a].v().iter().all(|&p| s.r[b].v().iter().all(|&q| d2(add(p, sh), q) <= c.dsq)));
        while let Some(a) = left.pop() { cnt += 1; let mut cl = vec![a]; left.retain(|&b| if cl.iter().all(|&x| ex(x, b)) { cl.push(b); false } else { true }) }
        cnt < need }
    fn pattern(&mut self, s: St) { let c = self.c; let on: Vec<usize> = (0..c.t).filter(|&t| s.st[t] == 2).collect(); let mask: u64 = on.iter().map(|&t| 1u64 << t).sum();
        for p in &c.perms { let m: u64 = on.iter().map(|&t| 1u64 << p[t]).sum(); if m > mask && c.track.is_none() { self.s.sym += 1; return } } // keep the largest image
        let (a, l) = (self.s.tree, self.leaves.len()); let ok = self.tree(s, &on, mask, a + c.budget); let used = self.s.tree - a; self.s.maxtree = self.s.maxtree.max(used);
        self.log.push((mask, used, self.leaves.len() - l, ok)) }
    fn leaf(&mut self, s: &St, on: &[usize], mask: u64, kind: char) { self.leaves.push(Leaf { mask, kind, b: on.iter().map(|&t| { let b = s.r[t].lbx(); (t, [b[0] - MAR, b[1] + MAR, b[2] - MAR, b[3] + MAR]) }).collect() }) }
    fn tree(&mut self, mut s: St, on: &[usize], mask: u64, lim: u64) -> bool { // true: finished within budget
        self.s.tree += 1; if self.s.tree > lim { self.leaf(&s, on, mask, 'O'); return false }
        let c = self.c; let mut q: Vec<usize> = on.to_vec(); let mut dm;
        loop { let old: f64 = on.iter().map(|&t| s.r[t].diam2().sqrt()).sum(); let mm = (old / c.n as f64 * 0.02).min(0.004);
            if !self.prop(&mut s, q.clone(), mm, &mut vec![]) { if c.track.is_some() { println!("LOST tree"); std::process::exit(3) } return true } self.lost(&s, "prop");
            dm = on.iter().map(|&t| s.r[t].diam2()).fold(0., f64::max).sqrt();
            if dm < c.small { self.leaf(&s, on, mask, 'S'); return true }
            if !self.linear(&mut s, on) { if c.track.is_some() { println!("LOST lp"); std::process::exit(3) } self.s.lpkill += 1; return true } self.lost(&s, "lp");
            let new: f64 = on.iter().map(|&t| s.r[t].diam2().sqrt()).sum(); if new > 0.85 * old { break } q = on.to_vec(); }
        // split the largest region along the middle of its longer side
        let j = *on.iter().max_by(|&&a, &&b| s.r[a].diam2().partial_cmp(&s.r[b].diam2()).unwrap()).unwrap(); let b = s.r[j].bx();
        let g: P = if b[1] - b[0] > b[3] - b[2] { [1., 0.] } else { [0., 1.] }; let m = s.r[j].mid(); let k = dot(g, m);
        let (a, b) = match split(&s.r[j], g, k) { Some(x) => x, None => { self.leaf(&s, on, mask, 'O'); return false } };
        let mut ok = true; for h in [a, b] { let mut y = s.clone(); y.r[j] = h; if let Some(z) = &c.track { if !h.has(z[j].unwrap()) { continue } } ok &= self.tree(y, on, mask, lim); if !ok { return false } if c.track.is_some() { return true } } ok }
    // Linear step.  Row a: n.(z_i+s-z_j) >= c_a, valid since |z_i+s-z_j| >= f, |m.(..)| <= h for m = n turned by 90 degrees, and n.(..) > 0.
    fn linear(&mut self, s: &mut St, on: &[usize]) -> bool { let c = self.c; let nn = on.len(); self.s.lps += 1; let mut ix = vec![99; c.t]; for (i, &t) in on.iter().enumerate() { ix[t] = i }
        let mut rows: Vec<(usize, usize, P, f64, f64)> = vec![]; // i,j,n,const = n.s - c
        for (i, &t) in on.iter().enumerate() { for &(u, sh) in &c.near[t] { if ix[u] >= i { continue } let (a, b) = (&s.r[t], &s.r[u]); let (x, y) = (a.mid(), b.mid());
                let w = [x[0] + sh[0] - y[0], x[1] + sh[1] - y[1]]; let l = dot(w, w).sqrt(); if l < 0.05 || l > 2. * c.f { continue } let n = [w[0] / l, w[1] / l]; let m = [-n[1], n[0]];
                let neg = |g: P| [-g[0], -g[1]]; let lo = -a.sup(neg(n)) + dot(n, sh) - b.sup(n); if lo <= MAR { continue }
                let h = (a.sup(m) + dot(m, sh) + b.sup(neg(m))).max(a.sup(neg(m)) - dot(m, sh) + b.sup(m)) + MAR; if h > 0.9 * c.f { continue }
                let mut cc = (c.d * c.d - h * h).sqrt() - 3. * MAR; if c.defect == 2 { cc += 0.01 } if lo >= cc { continue } rows.push((i, ix[u], n, dot(n, sh) - cc, 0.)) } }
        if rows.is_empty() { return true }
        let bx: Vec<[f64; 4]> = on.iter().map(|&t| s.r[t].bx()).collect(); let nv = 2 * nn;
        // LP proposal: x = z - lower corner, 0<=x<=w, tau
        let mut wd = vec![0.; nv + 1]; for i in 0..nn { wd[2 * i] = bx[i][1] - bx[i][0]; wd[2 * i + 1] = bx[i][3] - bx[i][2] }
        let mut rhs: Vec<f64> = rows.iter().map(|r| dot(r.2, [bx[r.0][0], bx[r.0][2]]) - dot(r.2, [bx[r.1][0], bx[r.1][2]]) + r.3).collect(); let t0 = rhs.iter().cloned().fold(0., f64::min);
        for r in rhs.iter_mut() { *r -= t0 } wd[nv] = -t0; let mut lp = Lp::new(nv + 1, &wd, rhs.len());
        for (k, r) in rows.iter().enumerate() { let o = k * lp.w; for d in 0..2 { lp.a[o + 2 * r.0 + d] = -r.2[d]; lp.a[o + 2 * r.1 + d] = r.2[d] } lp.a[o + nv] = 1.; lp.b[k] = rhs[k] }
        // verified bound: max over the regions of sum lam_a (n.(z_i+s-z_j)-c_a) + g.z_e ; >= g.z_e for every admitted set
        let bound = |s: &St, lam: &[f64], e: usize, g: P| -> f64 { if !lam.iter().all(|&l| l >= 0. && l < 1e9) { return f64::INFINITY } let mut gr = vec![[0.; 2]; nn]; gr[e] = g; let (mut k, mut sl) = (0., 0.);
            for (r, &l) in rows.iter().zip(lam) { if l > 0. { sl += l; k += l * r.3; for d in 0..2 { gr[r.0][d] += l * r.2[d]; gr[r.1][d] -= l * r.2[d] } } }
            for (i, &t) in on.iter().enumerate() { k += s.r[t].sup(gr[i]) } k + MAR * (sl + 1.) };
        lp.obj(nv, 1.); let st = lp.run(Some(nv));
        if st == 1 { let lam = lp.dual(rows.len()); if bound(s, &lam, 0, [0., 0.]) < 0. { return false } }
        if st != 2 { return true } // 2: tau reached 0
        for i in 0..nn { for (d, sg) in [(0, 1.), (0, -1.), (1, 1.), (1, -1.)] { let v = 2 * i + d; if wd[v] < 1e-7 { continue }
                lp.obj(v, sg); if lp.run(None) != 1 { continue } let lam = lp.dual(rows.len()); let mut g = [0., 0.]; g[d] = sg; let b = bound(s, &lam, i, g);
                let r = &mut s.r[on[i]]; if b > r.sup(g) - 0.03 * wd[v] { continue }
                match clip(r, &|p| dot(g, p) > b + MAR, &|u, a| (b + 2. * MAR - dot(g, u)) / (dot(g, a) - dot(g, u)), 0.) { Cut::Dead => return false, _ => {} } } }
        true }
}
fn split(r: &Reg, g: P, k: f64) -> Option<(Reg, Reg)> { let n = r.n; let up: Vec<bool> = r.v().iter().map(|&p| dot(g, p) > k).collect(); let ch: Vec<usize> = (0..n).filter(|&i| up[i] != up[(i + 1) % n]).collect(); if ch.len() != 2 { return None }
    let cr = |i: usize| { let (u, a) = (r.p[i], r.p[(i + 1) % n]); lerp(u, a, ((k - dot(g, u)) / (dot(g, a) - dot(g, u))).max(0.).min(1.)) }; let (i, j) = (ch[0], ch[1]); let (x, y) = (cr(i), cr(j));
    let mk = |v: Vec<P>| -> Option<Reg> { if v.len() > M { return None } let mut q = *r; q.n = v.len(); q.p[..v.len()].copy_from_slice(&v); q.clips += 1; Some(q) };
    let mut a = vec![x]; a.extend_from_slice(&r.p[i + 1..=j]); a.push(y); let mut b = vec![y]; b.extend((j + 1..=i + n).map(|t| r.p[t % n])); b.push(x); Some((mk(a)?, mk(b)?)) }
// Dense bounded simplex (proposes multipliers only).  Ids: 0..nv variables, nv.. slacks.  basic = b - sum a*nonbasic.
struct Lp { w: usize, m: usize, nv: usize, a: Vec<f64>, b: Vec<f64>, d: Vec<f64>, col: Vec<usize>, row: Vec<usize>, ub: Vec<f64>, fl: Vec<bool>, frozen: usize }
impl Lp {
    fn new(nv: usize, wd: &[f64], m: usize) -> Lp { let mut ub = wd.to_vec(); ub.resize(nv + m, 1e30); Lp { w: nv, m, nv, a: vec![0.; nv * m], b: vec![0.; m], d: vec![0.; nv], col: (0..nv).collect(), row: (nv..nv + m).collect(), ub, fl: vec![false; nv + m], frozen: 9999 } }
    fn obj(&mut self, v: usize, sg: f64) { let s = if self.fl[v] { -sg } else { sg }; self.d.iter_mut().for_each(|x| *x = 0.); if let Some(j) = self.col.iter().position(|&c| c == v) { self.d[j] = s } else { let i = self.row.iter().position(|&c| c == v).unwrap(); for j in 0..self.w { self.d[j] = -s * self.a[i * self.w + j] } } }
    fn dual(&self, m: usize) -> Vec<f64> { let mut l = vec![0.; m]; for j in 0..self.w { if self.col[j] >= self.nv { l[self.col[j] - self.nv] = (-self.d[j]).max(0.) } } l }
    fn run(&mut self, stop: Option<usize>) -> i32 { let w = self.w; for it in 0..300 { let mut j = w; let mut best = 1e-9;
            for k in 0..w { if self.col[k] != self.frozen && self.d[k] > best && self.ub[self.col[k]] > 1e-12 { best = self.d[k]; j = k; if it > 150 { break } } }
            if j == w { return 1 } let e = self.col[j]; let mut th = self.ub[e]; let mut r = self.m; let mut piv = 0.;
            for i in 0..self.m { let t = self.a[i * w + j]; let x = if t > 1e-9 { self.b[i].max(0.) / t } else if t < -1e-9 && self.ub[self.row[i]] < 1e29 { (self.ub[self.row[i]] - self.b[i]).max(0.) / -t } else { continue }; if x < th - 1e-13 || (x < th + 1e-13 && r < self.m && t.abs() > piv) { th = x; r = i; piv = t.abs() } }
            if r == self.m { if th > 1e29 { return 0 } for i in 0..self.m { let t = self.a[i * w + j]; self.b[i] -= t * th; self.a[i * w + j] = -t } self.d[j] = -self.d[j]; self.fl[e] ^= true; if stop == Some(e) { self.frozen = e; return 2 } continue }
            let lv = self.row[r]; let mut hitub = false; if self.a[r * w + j] < 0. { hitub = true; self.b[r] = self.ub[lv] - self.b[r]; for k in 0..w { self.a[r * w + k] = -self.a[r * w + k] } self.fl[lv] ^= true }
            let p = 1. / self.a[r * w + j]; let mut pr: Vec<f64> = self.a[r * w..r * w + w].iter().map(|x| x * p).collect(); pr[j] = p; let br = self.b[r] * p;
            for i in 0..self.m { if i == r { continue } let t = self.a[i * w + j]; if t == 0. { continue } let ro = &mut self.a[i * w..i * w + w]; ro[j] = 0.; for k in 0..w { ro[k] -= t * pr[k] } self.b[i] -= t * br }
            let t = self.d[j]; self.d[j] = 0.; for k in 0..w { self.d[k] -= t * pr[k] } self.a[r * w..r * w + w].copy_from_slice(&pr); self.b[r] = br; self.row[r] = e; self.col[j] = lv;
            if hitub && stop == Some(lv) { self.frozen = lv; return 2 } } 0 }
}
fn cputime() -> f64 { let s = fs::read_to_string("/proc/self/stat").unwrap(); let v: Vec<&str> = s.rsplit(')').next().unwrap().split_whitespace().collect(); (v[11].parse::<f64>().unwrap() + v[12].parse::<f64>().unwrap()) / 100. }
// usage: search tiles.txt out.txt [f=..] [small=..] [budget=..] [defect=..] [track=file] [threads=..] [depth=..] [sample=m: every m-th task only, for timing]
fn main() { let av: Vec<String> = env::args().collect(); let opt = |k: &str| av.iter().find_map(|a| a.strip_prefix(&format!("{}=", k)).map(|x| x.to_string())); let num = |k: &str, d: f64| opt(k).map_or(d, |x| x.parse().unwrap());
    let txt = fs::read_to_string(&av[1]).unwrap(); let mut it = txt.split_whitespace(); let mut nx = || it.next().unwrap(); let n: usize = nx().parse().unwrap(); let ff: f64 = nx().parse().unwrap(); let t: usize = nx().parse().unwrap(); let np: usize = nx().parse().unwrap();
    let mut tiles = vec![]; for _ in 0..t { let k: usize = nx().parse().unwrap(); let mut r = Reg { n: k, clips: 1, p: [[0.; 2]; M] }; for i in 0..k { r.p[i] = cart([nx().parse().unwrap(), nx().parse().unwrap()]) } tiles.push(r) }
    let perms: Vec<Vec<usize>> = (0..np).map(|_| (0..t).map(|_| nx().parse().unwrap()).collect()).collect(); let f = num("f", ff); let defect = num("defect", 0.) as u32;
    let d = f - MAR + if defect == 1 { 0.001 } else { 0. }; let mut near = vec![vec![]; t];
    for a in 0..t { for b in 0..t { if a != b { for x in -2..=2 { for y in -2..=2 { let s = cart([x as f64, y as f64]); let mut m = 9f64; let (p, q) = (tiles[a].v(), tiles[b].v()); // distance of polygons (float; an omission only loses strength)
        for i in 0..p.len() { for j in 0..q.len() { let sg = |z: P, u: P, v: P| { let e = [v[0] - u[0], v[1] - u[1]]; let l = dot(e, e); let k = if l > 0. { (dot(e, [z[0] - u[0], z[1] - u[1]]) / l).max(0.).min(1.) } else { 0. }; d2(z, lerp(u, v, k)) };
            m = m.min(sg(add(p[i], s), q[j], q[(j + 1) % q.len()])).min(sg(q[j], add(p[i], s), add(p[(i + 1) % p.len()], s))) } } if m.sqrt() < f + 1e-6 { near[a].push((b, s)) } } } } } }
    let mut track = None; if let Some(p) = opt("track") { let v: Vec<f64> = fs::read_to_string(p).unwrap().split_whitespace().map(|x| x.parse().unwrap()).collect(); let mut z = vec![None; t]; z[0] = Some([v[0], v[1]]);
        for c in v[2..].chunks(2) { let mut ok = false; 'q: for j in 1..t { for x in -2..=2 { for y in -2..=2 { let q = cart([c[0] + x as f64, c[1] + y as f64]); if tiles[j].has(q) { if z[j].is_some() { continue } z[j] = Some(q); ok = true; break 'q } } } } assert!(ok, "tile clash") } track = Some(z) }
    let mut st = vec![1u8; t]; st[0] = 2; let mut r = tiles.clone(); r[0].n = 1; r[0].p[0] = [0., 0.]; if defect == 3 { st[t / 2] = 0 }
    let c = Cfg { n, t, f, d, dsq: d * d, tiles, near, perms, small: num("small", 1e-3), budget: num("budget", 1e6) as u64, defect, track }; let _ = &c.tiles; let t0 = Instant::now();
    // tasks: first `depth` branchings done breadth first by one worker with the same rules
    let und = t - 1 - (defect == 3) as usize; let depth = num("depth", 9.) as usize; let mut tasks = vec![(St { r, st }, 1usize, und, vec![0usize])]; let mut pre = Stat::default();
    if c.track.is_none() { for _ in 0..depth { let mut nt = vec![]; for (s, k, und, new) in tasks { let w = W { c: &c, s: Stat::default(), leaves: vec![], log: vec![] }; let need = n - k; if need == 0 { nt.push((s, k, und, new)); continue } let mut s = s; let mut und = und; let mut gone = vec![]; pre.nodes += 1;
        let ok = w.prop(&mut s, new, 0.01, &mut gone); for _ in &gone { pre.drop += binom(und - 1, need - 1); und -= 1 } if !ok || w.short(&s, need) { pre.drop += binom(und, need); continue }
        let u = (0..t).filter(|&t| s.st[t] == 1).min_by(|&a, &b| s.r[a].diam2().partial_cmp(&s.r[b].diam2()).unwrap()).unwrap(); let mut a = s.clone(); a.st[u] = 2; nt.push((a, k + 1, und - 1, vec![u])); s.st[u] = 0; nt.push((s, k, und - 1, vec![])) } tasks = nt } }
    let nx = AtomicUsize::new(0); let part = num("sample", 1.) as usize; let (si, sm): (usize, usize) = opt("slice").map_or((0, 1), |x| { let v: Vec<usize> = x.split('/').map(|y| y.parse().unwrap()).collect(); assert!(v.len() == 2 && v[0] < v[1]); (v[0], v[1]) });
    let pre = if si == 0 { pre } else { Stat::default() }; // slice=i/m: tasks i mod m only; the counts made before the tasks belong to slice 0; merge.py joins the outputs
    let res = Mutex::new((pre, vec![], vec![])); 
    thread::scope(|sc| { for _ in 0..num("threads", 4.) as usize { sc.spawn(|| { let mut w = W { c: &c, s: Stat::default(), leaves: vec![], log: vec![] }; loop { let i = nx.fetch_add(1, SeqCst); if i >= tasks.len() { break } if i % part != 0 || i % sm != si { continue } if part == 1 && i * 20 / tasks.len() != (i + 1) * 20 / tasks.len() { eprintln!("{}% {:.0}s", (i + 1) * 100 / tasks.len(), t0.elapsed().as_secs_f64()) } let (s, k, u, v) = tasks[i].clone(); w.dfs(s, k, u, v) }
        let mut g = res.lock().unwrap(); let (a, b) = (&mut g.0, &w.s); a.drop += b.drop; a.kept += b.kept; a.sym += b.sym; a.nodes += b.nodes; a.tree += b.tree; a.lps += b.lps; a.lpkill += b.lpkill; a.maxtree = a.maxtree.max(b.maxtree); g.1.append(&mut w.leaves); g.2.append(&mut w.log) }); } });
    let (s, mut lv, mut lg) = res.into_inner().unwrap(); let tot = binom(t - 1, n - 1); let full = s.drop + s.kept == tot && part == 1; let bad = lg.iter().filter(|x| !x.3).count();
    lg.sort(); lv.sort_by(|a, b| (a.mask, a.b[1].1[0]).partial_cmp(&(b.mask, b.b[1].1[0])).unwrap()); let mut o = String::new();
    let cpu = cputime();
    let head = format!("N={} f={} tiles={} perms={} subsets={} dropped={} kept={} count_ok={} sym_skipped={} open={} unfinished={} leaves={} nodes={} treenodes={} maxtree={} lps={} lpkill={} cpu={:.1} wall={:.1}", n, f, t, c.perms.len(), tot, s.drop, s.kept, full, s.sym, lg.len(), bad, lv.len(), s.nodes, s.tree, s.maxtree, s.lps, s.lpkill, cpu, t0.elapsed().as_secs_f64());
    println!("{}", head); if c.track.is_some() { println!("TRACKED ok") } o += &(head + "\n");
    for (m, u, l, ok) in &lg { o += &format!("P {} {} {} {}\n", m, u, l, if *ok { "done" } else { "UNFINISHED" }) }
    for l in &lv { o += &format!("L {} {}", l.mask, l.kind); for (t, b) in &l.b { o += &format!(" {} {:.9} {:.9} {:.9} {:.9}", t, b[0], b[1], b[2], b[3]) } o.push('\n') }
    o += "END\n"; if av[2] != "-" { fs::write(&av[2], o).unwrap() } }

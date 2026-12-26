struct Leaf { State s; bool done; };
// tree of bisections; its leaves cover everything that is not refuted.  The leaves are stored in `out` if it is set.
struct Solver { u64 occ; long budget; long nodes = 0, leaves = 0; vector<Leaf>* out = nullptr; bool first_only = false;
  void leaf(const State& s, bool d) { leaves++; if (out) { out->push_back(Leaf()); copy(out->back().s, s, occ); out->back().done = d; } }
  // idle = tiles whose halving told nothing; they are left whole (this can only make a reported box larger).
  void go(State& s, u64 idle) {
    vector<State> k(4); int cur = 0;                         // k[cur], k[cur+1]: halves being tried; the other pair: best so far
    for (;;) {
      if (first_only && leaves) return;
      if (lp_step(s, occ, idle)) return;                       // inserted for the torus
      int c[49], n = 0; for (u64 m = occ & ~idle; m; m &= m - 1) { int t = __builtin_ctzll(m); if (s.p[t].w > WID) c[n++] = t; }
      if (n <= WIDE) { leaf(s, true); return; }
      std::sort(c, c + n, [&](int a, int b) { return s.p[a].w > s.p[b].w || (s.p[a].w == s.p[b].w && a < b); });
      double best = -1; u64 bch[2] = { 0, 0 }; bool again = false;
      auto wake = [&](u64 id, const State& q, u64 ch) { for (u64 m = ch; m; m &= m - 1) { int t = __builtin_ctzll(m); if (q.p[t].w < 0.98 * s.p[t].w) id &= ~(NB[t] | 1ull << t); } return id; };
      for (int i = 0; i < n && i < 10 && !again; i++) {
        nodes++; if (--budget < 0) { leaf(s, false); return; }
        int b = c[i]; const Poly p = s.p[b]; int x0 = p.x[0], x1 = x0, y0 = p.y[0], y1 = y0; for (int v = 1; v < p.n; v++) { x0 = std::min(x0, p.x[v]); x1 = std::max(x1, p.x[v]); y0 = std::min(y0, p.y[v]); y1 = std::max(y1, p.y[v]); }
        int ax = y1 - y0 > x1 - x0; i64 lo = ax ? y0 : x0, hi = ax ? y1 : x1, mid = lo + i64(0.4637 * double(hi - lo)); bool al[2]; u64 ch[2] = { 0, 0 };
        for (int h = 0; h < 2; h++) { State& q = k[cur + h]; copy(q, s, occ); al[h] = clip(p, ax, mid, h, q.p[b]) && !propagate(q, occ, 1ull << b, &ch[h]); }
        if (!al[0] && !al[1]) return;                          // both halves impossible: refuted
        if (!al[0] || !al[1]) { int h = al[1]; u64 id = wake(idle & ~(NB[b] | 1ull << b), k[cur + h], ch[h]); copy(s, k[cur + h], occ); idle = id; again = true; break; }   // one half is forced
        if (!(ch[0] | ch[1])) { idle |= 1ull << b; continue; }
        double sc[2] = { 0, 0 }; for (int h = 0; h < 2; h++) for (u64 m = ch[h] & ~(1ull << b); m; m &= m - 1) { int t = __builtin_ctzll(m); sc[h] += 1 - double(k[cur + h].p[t].w) / std::max(1, s.p[t].w); }
        double z = std::min(sc[0], sc[1]) + 0.1 * std::max(sc[0], sc[1]); if (z > best) { best = z; bch[0] = ch[0]; bch[1] = ch[1]; cur ^= 2; }
      }
      if (again || best < 0) continue;                         // progress, or everything tried is idle now
      int o = cur ^ 2; u64 a = wake(idle, k[o], bch[0]), b = wake(idle, k[o + 1], bch[1]); go(k[o], a); go(k[o + 1], b); return;
    }
  } };

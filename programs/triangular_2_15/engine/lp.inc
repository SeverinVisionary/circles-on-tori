// Linear step.  2(x^2+xy+y^2) = x^2+y^2+w^2, w = x+y; each square is <= its secant (l+u)t - lu on [l,u], so every valid configuration satisfies
// linear rows  a.z >= b  with b = 2(F2-1) + sum l u - (terms of the shift)  (F2-1 < F^2).  Doubles propose multipliers; every conclusion is one inequality checked in 128-bit integers:
//   refute:  L >= 0 integer with max over the box of sum L_i (a_i.z - b_i) < 0;    bound:  C z_c >= min over the box of C z_c - sum L_i (a_i.z - b_i).
typedef __int128 i128;
struct Row { int v[4]; i64 a[4]; i64 b; };                  // at most four variables
static double WLP = 0.12; static long lpn = 0, lpref = 0, lpcut = 0, lpbad = 0;
struct LP { int nv = 0; i64 lo[98], hi[98]; vector<Row> R; vector<double> M0, M, be, be0; int m;
  // exact evaluation: max over the box of  sum L_i (a_i.z - b_i) - C z_c  (c < 0: without the last term)
  bool ex(const vector<i64>& L, int c, i64 C, i128& out) const { i128 g[98]; for (int j = 0; j < nv; j++) g[j] = 0; i128 k = 0; for (int i = 0; i < m; i++) if (L[i]) { if (L[i] < 0 || L[i] > (i64(1) << 45)) return false; for (int q = 0; q < 4; q++) if (R[i].v[q] >= 0) g[R[i].v[q]] += i128(L[i]) * R[i].a[q]; k -= i128(L[i]) * R[i].b; }
    if (c >= 0) g[c] -= C; for (int j = 0; j < nv; j++) k += g[j] * (g[j] > 0 ? hi[j] : lo[j]); out = k; return true; }
  double sc = 1;                                           // doubles: unit length = P, rows divided by P^2
  void init() { m = int(R.size()); M0.assign(size_t(m * nv), 0); be0.assign(m, 0); double p = double(P); for (int i = 0; i < m; i++) { i128 r = -i128(R[i].b); for (int q = 0; q < 4; q++) if (R[i].v[q] >= 0) { M0[size_t(i * nv + R[i].v[q])] += double(R[i].a[q]) / p; r += i128(R[i].a[q]) * lo[R[i].v[q]]; } be0[i] = double(r) / p / p; } }   // variables measured from lo
  // minimise sign*z_c (c >= 0) or test feasibility (c < 0).  1 infeasible (proved), 2 bound found, 0 nothing.  nb = new bound for z_c
  int solve(int c, int sign, i64& nb) {
    lpn++; M = M0; be = be0; vector<int> bas(m), non(nv); vector<char> up(nv, 0); vector<double> d(nv, 0), H(nv + m, 1e300); for (int j = 0; j < nv; j++) { non[j] = j; H[j] = double(hi[j] - lo[j]) / double(P); } for (int i = 0; i < m; i++) bas[i] = nv + i;
    if (c >= 0) { d[c] = sign; up[c] = sign < 0; }
    for (int it = 0; it < 300; it++) {
      int r = -1; double wv = 1e-11; bool below = true;
      for (int i = 0; i < m; i++) { double x = be[i]; const double* q = &M[size_t(i * nv)]; for (int j = 0; j < nv; j++) if (up[j]) x += q[j] * H[non[j]]; if (-x > wv) { wv = -x; r = i; below = true; } if (x - H[bas[i]] > wv) { wv = x - H[bas[i]]; r = i; below = false; } }
      vector<i64> L(m, 0); auto put = [&](int slack, double v) { if (v > 0) L[slack - nv] = v > 9e15 ? -1 : llrint(v); };
      if (r < 0) { if (c < 0) return 0; const double K = std::ldexp(1.0, 58);              // optimal: multipliers are the reduced costs of the slacks
        for (int j = 0; j < nv; j++) if (non[j] >= nv) put(non[j], d[j] * K / double(P)); i128 v; if (!ex(L, c, sign * i64(K), v)) { lpbad++; return 0; }
        i128 C = i128(i64(K)), z = -v; i128 fl = z / C - (z % C < 0); if (sign > 0) nb = i64(fl); else nb = i64(-fl); return 2; }     // sign*C*z_c >= -v
      const double* q = &M[size_t(r * nv)]; int e = -1; double br = 1e300, bp = 0;
      for (int j = 0; j < nv; j++) { if (H[non[j]] < 1e-14) continue; double a = below ? q[j] : -q[j]; if (up[j]) a = -a; if (a < 1e-9) continue; double t = std::fabs(d[j]) / a; if (t < br - 1e-12 || (t <= br + 1e-12 && a > bp)) { br = std::min(br, t); e = j; bp = a; } }
      if (e < 0) { double mx = bas[r] >= nv ? 1 : 0; for (int j = 0; j < nv; j++) if (non[j] >= nv) mx = std::max(mx, std::fabs(q[j])); if (mx == 0) return 0; double K = std::ldexp(1.0, 40) / mx;   // Farkas row
        if (bas[r] >= nv) put(bas[r], K); for (int j = 0; j < nv; j++) if (non[j] >= nv) put(non[j], (below ? -q[j] : q[j]) * K); i128 v; if (ex(L, -1, 0, v) && v < 0) { lpref++; return 1; } lpbad++; return 0; }
      // pivot: basic r leaves at its violated bound, nonbasic e enters
      double pv = q[e]; vector<double> nr(nv); for (int j = 0; j < nv; j++) nr[j] = -q[j] / pv; nr[e] = 1 / pv; double nb0 = -be[r] / pv;
      for (int i = 0; i < m; i++) { double* w = &M[size_t(i * nv)]; if (i == r) { for (int j = 0; j < nv; j++) w[j] = nr[j]; be[i] = nb0; continue; } double a = w[e]; if (a == 0) continue; w[e] = 0; for (int j = 0; j < nv; j++) w[j] += a * nr[j]; be[i] += a * nb0; }
      double a = d[e]; if (a != 0) { d[e] = 0; for (int j = 0; j < nv; j++) d[j] += a * nr[j]; }
      std::swap(bas[r], non[e]); up[e] = !below;
    }
    return 0; } };
static bool lp_step(State& s, u64 occ, u64& idle) {        // true = refuted
  for (int rep = 0; rep < 6; rep++) {
    int w = 0; for (u64 m = occ & ~idle; m; m &= m - 1) w = std::max(w, s.p[__builtin_ctzll(m)].w); if (double(w) > WLP * double(P) || w <= WID) return false;
    LP l; int ix[49]; i64 B[49][6]; for (u64 m = occ; m; m &= m - 1) { int t = __builtin_ctzll(m); const Poly& p = s.p[t]; B[t][0] = *std::min_element(p.x, p.x + p.n); B[t][1] = *std::max_element(p.x, p.x + p.n); B[t][2] = *std::min_element(p.y, p.y + p.n); B[t][3] = *std::max_element(p.y, p.y + p.n);
      B[t][4] = B[t][5] = i64(p.x[0]) + p.y[0]; for (int i = 1; i < p.n; i++) { i64 z = i64(p.x[i]) + p.y[i]; B[t][4] = std::min(B[t][4], z); B[t][5] = std::max(B[t][5], z); }
      ix[t] = l.nv; l.lo[l.nv] = B[t][0]; l.hi[l.nv++] = B[t][1]; l.lo[l.nv] = B[t][2]; l.hi[l.nv++] = B[t][3]; }
    for (u64 m = occ; m; m &= m - 1) { int t = __builtin_ctzll(m); for (auto& e : img[t]) for (u64 k = e.m & occ & ~((2ull << t) - 1); k; k &= k - 1) { int j = __builtin_ctzll(k);
        i64 lx = B[t][0] + e.sx - B[j][1], ux = B[t][1] + e.sx - B[j][0], ly = B[t][2] + e.sy - B[j][3], uy = B[t][3] + e.sy - B[j][2], lw = B[t][4] + e.sx + e.sy - B[j][5], uw = B[t][5] + e.sx + e.sy - B[j][4], nx = lx > 0 ? lx : ux < 0 ? -ux : 0, ny = ly > 0 ? ly : uy < 0 ? -uy : 0, nw = lw > 0 ? lw : uw < 0 ? -uw : 0; if (nx * nx + ny * ny + nw * nw >= 2 * F2) continue;
        i64 ax = lx + ux + lw + uw, ay = ly + uy + lw + uw;
        l.R.push_back(Row{ { ix[t], ix[j], ix[t] + 1, ix[j] + 1 }, { ax, -ax, ay, -ay }, 2 * (MUT == 1 ? F2 + F2 / 2000 : F2 - 1) + lx * ux + ly * uy + lw * uw - ax * e.sx - ay * e.sy }); } }
    if (l.R.empty()) return false; l.init(); i64 nb = 0; if (l.solve(-1, 0, nb) == 1) return true;
    u64 chg = 0; double gain = 0;
    for (u64 m = occ & ~1ull; m; m &= m - 1) { int t = __builtin_ctzll(m); for (int ax = 0; ax < 2; ax++) for (int sd = 1; sd >= -1; sd -= 2) { int c = ix[t] + ax; i64 a = l.lo[c], b = l.hi[c]; if (b - a < WID / 4) continue; int r = l.solve(c, sd, nb); if (r == 1) return true; if (r != 2) continue;
          i64 g = sd > 0 ? nb - a : b - nb; if (double(g) < 0.1 * double(b - a)) continue; if (g > b - a) { return true; }
          Poly q; if (!clip(s.p[t], ax, nb, sd > 0 ? 1 : 0, q)) return true;
          { const int32_t* z = ax ? q.y : q.x; if (double(*std::max_element(z, z + q.n) - *std::min_element(z, z + q.n)) > 0.95 * double(b - a)) continue; }   // too many vertices: clip kept the old region
          s.p[t] = q; lpcut++; gain = std::max(gain, double(g) / double(b - a)); chg |= 1ull << t; } }
    if (!chg) return false;
    idle &= ~chg; for (u64 m = chg; m; m &= m - 1) idle &= ~NB[__builtin_ctzll(m)];
    if (propagate(s, occ, chg)) return true; if (gain < 0.3) return false;
  }
  return false;
}

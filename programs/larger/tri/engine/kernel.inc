// ------------------------------------------------------------------ geometry
// Coordinates (u,v) stand for u(1,0) + v(1/2,sqrt3/2); squared length u^2+uv+v^2.  Everything else below is affine.
struct Poly { int32_t x[MV], y[MV]; int n, w; };        // region = conv of the list; strictly convex, ccw
static void setw(Poly& p) {
  int a = p.x[0], b = a, c = p.y[0], d = c;
  for (int i = 1; i < p.n; i++) { a = std::min(a, p.x[i]); b = std::max(b, p.x[i]); c = std::min(c, p.y[i]); d = std::max(d, p.y[i]); }
  if (std::min(a, c) < -DRIFT || std::max(b, d) > 2 * PMAX + DRIFT) die("region outside the allowed range");   // keeps 64-bit arithmetic exact
  p.w = std::max(b - a, d - c);
}
static inline i64 crs(i64 ax, i64 ay, i64 bx, i64 by) { return ax * by - ay * bx; }
// is integer point (px,py) at distance < F from every vertex of q?
static inline bool dead(i64 px, i64 py, const Poly& q) {
  i64 m = 0;
  for (int k = 0; k < q.n; k++) { i64 dx = q.x[k] - px, dy = q.y[k] - py, d = dx * dx + dx * dy + dy * dy; m = d > m ? d : m; }
  if (MUT == 1) return m < F2 + F2 / 2000;
  if (MUT == 5) { m = 0; for (int k = 0; k < q.n; k++) { i64 dx = q.x[k] - px, dy = q.y[k] - py; m = std::max(m, dx * dx - dx * dy + dy * dy); } return m < F2; }   // planted: angle 120 instead of 60
  return m < F2;
}
struct Pt { i64 x, y; bool operator<(const Pt& o) const { return x < o.x || (x == o.x && y < o.y); } bool operator==(const Pt& o) const { return x == o.x && y == o.y; } };
static bool hull(Pt* v, int m, Poly& out) {              // exact convex hull; false if it has more than MV vertices
  std::sort(v, v + m); m = int(std::unique(v, v + m) - v);
  Pt h[4 * MV + 20]; int k = 0;
  if (m == 1) h[k++] = v[0];
  else {
    for (int i = 0; i < m; i++) { while (k >= 2 && crs(h[k-1].x - h[k-2].x, h[k-1].y - h[k-2].y, v[i].x - h[k-2].x, v[i].y - h[k-2].y) <= 0) k--; h[k++] = v[i]; }
    for (int i = m - 2, t = k + 1; i >= 0; i--) { while (k >= t && crs(h[k-1].x - h[k-2].x, h[k-1].y - h[k-2].y, v[i].x - h[k-2].x, v[i].y - h[k-2].y) <= 0) k--; h[k++] = v[i]; }
    k--;
  }
  if (k > MV) return false;
  out.n = k; for (int i = 0; i < k; i++) { out.x[i] = int(h[i].x); out.y[i] = int(h[i].y); }
  setw(out); return true;
}
static inline bool up(i64 dx, i64 dy) { return dy > 0 || (dy == 0 && dx > 0); }
static bool convex_ccw(const Pt* v, int m) {             // all turns strictly left and total turning 2 pi
  if (m < 3) return false;
  i64 ax = v[0].x - v[m-1].x, ay = v[0].y - v[m-1].y; bool ha = up(ax, ay); int ch = 0;
  for (int i = 0; i < m; i++) { int j = i + 1 == m ? 0 : i + 1; i64 bx = v[j].x - v[i].x, by = v[j].y - v[i].y;
    if (crs(ax, ay, bx, by) <= 0) return false; bool hb = up(bx, by); ch += ha != hb; ha = hb; ax = bx; ay = by; }
  return ch == 2;
}
// Edge between the surviving vertex u and the dead vertex v; (ex,ey) is the direction of the edge in ccw order.
// Returns an integer point that is dead and on the closed outer (right) side of the edge line, near the place
// where the edge leaves the dead set.  v itself always qualifies.
static Pt edge_point(Pt u, Pt v, i64 ex, i64 ey, const Poly& q) {
  double dx = double(u.x - v.x), dy = double(u.y - v.y), a = dx * dx + dx * dy + dy * dy, t = 1, len = std::hypot(dx, dy);   // form u^2+uv+v^2; len only scales the trial steps
  for (int k = 0; k < q.n; k++) { double gx = double(v.x - q.x[k]), gy = double(v.y - q.y[k]);
    double b = dx * gx + dy * gy + (dx * gy + dy * gx) / 2, c = gx * gx + gx * gy + gy * gy - F2d, D = b * b - a * c; if (D < 0) D = 0; t = std::min(t, (-b + std::sqrt(D)) / a); }
  double nx = double(ey) / len, ny = -double(ex) / len, back = 1.5;
  if (MUT == 2) return Pt{ llrint(v.x + dx * t - 40 * nx), llrint(v.y + dy * t - 40 * ny) };
  for (int k = 0; k < 4; k++, back *= 6) { double s = t - back / len; if (s <= 0) break;
    Pt p{ llrint(v.x + dx * s + 0.75 * nx), llrint(v.y + dy * s + 0.75 * ny) };
    if (crs(ex, ey, p.x - v.x, p.y - v.y) <= 0 && dead(p.x, p.y, q)) return p; }
  return v;
}
// remove from p what q makes impossible: 0 unchanged, 1 smaller, 2 empty
static int cut(Poly& p, const Poly& q) {
  int m = p.n; u32 D = 0; for (int i = 0; i < m; i++) if (dead(p.x[i], p.y[i], q)) D |= 1u << i;
  if (!D) return 0;
  if (D == (1u << m) - 1) return 2;
  int s = 0; while (D >> s & 1) s++;                      // a surviving vertex
  Pt v[2 * MV + 4]; int k = 0; bool ch = false; double eps = std::max<double>(EPSABS, p.w * EPSREL);
  auto at = [&](int i) { i %= m; return Pt{ p.x[i], p.y[i] }; };
  for (int i = 0; i < m;) {
    if (!(D >> ((s + i) % m) & 1)) { v[k++] = at(s + i); i++; continue; }
    int e = i; while (e + 1 < m && (D >> ((s + e + 1) % m) & 1)) e++;
    Pt u = at(s + i - 1 + m), a = at(s + i), b = at(s + e), w = at(s + e + 1);
    Pt X = edge_point(u, a, a.x - u.x, a.y - u.y, q), Y = edge_point(w, b, w.x - b.x, w.y - b.y, q);
    double gain = double(std::llabs(X.x - a.x) + std::llabs(X.y - a.y) + std::llabs(Y.x - b.x) + std::llabs(Y.y - b.y));
    if (gain >= eps) { ch = true; v[k++] = X; if (!(X == Y)) v[k++] = Y; }
    else for (int j = i; j <= e; j++) v[k++] = at(s + j);
    i = e + 1;
  }
  if (!ch) return 0;
  if (k <= MV && convex_ccw(v, k)) { p.n = k; for (int i = 0; i < k; i++) { p.x[i] = int(v[i].x); p.y[i] = int(v[i].y); } setw(p); return 1; }
  Poly r; if (!hull(v, k, r)) return 0;
  p = r; return 1;
}
// part of p with coordinate <= c (side 0) or >= c (side 1); the chord ends are rounded outwards
static bool clip(const Poly& p, int axis, i64 c, int side, Poly& r) {
  Pt v[MV + 8]; int k = 0; i64 lo = INT64_MAX, hi = INT64_MIN;
  for (int i = 0; i < p.n; i++) { int j = (i + 1) % p.n; i64 a = axis ? p.y[i] : p.x[i], b = axis ? p.y[j] : p.x[j], oa = axis ? p.x[i] : p.y[i], ob = axis ? p.x[j] : p.y[j];
    if (side ? a >= c : a <= c) v[k++] = Pt{ p.x[i], p.y[i] };
    if ((a < c && b > c) || (a > c && b < c)) { i64 den = b - a, num = (c - a) * (ob - oa); if (den < 0) { den = -den; num = -num; }
      i64 fl = num / den - (num % den < 0), ce = fl + (num % den != 0); lo = std::min(lo, oa + fl); hi = std::max(hi, oa + ce); } }
  if (lo <= hi) { if (MUT == 3) hi = lo; v[k++] = axis ? Pt{ lo, c } : Pt{ c, lo }; v[k++] = axis ? Pt{ hi, c } : Pt{ c, hi }; }
  if (!k) return false;
  if (!hull(v, k, r)) r = p;
  return true;
}

struct State { Poly p[49]; };
static void copy(State& d, const State& s, u64 m) { for (; m; m &= m - 1) { int t = __builtin_ctzll(m); d.p[t] = s.p[t]; } }

// torus.cpp -- pilot: N points on the unit square flat torus with all distances >= f.  Point 0 is fixed at the centre of tile 0.
//   torus N f tiles.txt log i/m [time limit] [max trees]     env: MUT (0 none, 1 threshold too big, 4 one wrong shift)  WID BUD WLP WIDE PAT
// The geometric kernel (integer cut, clip, hull: kernel.inc) and the bisection tree (solver.inc) are cut out of our
// csq_optimality/engine/csq.cpp by extract.sh, with two changed lines.  New: tiles from a file, periodic images in propagate,
// the linear step (lp.inc), pattern enumeration, log.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>
typedef int64_t i64; typedef uint64_t u64; typedef uint32_t u32; typedef unsigned __int128 u128;
using std::vector; using std::string;
static const int LOG = 26; static const i64 S = i64(1) << LOG; static const i64 DRIFT = 1 << 20; static const int MV = 16;
static const int N = 8;                                    // only used by setw: coordinates stay in [0, 2^29] (period <= 2^28, tiles in [0, 2P])
static i64 F2; static double F2d; static u64 NB[64]; static int MUT = 0; static long BUD = 1000000; static int WID = 1 << 13;
static double EPSREL = 1.0 / 128; static const int EPSABS = 1 << 9;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
[[noreturn]] static void die(const string& s) { fprintf(stderr, "ERROR %s\n", s.c_str()); exit(2); }
static int WIDE = 0;                                        // stop at boxes with at most WIDE wide tiles (free discs); a leaf is always sound
static double cpu() { timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t); return double(t.tv_sec) + 1e-9 * double(t.tv_nsec); }
static int pc(u64 x) { return __builtin_popcountll(x); }
#include "kernel.inc"

static int T, n; static i64 P; static Poly tile[49]; static Pt cen[49]; static vector<vector<int>> sym;
struct Im { i64 sx, sy; u64 m; };                          // image of tile t by (sx,sy) is closer than F to the tiles in m
static vector<Im> img[49];
static void whole(State& s, u64 m) { for (; m; m &= m - 1) { int t = __builtin_ctzll(m); s.p[t] = tile[t]; if (!t) { s.p[0].n = 1; s.p[0].x[0] = int(cen[0].x); s.p[0].y[0] = int(cen[0].y); setw(s.p[0]); } } }
static const long CUTCAP = 20000;
static bool propagate(State& s, u64 occ, u64 q, u64* chg = nullptr) {  // as in csq.cpp, but over the periodic images of the tile
  long cuts = 0; int t = -1;
  while (q) {
    if (cuts > CUTCAP) return false;
    u64 h = t >= 0 && t < 63 ? q >> (t + 1) << (t + 1) : q; t = __builtin_ctzll(h ? h : q); q &= ~(1ull << t);
    for (auto& e : img[t]) { u64 m = e.m & occ; if (!m) continue; Poly z = s.p[t]; for (int i = 0; i < z.n; i++) { z.x[i] += int(e.sx); z.y[i] += int(e.sy); }
      for (; m; m &= m - 1) { int j = __builtin_ctzll(m); int r = cut(s.p[j], z); if (r == 2) return true; if (r) { q |= 1ull << j; cuts++; if (chg) *chg |= 1ull << j; } } }
  }
  return false;
}
#include "lp.inc"
#include "solver.inc"
static double segd(Pt p, Pt a, Pt b) { double dx = double(b.x - a.x), dy = double(b.y - a.y), t = (double(p.x - a.x) * dx + double(p.y - a.y) * dy) / (dx * dx + dy * dy); t = std::min(1., std::max(0., t)); return std::hypot(double(p.x - a.x) - t * dx, double(p.y - a.y) - t * dy); }
static double mind(const Poly& a, const Poly& b, i64 sx, i64 sy) { double r = 1e18; for (int i = 0; i < a.n; i++) for (int j = 0; j < b.n; j++) { int k = (j + 1) % b.n, l = (i + 1) % a.n; Pt A{ a.x[i], a.y[i] }, A2{ a.x[l], a.y[l] }, B{ b.x[j] + sx, b.y[j] + sy }, B2{ b.x[k] + sx, b.y[k] + sy }; r = std::min(r, std::min(segd(A, B, B2), segd(B, A, A2))); } return r; }
static u64 image(const vector<int>& g, u64 x) { u64 r = 0; for (; x; x &= x - 1) r |= 1ull << g[__builtin_ctzll(x)]; return r; }
static u64 binom(int a, int b) { if (b < 0 || b > a) return 0; u64 r = 1; for (int i = 0; i < b; i++) r = r * u64(a - i) / u64(i + 1); return r; }

static vector<u64> open_; static u64 covered = 0, tried = 0, leftp = 0;
// Slices: the decisions for tiles 1..SPL-1 form a common top of the tree, walked by every slice; the subtrees below it are dealt out in turn (cell % sm == si).
// What is counted or kept in the top itself belongs to slice 0, so the counters of all slices add up to C(T-1,n-1) (checked by exact/check.py).
static int SPL = 9, si, sm; static u64 cell = 0;
static void dfs(int t, const State& s, u64 occ) {           // tiles in order of distance from tile 0
  int k = pc(occ);
  if (t == SPL && cell++ % u64(sm) != u64(si)) return;
  bool mineq = t >= SPL || si == 0;
  if (k == n) { if (!mineq) return; covered++; leftp++; for (auto& g : sym) if (image(g, occ) < occ) return; open_.push_back(occ); return; }
  if (T - t < n - k) return;
  tried++; State q; copy(q, s, occ); u64 o = occ | 1ull << t; whole(q, 1ull << t);
  if (!propagate(q, o, 1ull << t | occ)) dfs(t + 1, q, o); else if (mineq) covered += binom(T - t - 1, n - k - 1);
  dfs(t + 1, s, occ);
}
int main(int c, char** v) {
  if (c < 6) die("usage: torus N f tiles log i/m [tl] [max]"); if (getenv("MUT")) MUT = atoi(getenv("MUT")); if (getenv("BUD")) BUD = atol(getenv("BUD")); if (getenv("WID")) WID = atoi(getenv("WID")); if (getenv("WIDE")) WIDE = atoi(getenv("WIDE")); if (getenv("WLP")) WLP = atof(getenv("WLP"));
  n = atoi(v[1]); string f = v[2]; if (f.size() < 3 || f.size() > 14 || f.substr(0, 2) != "0.") die("f = 0.ddd, at most 12 digits");
  FILE* p = fopen(v[3], "r"); long PP; if (!p || fscanf(p, "%d %ld", &T, &PP) != 2 || T > 49 || PP > (1l << 28)) die("tiles"); P = PP;
  for (int t = 0; t < T; t++) { Poly& a = tile[t]; if (fscanf(p, "%d", &a.n) != 1 || a.n > MV) die("tile"); for (int i = 0; i < a.n; i++) if (fscanf(p, "%d %d", &a.x[i], &a.y[i]) != 2) die("tile"); long x, y; if (fscanf(p, "%ld %ld", &x, &y) != 2) die("tile"); cen[t] = Pt{ x, y }; setw(a); }
  int ns; if (fscanf(p, "%d", &ns) != 1) die("sym"); sym.assign(ns, vector<int>(T)); for (auto& g : sym) for (int& x : g) if (fscanf(p, "%d", &x) != 1) die("sym"); fclose(p);
  u128 a = 0, q = 1; for (char ch : f.substr(2)) { if (ch < '0' || ch > '9') die("bad f"); a = a * 10 + u128(ch - '0'); q *= 10; }   // F2 = ceil((f P)^2) exactly
  { u128 u = a * u128(P), hi = u / q, lo = u % q; u128 r = hi * hi * q + 2 * hi * lo, x = r / q, rem = r % q; /* (hi+lo/q)^2 = hi^2 + 2 hi lo/q + lo^2/q^2 */ u128 num = rem * q + lo * lo, den = q * q; F2 = i64(x + num / den + (num % den != 0)); }
  F2d = double(F2);
  for (int t = 0; t < T; t++) for (int i = 0; i < tile[t].n; i++) for (int j = 0; j < i; j++) { i64 dx = tile[t].x[i] - tile[t].x[j], dy = tile[t].y[i] - tile[t].y[j]; if (dx * dx + dy * dy >= F2) die("tile diameter is not below f"); }
  { u64 cnt = 0; std::mt19937_64 g(7); for (int k = 0; k < 200000; k++) { i64 x = i64(g() % u64(P)), y = i64(g() % u64(P)); bool in = false;          // the tiles cover the torus (independent check on random points)
      for (int t = 0; t < T && !in; t++) for (int z = 0; z < 4 && !in; z++) { i64 X = x + (z & 1) * P, Y = y + (z >> 1) * P; bool ok = true; for (int i = 0; i < tile[t].n && ok; i++) { int j = (i + 1) % tile[t].n; ok = crs(i64(tile[t].x[j]) - tile[t].x[i], i64(tile[t].y[j]) - tile[t].y[i], X - tile[t].x[i], Y - tile[t].y[i]) >= 0; } in = ok; }
      cnt += in; } if (cnt != 200000) die("tiles do not cover"); }
  double FF = std::sqrt(F2d); int np = 0; for (int t = 0; t < T; t++) { NB[t] = 0; for (int sx = -2; sx <= 2; sx++) for (int sy = -2; sy <= 2; sy++) { u64 m = 0; for (int j = 0; j < T; j++) if (j != t && mind(tile[j], tile[t], sx * P, sy * P) < FF) m |= 1ull << j; if (m) { img[t].push_back({ sx * P, sy * P, m }); NB[t] |= m; np += pc(m); } } }
  if (MUT == 4) for (int t = 0; t < T; t++) for (auto& e : img[t]) e.sx += P / 4000;                       // planted defect: slightly wrong period in one direction
  if (sscanf(v[5], "%d/%d", &si, &sm) != 2) die("slice"); if (sm < 1 || si < 0 || si >= sm) die("slice"); if (getenv("SPL")) SPL = atoi(getenv("SPL")); if (SPL < 1) die("SPL"); double tl = c > 6 ? atof(v[6]) : 1e18; long mx = c > 7 ? atol(v[7]) : 1L << 60;
  double c0 = cpu(); State s; whole(s, 1); if (!getenv("PAT")) dfs(1, s, 1); double t1 = now();
  if (getenv("PAT")) { u64 z = strtoull(getenv("PAT"), 0, 10); open_.assign(1, z); }          // one pattern only (experiments)
  std::mt19937_64 g(20261224); for (size_t i = open_.size(); i > 1; i--) std::swap(open_[i - 1], open_[g() % i]);
  printf("torus N=%d f=%s T=%d F2=%ld pairs=%d sym=%d mut=%d WID=%d | patterns %lu covered %lu %s | nodes %lu, open %lu, canonical %zu, cpu %.2f s\n", n, v[2], T, F2, np, ns, MUT, WID, binom(T - 1, n - 1), covered, sm > 1 ? "PART" : covered == binom(T - 1, n - 1) ? "OK" : "BAD", tried, leftp, open_.size(), cpu() - c0); fflush(stdout);
  FILE* lg = fopen(v[4], "w"); fprintf(lg, "H N=%d f=%s T=%d P=%ld c0=%ld,%ld open=%zu slice=%s spl=%d mut=%d\n", n, v[2], T, P, cen[0].x, cen[0].y, open_.size(), v[5], SPL, MUT);
  long done = 0, mine = 0, sv = 0, bx = 0, nodes = 0, und = 0; vector<double> tm; double busy = 0;
  for (size_t i = 0; i < open_.size(); i++) { mine++; if (now() - t1 > tl || done >= mx) continue; double b = cpu(); u64 occ = open_[i]; State z; whole(z, occ); vector<Leaf> lv; Solver so; so.occ = occ; so.budget = BUD; so.out = &lv;
    if (!propagate(z, occ, occ)) so.go(z, 0);
    b = cpu() - b; busy += b; done++; nodes += so.nodes; tm.push_back(b); if (so.leaves) sv++; bx += so.leaves;
    for (auto& l : lv) { und += !l.done; fprintf(lg, "S %lu %d", occ, l.done); for (u64 m = occ; m; m &= m - 1) { const Poly& r = l.s.p[__builtin_ctzll(m)]; fprintf(lg, " %d,%d,%d,%d", *std::min_element(r.x, r.x + r.n), *std::max_element(r.x, r.x + r.n), *std::min_element(r.y, r.y + r.n), *std::max_element(r.y, r.y + r.n)); } fprintf(lg, "\n"); }
    fprintf(lg, "D %zu %lu %ld %ld %.4f\n", i, occ, so.nodes, so.leaves, b); fflush(lg); }
  fclose(lg); std::sort(tm.begin(), tm.end()); double m = busy / std::max(1l, done), sd = 0; for (double x : tm) sd += (x - m) * (x - m); sd = done > 1 ? std::sqrt(sd / double(done - 1)) : 0;
  auto Q = [&](double x) { return tm.empty() ? 0. : tm[size_t(x * double(tm.size() - 1))]; };
  printf("trees %ld/%ld: cpu %.1f s, nodes %ld, mean %.4f sd %.4f s, median %.4f p90 %.4f p99 %.4f max %.3f | all %zu trees: %.4f +- %.4f core-h\n", done, mine, busy, nodes, m, sd, Q(.5), Q(.9), Q(.99), Q(1), open_.size(), m * double(open_.size()) / 3600, sd / std::sqrt(double(std::max(1l, done))) * double(open_.size()) / 3600);
  printf("linear step: %ld programs, %ld refutations, %ld cuts, %ld rejected by the exact check\n", lpn, lpref, lpcut, lpbad);
  printf("RESULT N=%d f=%s slice=%s %s surviving patterns %ld boxes %ld undecided %ld\n", n, v[2], v[5], done == mine ? "COMPLETE" : "PARTIAL", sv, bx, und); return 0;
}

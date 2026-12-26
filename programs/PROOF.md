# Proof

The long version of the proof in the paper "Circles in a World Without Edges: Optimal Packings on Square and Triangular Tori". The programs refer to its lemmas as [P1], [P2] and so on.

**Status.** Computer-assisted. **No person has checked the proof.** The arguments, programs and texts were produced by large language models (Claude, by Anthropic), directed by the author. No gap is known.
**Credit.** Small tiles, convex regions that are cut, then an exact local argument: Markót and Csendes; in whole numbers: J. Hernandez, Zenodo 25549771 (34 circles in a square), whose program was read before the earlier program was written from which our cutting kernel comes. Added here are the periodic tiles and images, the triangular torus and the linear step. Linear relaxations of this kind are standard in global optimisation, and the step is not claimed as new.

| Paper | here |
|---|---|
| Lemma 4 (cover), 5 (patterns) | Lemmas 2, 3 |
| Lemma 6 (cut), 7 (linear step) | Lemmas 4 to 6, 8 |
| Proposition 8 (search) | Lemmas 7, 9, 10 and 10' |
| Lemma 9, 10 (isolation), 11 (matching) | Lemmas 11, 12, 14 |
| Proposition 12 | Lemma 13 and the checks of `check.py` |
| Theorems 1 and 2 | Theorem 15 |

The paper writes ε for the radius R of Lemma 12, p_i for the points q_i of a packing and E_i for the boxes.

# Part 1: the square torus

Notation: f is a decimal fraction just below the claimed value m; P is the integer length of the period (a multiple of all denominators of the tile vertices, P ≤ 2^28; the exact values are in the tile files `t*.txt` beside the stored output); F = fP; F2 = ceil(F²). The torus is R²/(PZ)² in these units.
"Region" means a convex polygon with integer vertices. Points of a packing are real, not integer.

## A. Reduction to finitely many patterns

**Lemma 1 (threshold).** For an integer k: k < F2 if and only if k < F². So k ≤ F2 - 1 implies k < F², and F2 - 1 < F².
*Proof.* F2 is the least integer ≥ F². ∎

**Lemma 2 (cover).** Let closed convex polygons Q_1, ..., Q_T with integer vertices be given, each running once around counter-clockwise, such that modulo PZ² every directed edge
occurs exactly as often as the same edge with opposite direction, and the areas add up to P². Then the polygons, reduced modulo PZ², cover the torus.
*Proof.* Let g(x) be the sum over t of the number of points of Q_t lying over x. Away from the finitely many edges g is locally constant. When x crosses an edge at a point that is no vertex and lies on no
transversal edge, each directed edge through that point adds +1 on its left and 0 on its right. Several edges may overlap there; edges in one direction and edges in the other occur equally often, so g does not change.
The complement of a finite set of points is connected, so g is constant off the edges. Its integral is P², so g = 1 off the edges. The union of the closed polygons is closed and contains a dense set. ∎

The tiles used are the translates of the Voronoi cell of a lattice L that contains Z² with index T; but the proof uses only what `check.py` verifies: the hypotheses of Lemma 2.

**Lemma 3 (patterns).** Suppose moreover that every tile has diameter < F, that tile 0 contains a point c ≡ 0 modulo PZ², that f < 1/2, and that a list of permutations of the tiles is given, each induced by a matrix A in D4 (A maps the integer vertices of tile t exactly onto those of its image modulo PZ²) and fixing tile 0.
Let Z be a set of N points of the torus with least distance ≥ f. Then a symmetry of the torus carries Z to a set Z' for which there is a set O of N tiles with:
(a) tile 0 is in O, and the point of Z' in it is c; (b) every tile of O contains exactly one point of Z' assigned to it, and every point is assigned; (c) O, read as the integer sum of 2^t, is not larger than any of its images under the listed permutations.
*Proof.* Translate so that one point is c and assign it to tile 0. Assign every other point to some tile that contains it (Lemma 2). Two points of one tile would be at distance < f, so the assignment is injective; in particular
tile 0 gets no second point. If a listed permutation makes O smaller, apply its matrix A: it fixes c modulo PZ², and carries points in tile t to points in the image tile. The integer O decreases, so this stops. ∎
(f < 1/2 is used by the checker, which compares vertex sets modulo PZ²: a tile of diameter < 1/2 is determined by them.)

There are C(T-1, N-1) sets O that contain tile 0. Conversely nothing is claimed about which O occur.

## B. Cutting

A *state* for a set O of tiles gives each t in O a region R_t. The state *admits* Z' if the point z_t assigned to t lies in R_t (as a representative in the plane, tiles having fixed integer vertices in [0, 2P]²) for all t in O.
The start state has R_0 = {c} and R_t = tile t.

**Lemma 4 (periodic images).** If the state admits Z' then for all t ≠ j in O and all integer vectors s in PZ²: |z_j - (z_t + s)| ≥ F.
*Proof.* z_t and z_j are different points of the torus at distance ≥ f, and the torus distance is the minimum over all s. ∎
The program uses only shifts s in {-2P, ..., 2P}² and only those pairs whose tiles come closer than F; the test for that is in floating point. A wrong answer there would only omit or add uses of the true inequality of Lemma 4.

**Lemma 5 (dead points).** Let q be the region R_t + s. If the squared distance of p to every vertex of q is ≤ F2 - 1, then p is not z_j. The set K of all points p at distance < F from all vertices of q is convex.
*Proof.* The distance to p is a convex function, so its maximum over q is taken at a vertex; by Lemma 1 it is < F, against Lemma 4. K is an intersection of open discs. ∎

**Lemma 6 (cut).** Let R = R_j, with vertices in counter-clockwise order. Some vertices are in K ("dead", tested by Lemma 5). If all are, the state admits nothing. Otherwise take some of the maximal runs a..b of consecutive dead
vertices, with u the vertex before and w the vertex after the run (u = w is possible). Replace the run by two points X, Y of K, where X lies on the closed outer side of the line ua and Y on the closed outer side of the line bw. The outer side of the line through two consecutive vertices is the one on the right when one walks from the first to the second. (X = a and Y = b are always allowed.)
Let C be the convex hull of the new list. Then every point of R outside C lies in K. So R_j may be replaced by C, or by any region that contains C.
*Proof.* Let x be in R but not in C. There is an open half-plane H with x in H and H ∩ C empty. Vertices of R in H exist, are not in the new list, hence belong to replaced runs. They are consecutive on the boundary of R, and different runs are separated by
vertices that stay; so all are in one run a..b. Let h be the line bounding H, meeting the boundary of R in y1 (where the boundary enters H) and y2 (where it leaves). R ∩ H lies in the convex hull of the run vertices in H and y1, y2. It remains to show that y1, y2 are in K.
If y1 is on an edge between two run vertices, it is in K. Otherwise y1 is on the edge from u to a with a in H, u not in H. X is in C, so not in H. The segment from a to X meets h in a point z; z is in K since a and X are; and z is on the closed outer side of the line ua, since a and X are.
The line h crosses the line ua only in y1, and R lies on its inner side, so z equals y1 or lies beyond y1 as seen from y2. In the same way either y2 is in K or there is z' in K on h that equals y2 or lies beyond y2 as seen from y1. In all cases the segment y1y2 is contained in a segment with both ends in K. So y1, y2 are in K,
and R ∩ H is contained in K. The argument holds also when R is a segment (then the lines ua and bw coincide, and X, Y lie on its two sides) or a point. ∎
*Program.* X and Y are found in floating point, rounded to integers, and then tested in integers for both conditions; if a test fails a or b is used. The new list is accepted as a region if an integer test shows it strictly convex (all turns left, edge directions
changing between the two half-planes exactly twice, which gives total turning 2π); otherwise its exact integer hull is taken; if that has more than 16 vertices nothing is cut.

**Lemma 7 (halving).** Let R be a region and k an integer. R ∩ {x ≤ k} is the convex hull of the vertices with x ≤ k and the two ends of the chord x = k. Rounding the ends of the chord outwards to integers gives a region that contains it. The same holds for ≥ and for y. The two halves cover R. ∎

**Lemma 8 (linear step).** Let l ≤ δ ≤ u hold for the two coordinates of δ = z_t + s - z_j on the bounding boxes of a state that admits Z'. Then
(l_x+u_x) δ_x + (l_y+u_y) δ_y ≥ F2 - 1 + l_x u_x + l_y u_y.
*Proof.* (δ_x - l_x)(u_x - δ_x) ≥ 0 gives δ_x² ≤ (l_x+u_x)δ_x - l_x u_x, likewise for y; and δ_x² + δ_y² ≥ F² > F2 - 1. ∎
Write these inequalities as a_i·z ≥ b_i in the 2N coordinates z, with integers a_i, b_i. Let L_i ≥ 0 be integers, B the box of all coordinates.
(a) If max over B of Σ L_i (a_i·z - b_i) < 0 then the state admits nothing. (b) Let K > 0 be an integer, σ = ±1, and v = max over B of Σ L_i (a_i·z - b_i) - σK z_c. Then σ z_c ≥ -v/K.
So z_c ≥ floor(-v/K) for σ = +1 and z_c ≤ ceil(v/K) = -floor(-v/K) for σ = -1.
*Proof.* For z admitted, every bracket is ≥ 0. (a) is immediate; for (b) v ≥ -σK z_c. ∎
The maximum over a box of a linear function is a sum over coordinates and is computed in 128-bit integers. The L_i come from a floating-point simplex method and are not trusted. If the new lower bound exceeds the old upper bound the state is refuted; otherwise the region is halved at the bound (Lemma 7) and the useful half kept.

**Lemma 9 (tree).** The program starts from a state and applies cuts, linear steps and halvings. For a halving it treats both halves: if both are refuted the state is refuted; if one is refuted the state is replaced by the other; otherwise nothing is concluded from the trial, and either the tile is left whole ("idle") or
both halves are visited. A state is reported as a *leaf* if all its tiles that are not idle are small, or if the budget is spent. By induction over the tree every set Z' admitted by the start state is admitted by a leaf. The log lists for every leaf the bounding boxes of all its regions, in integers. ∎

**Lemma 10 (enumeration; what a complete run shows).** The sets O are enumerated tile by tile (tile t in or out). A set of tiles taken so far whose state is refuted is dropped with all its extensions: a set admitted by an extension is, restricted to the tiles taken, admitted by the smaller state. If the set consists of k tiles, and one more tile t is added and refuted, the number
C(T-t-1, N-k-1) of its extensions is added to a counter, and 1 for each complete set that is not refuted, whether minimal or not; the run is accepted only if the counter ends at C(T-1, N-1). After that, complete sets not minimal under the listed permutations are left out (Lemma 3c); the number of those that remain is written in the head of the log, and the lines `D` are numbered from 0 to that number less 1. Each remaining set gets a tree and one line `D` in the log after its tree is finished.
If all these lines are present, then every set Z of N points with least distance ≥ f has, after a symmetry, all its points in the boxes of one listed leaf, the point of tile 0 at c. ∎

*Integer sizes.* All coordinates are in [-2^20, 2^29 + 2^20] (range-checked whenever a region is made; the program stops otherwise), shifted ones below 2^30 + 2^21 in absolute value. So squared distances are below 2^62 and cross products below 2^63, and 64-bit arithmetic is exact. In Lemma 8 |a| < 2^32, |b| < 2^63, L < 2^45 + 1, fewer than 2^10 rows;
all sums stay below 2^120, within 128 bits.

## C. From boxes to the exact value

A certificate `exact/cert/nN.json` lists for each packing: an integer polynomial p, an interval with a sign change of p (so p has a root t0 there), the coordinates of the points and m² as polynomials in t with rational coefficients, the list of contacts, multipliers, and a stress.
Every statement below is checked by `exact/check.py` in integers and fractions.

**Lemma 11 (the packing exists).** If |x_i - x_j + s|² - m² ≡ 0 modulo p for every listed contact, and |x_i - x_j + s|² > m² (by interval arithmetic at t0) for every other pair i > j and s in {-1,0,1}², and all coordinates lie in (-0.01, 1.01), and m² < 1/4, then the set has least distance m, and its contacts are exactly the listed ones.
*Proof.* A congruence modulo p gives equality at t0. For s with a coordinate of absolute value ≥ 2 the distance is at least 2 - 1.02 > 1/2 > m. ∎ (p need not be irreducible, and any root in the interval will do: the checker halves the interval keeping a sign change, and everything is shown for one root t0 in the last interval of length ≤ 10^-50.)
Which number m² is: the certificate names an integer polynomial q with q(m²) ≡ 0 modulo p. `check.py` shows that q' has no zero on an interval of length < 10^-30 that contains m² of every packing listed for this N. So q has one root there, and all packings listed for one N have the same m.

**Lemma 12 (isolation).** Let Q = (q_0, ..., q_{N-1}) be such a packing, with contacts a = (i, j, s) and w_a = q_i - q_j + s. For v = (v_0, ..., v_{N-1}) with v_0 = 0 put row_a(v) = w_a·(v_i - v_j) and V = max |v_{i,k}| over points i and coordinates k = 1, 2.
Suppose for every i ≥ 1, k, and σ = ±1 there are rationals λ_a ≥ 0 with -σ v_{i,k} = Σ λ_a row_a(v) + ρ(v) for all v, where the coefficients of the linear form ρ have absolute sum r < 1, and let Λ = Σ λ_a > 0. Let R be the least value of (1 - r)/(4Λ) over all i, k, σ.
If V < R and the set q_i + v_i has all distances ≥ m, then v = 0.
*Proof.* For a contact, m² ≤ |w_a + v_i - v_j|² = m² + 2 row_a(v) + |v_i - v_j|², and |v_i - v_j|² ≤ 2(2V)² = 8V². So row_a(v) ≥ -4V². Choose i, k, σ with σ v_{i,k} = V. Then -V ≥ -4V²Λ - rV, that is V(1 - r) ≤ 4V²Λ. So V = 0 or V ≥ (1-r)/(4Λ) ≥ R. ∎
*Corollary.* If row_a(v) ≥ 0 for all contacts then V ≤ rV, so v = 0. In particular Q is infinitesimally rigid. Each certificate also contains a stress that is exactly in equilibrium and strictly positive on every contact; the theorem does not need it.
The interval bounds for w_a enter r, so the rational multipliers need not solve the equations exactly.

**Lemma 13 (inequivalence).** Packings Q, Q' of N points are inequivalent if for every g in D4 and every a there is a point i such that g(q_i - q_0) differs modulo Z² from q'_j - q'_a for all j. ∎ (A symmetry carrying Q to Q' sends q_0 to some q'_a.) `check.py` shows a positive lower bound of the gap for all 8N pairs (g, a).

**Lemma 14 (matching).** Let a leaf have boxes B_1, ..., B_N. Suppose that there are a packing Q of the certificate, g in D4, and a bijection b from the points to the boxes, with integer shifts s_i, so that every coordinate of z_i - z_0 - s_i - g(q_i - q_0) is, for all z_i in B_b(i) and z_0 in B_b(0), less than R in absolute value.
Then every set with one point in each box and least distance ≥ m is equivalent to Q.
*Proof.* Apply Lemma 12 to the packing gQ (its rows are those of Q turned by g; the bound is the same since g permutes the coordinates up to sign), translated so that point 0 is z_0. ∎

**Theorem 15.** Let m be the number in the table of the paper for one of the eighteen cases. Then the greatest least distance is m, and the optimal packings are, up to equivalence, exactly the ones in the certificate: one in each case, and three for N = 16 on the square torus.
*Proof.* It is at least m by Lemma 11. Let Z be a set of N points with least distance ≥ m. Since f < m (checked in fractions by `check.py`), Lemma 10 applies: Z is equivalent to a set in the boxes of a leaf. Every leaf is matched (Lemma 14), so Z is equivalent to a listed packing and has least distance exactly m. The three packings for 16 are pairwise inequivalent (Lemma 13) and have the same m. ∎

## D. What the programs check

*A control that is not part of the proof.* If the engine cut away too much, some boxes would be missing and all others would still match. So `exact/images.py` takes every packing, turned in all 8 ways and with each of its points at the centre of tile 0, and looks for it in the logged boxes:
none of these 8N (for 16: 384) sets is missing in any run. It cannot see errors smaller than a box: a threshold too large by a factor 1.00001, or an error of P/4000 in only those image shifts that are positive, goes unnoticed at the box size used. (The same error in all shifts is seen, `results/controls.txt`.) 

| Program | Trusted? | What it establishes |
|---|---|---|
| `engine/torus.cpp` (+ `kernel.inc`, `solver.inc`, `lp.inc`), frozen by `engine/SHA256SUMS` | yes | Lemma 10 for one (N, f, tiles): cuts, halvings, linear steps, enumeration |
| `engine/tiles.py` | no | proposes tiles; the hypotheses of Lemmas 2 and 3 are checked by `check.py` |
| `exact/make_cert.py` | no | proposes certificates |
| `exact/check.py` | yes | Lemmas 2, 3 (hypotheses), 11 to 14; F2; pattern count; completeness of the logs |
| `exact/tilings16.py` | not needed | a separate count of the packings of 16 (output in `square_5_16/results/tilings16.txt`) |
| `exact/images.py` | not needed | the control above |
| `second/` | not needed | a second proof of the same values and packings: other tiles, other cuts, own checker. The version for the square torus was written from Part 1 of this text by a language model that had not seen the first program; the version for the triangular torus was written with knowledge of the first program for it |

The trusted base of the first proof is: the engine (about 270 long lines, 27,000 characters), the C++ compiler, `check.py`, and Python's integers.

# Part 2: the triangular torus

Only what changes is proved again; lemma numbers are those of Part 1. The certificates of the triangular torus are in `triangular_2_15/exact/cert/` and `larger/tri/exact/cert/`.

## Definitions
- **Torus.** T = R²/L, L spanned by e1 = (1,0), e2 = (1/2, √3/2). We write points in *lattice coordinates*: (u,v) stands for u e1 + v e2. Then L = Z², and the squared length is **q(u,v) = u² + uv + v²**, with B(x,y) = x1y1 + x2y2 + (x1y2 + x2y1)/2 the bilinear form, q(x) = B(x,x).
- **Distance** of x, y in T: the minimum over s in Z² of √q(x - y + s). **Least distance** of a set of N points: the smallest distance of two different points. **d(N)**: the largest least distance of N points (it exists, by compactness).
- **Symmetries.** x -> Ax + c, c in T, A one of the 12 integer matrices with q(Ax) = q(x) (the group D6). Two sets are *equivalent* if a symmetry carries one to the other; mirror images count as equivalent.
  (The 12: the images of e1, e2 are two of the six vectors ±e1, ±e2, ±(e1-e2) of length 1, at 60 degrees to each other: 6 · 2 choices.)
- **Claim for N.** d(N) = m, and every set with least distance m is equivalent to the one listed in `exact/cert/nN.json`.

## What changes against the square torus
q is a positive definite form with integer values on Z², so all distance tests stay integer tests. "Convex", "side of a line", "hull", "chord", "area ratio" are affine notions and do not depend on the form.

- **Lemmas 1, 2, 7, 9, 10:** unchanged (thresholds, cover by matched edges and total area P² in lattice coordinates, halving, tree, enumeration). Lemma 2 uses no lengths.
- **Lemma 3 (patterns).** D4 is replaced by D6; the condition f < 1/2 by "every tile has diameter < 1/2", which `check.py` tests. It is used so: if two tiles have the same vertices modulo Z² they are translates by one lattice vector. For let vertices a, b of one correspond to a+s, b+s' of the other;
  then s - s' is a lattice vector of length < 1/2 + 1/2 = 1, so s = s'. The rest of the proof is as in Part 1.
- **Lemma 4:** the shifts used are {-2,..,2}². Leaving out a shift or a pair only leaves out a true inequality.
- **Lemma 5, 6 (dead points, cut).** {p : q(p - w) < F²} is an open ellipse in lattice coordinates, convex; the greatest value of the convex function q(p - ·) on a polygon is at a vertex. So K is convex and the proof of Lemma 6, which uses only convexity and sides of lines, holds as it stands. The points X, Y are proposed in floating point and tested in integers.
- **Lemma 8 (linear step).** Let δ = z_t + s - z_j, δ_w = δ_x + δ_y, and l ≤ δ ≤ u for the three numbers δ_x, δ_y, δ_w (from the least and greatest x, y and x + y on the vertices of the two regions). Then
  **(l_x+u_x)δ_x + (l_y+u_y)δ_y + (l_w+u_w)δ_w ≥ 2(F2 - 1) + l_x u_x + l_y u_y + l_w u_w.**
  *Proof.* 2q(δ) = δ_x² + δ_y² + δ_w², each square is ≤ (l+u)δ - lu on [l,u], and q(δ) ≥ F² > F2 - 1. ∎ Parts (a), (b) as in Part 1.
- **Integer sizes.** P ≤ 2^27 (checked by the engine), so regions lie in [-2^20, 2^28 + 2^20]² and shifts are at most 2^28. Differences are below D = 2^29 + 2^22, q ≤ 3D² < 2^61; in Lemma 8 |a| ≤ 6D < 2^32 and |b| ≤ 2·2^54 + 6D² + 6D·2^29 < 2^63. The 128-bit sums are as in Part 1.
- **Lemma 11 (the packing exists).** As in Part 1 with q, and with m² < 0.72: all coordinates lie in (-0.01, 1.01), so for a shift with a coordinate of absolute value ≥ 2 some coordinate of x_i - x_j + s is ≥ 0.98 in absolute value, and q(x,y) = 3x²/4 + (x/2 + y)² ≥ 3/4 · 0.98² > 0.72. Images of one point are at distance ≥ 1 > m.
- **Lemma 12 (isolation).** For a contact with vector w put row(v) = 2B(w, v_i - v_j) = (2w1+w2)(v_i-v_j)_1 + (w1+2w2)(v_i-v_j)_2, V = the greatest |v_{i,k}| in lattice coordinates, v_0 = 0. If the distance does not fall below m then m² ≤ m² + row(v) + q(v_i - v_j), and q(x,y) ≤ 3 max(|x|,|y|)² ≤ 12V².
  So row(v) ≥ -12V², and the argument of Part 1 gives v = 0 for V < **R = min (1-r)/(12Λ)**. ∎
- **Lemmas 13, 14** (inequivalence, matching): with the 12 matrices g of D6. One change is needed: D6 does **not** keep the maximum norm (D4 does), so R cannot be used for the turned packing gQ directly. Let the box deviations be D_i = z_i - z_0 - s_i - g(q_i - q_0).
  The set g⁻¹(Z - z_0) is equivalent to Z, has the same least distance, and its deviations from Q (modulo Z²) are g⁻¹D_i. `check.py` applies g⁻¹ to the intervals of D_i and demands that all entries are below R. Then Lemma 12, for Q itself, gives g⁻¹D_i = 0. ∎


# Part 3: the larger cases (square 17, 18; triangular 17, 18, 20)

The programs are in `larger/`. The proof is that of Parts 1 and 2, with one change in the enumeration.

## Sharing out the enumeration
The engine for the smaller cases walked the whole tree of tile patterns in every slice and dealt out the finished patterns. Now the tree itself is dealt out.
Tiles are decided in the order 1, 2, ..., T-1 (in or out). A node at which tile SPL is next to be decided, with fewer than N tiles chosen, is a *cell*. Cells are numbered in the order of the walk, and slice i of s takes the cells with number ≡ i mod s.
Everything counted or kept above the cells (a set refuted, or complete, before tile SPL is reached) belongs to slice 0.

**Lemma 10' (replaces the counting in Lemma 10 of Part 1).** Let the slices 0, ..., s-1 all be complete, of the same program, input, s and SPL, and let the sum of their counters `covered` be C(T-1, N-1). Then every pattern was refuted or is an open pattern of exactly one slice, or is not minimal under the listed symmetries.
*Proof.* The walk above the cells depends only on the input, so all slices number the cells alike and each cell is walked by exactly one slice. Each pattern containing tile 0 is counted when a refuted set first contains it (with all its extensions, C(T-t-1, N-k-1)) or when it is complete.
The branches in and out are disjoint, so no pattern is counted twice in one walk, and none by two slices. Total C(T-1, N-1) means that none is missing. ∎
`check.py` checks: same header (with SPL) in all slices, slices 0..s-1 present once, in each the open patterns 0..k-1 finished once, no pattern in two slices, the sum of the counters.

## Settings
Tiles T, threshold f, WLP (0.12, was 0.2: from which region size on the linear step is tried) and the size of the final boxes. The proofs hold for every value of these. The kernel, the linear step, the tree and the exact last step are unchanged; `exact/check.py` differs only in the bookkeeping above.


`single_walk.py` removes the assumption that all slices number the cells alike: one process walks the whole tree without slices and compares its list of open patterns with the stored output. Its results are in `single_walk.txt`.

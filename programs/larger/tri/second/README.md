# Second search program: method

`search.rs` looks for all sets of N points with least distance at least f. It uses floating-point numbers, and it never reads the stored packings. `check.py` reads its output and works with fractions. No person has checked this program or this text.

**Tiles** (`tiles.py`). Rectangles in rows, some rows shifted by half a tile; point 0 is at the centre of tile 0. That they cover the torus is shown with fractions: the areas add up to the area of the torus and the interiors are disjoint.

**Error bound.** Each stored region has vertices p_0, ..., p_(n-1). The program keeps this property: there are exact points p*_i with |p_i - p*_i| <= (number of cuts) * 2^-48, in weakly convex position in the same cyclic order, and the point of the packing lies in their convex hull. At most 50,000 cuts per region are allowed, and the program stops if there are more. So the error is less than 2 * 10^-10. Every decision keeps a margin of at least 10^-9.

**The four steps.**

- *Cut.* K is the set of all points nearer than f to every vertex of the other region. It is convex. For a run a, ..., b of vertices in K the program chooses X on the edge before a and Y on the edge after b, both in K. The convex hull of X, a, ..., b, Y lies in K and is removed. What is left is again a convex polygon.
- *Split.* A region is divided by a chord between two points X and Y of its boundary. Both parts use the same X and Y.
- *Linear refutation.* Let n be a unit vector and h the largest component across n of z_i + s - z_j over the two regions. A distance of at least f means n.(z_i + s - z_j) >= sqrt(f^2 - h^2) on the side in question. A combination of such inequalities with non-negative multipliers that no points of the regions satisfy excludes the state. The simplex method only proposes the multipliers.
- *Linear shrink.* The same inequalities bound a linear function on a region, and the part beyond the bound is cut off.

**Counting.** The next tile is the undecided one with the smallest region left. A dropped branch adds its number of patterns, a binomial coefficient, to a counter. At the end the counter must be C(T-1, N-1). Of the images of a pattern under the symmetries of the tiles, the largest is kept.

**The reader** (`check.py`) checks tiles, counters, one finished line for each open pattern, and the packings. It checks that every list of boxes left over belongs to a packing, and that every image of every packing lies in a list.

`cases.txt` holds N, the tiles and the size of the boxes. `controls.py` plants errors; its output is in `logs/`.

**On the triangular torus.** The search uses orthogonal coordinates with the periods (1, 0) and (1/2, sqrt(3)/2). The number sqrt(3)/2 is rounded once, with an error below 2^-53, which is inside the error allowed for each vertex. The output gives the range of the lattice coordinates over each region, widened by 10^-9, and `check.py` then works with u^2 + uv + v^2 in fractions.

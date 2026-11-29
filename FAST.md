# Making refsolve O(n^2)

The slow solver applies every move to the full cube.  There are O(n^2)
moves and a slice move touches O(n) centre orbits, so it is O(n^3).
The fast solver still *emits* every move (O(n^2) of them, O(1) each for
counting, output, wings, corners), but it never applies a move to the
centre grid.  Centres are updated per class of orbit, lazily.

## 1. Reorder: finish a band before starting the next

After band B (rows lo..hi) the slow solver leaves the same-band orbits
(r, r') and, for odd n, the middle-line orbits (r, mid), r in B, for the
end.  The fast solver (and, so that the two can be compared move for
move, the slow solver too) solves them with pure 3-cycles right after
band B.  Then after every band:

    every centre orbit with both depths >= lo is solved.

Solved inner orbits never need updating (the onion keeps the solved
inner region solved, up to the frame), and pure 3-cycles change nothing
but their target orbit.

## 2. Orbit classes relative to a band

For band B, a depth x is S (shallower than lo: unsolved, not turned
except at depth 1), R_i (row i of the band), D_c (deep column c), or M
(the middle layer, odd n, turned in pattern group 0).  An orbit (a, b)
with a < b is changed by a stage only through the moves that touch
layer a, layer b, or depth 1.  The orbits that are not yet solved are:

| class        | count     | how its stage perm is found            |
|--------------|-----------|----------------------------------------|
| (R_i, D_c)   | 2 w D     | hooks: the planned perm (rp or on[role]) |
| (S, S)       | O(n^2)    | outer moves only: the frame rotation    |
| (S, R_i)     | 2 w O(n)  | compressed cube (below)                 |
| (S, M)       | O(n)      | compressed cube                         |
| (S, D_c)     | 2 D O(n)  | prefix products (below)                 |
| (R_i, R_j), (R_i, M) | w^2 + w | compressed cube; solved after B   |

**Compressed cube.**  A small cube with the layers that matter
(depth 1, one representative S layer, the w rows, the middle) on both
sides, about 2w + 6 layers.  The stage's moves are applied to it,
except the deep column turns, which do not touch these classes.  Each
move costs O(w), and the moves are the ones being emitted anyway, so
the total is O(w * moves) = O(n^2).

**Prefix products for (S, D_c).**  Such an orbit sees only the depth-1
moves, plus the near turn of column c (in the group of its near
pattern) and the far turn (in the group of its far pattern).  A depth-1
move acts on every centre orbit with the same 24-perm (the face's
4-cycle).  So with P_k the product of the depth-1 moves up to point k
of the stage, the stage perm of (S, D_c) is

    P_end P_f^-1  T_far  P_f P_n^-1  T_near  P_n

(taken in Gray order).  Here n and f are the column-turn points of its
two groups, and T_near and T_far are fixed perms.  The P_k for all
present groups are computed once per stage, in O(2^w) time.  Each
column then costs O(1) per stage.

## 3. Lazy perms per layer

The (S, x) classes have O(n) orbits each, and every one of them gets the
same perm.  Applying that perm to each orbit, at every band, would be
O(n^3).  So for each layer x and each role (orbits (a, x) and (x, a),
a < x) keep one lazy perm Lambda_x.  The stored state of an orbit is
then

    true(a, x) = Lambda_x * stored(a, x)          for a < x.

This holds because, until a's own band, a is S in every band, so every
orbit (a, x) with a < x has received exactly the class perms of
(S, x).  At band B:

* Update Lambda_x for every layer x with its class perm for the band:
  the rotation if x is S, the compressed-cube perm if x is a row or
  the middle, the prefix-product perm if x is deep.  This is O(n L)
  per band, O(n^2 L / w) in all.
* Materialise the 2wD hooks (r, c) = Lambda_c * stored(r, c), plan
  them, and apply their planned perms stage by stage: O(w D L).
* Hooks end solved (= ref): mark them solved.
* Materialise (R_i, R_j) and (R_i, M) from the compressed cube and
  solve them with 3-cycles (applied directly to the orbit; the emitted
  moves still go to the sink).

## 4. Everything else

* Wing orbit k changes only with turns at depth k.  Apply each emitted
  slice move to its wing orbit, O(1).  Corners, middle edges and
  centre-centres change with depth-1 and middle turns only, O(1).
* The initial wing-parity slice turns (at most n/2) are applied to the
  full grid: O(n^2).
* Corners: outer turns keep one-colour faces one colour.  Wings:
  their algorithms keep centres on their faces.  Neither touches the
  centre state.
* Memory: one 24-byte orbit per (r, c), as in xcube: O(n^2).

## 5. Testing fast against slow

* Same seed: the two must emit the *same* move sequence.  Every
  decision depends only on orbit states, so any wrong state shows up
  as a different move.  Compare a running hash, and the full
  sequence for small n.
* With -T, at each band start, compare every materialised hook and
  lazy class against the slow cube's getorbit, and stop at the first
  difference (it names the class and the stage).
* At the end, materialise every orbit and check it is solved.

# refsolve: onion reference solver

Solves the n x n x n Rubik's cube for any n (from 2 to past 2^30 in
estimate mode), with the centres done by the **onion** method: bands of
depths from the centre outwards, each band's oblique orbits solved by a
chain of "stages" (one column turn per deep layer per stage, grouped by
row pattern), giving about L/(4w) n^2 moves for chains of L stages and
bands of width w ~ lg n.  This repository is self-contained: C++17 and
make, nothing else (two optional extras fetch data from GitHub).

## Quick start

    make                        # about 30 s
    ./refsolve -T 13            # self-test: solves and checks n = 2..13
    ./refsolve 64               # solve a random 64-cube (seed 1)
    ./refsolve -s 64            # the same, slowly, with a full replay check
    ./refsolve -e 1048576       # estimate the moves for n = 2^20 (no solve)
    ./refsolve -w -e 4096       # proven worst-case bound instead

A solve prints one summary line, `N <n> moves <merged> (raw <raw>), ...`,
then a line with the band plan, time and check.  Merged moves (same-axis
turns combined, cancelled layers removed) are the metric throughout.
Full solves keep the cube in memory (about 6 n^2 bytes plus the moves),
practical to n ~ 65536; beyond that use `-e`.

A whole-cube solver for the n x n x n cube (n >= 2, odd or even), built
to show the onion centre method end to end.  It is simple and
single-threaded, and it checks itself.  By default the centres are
tracked in O(1) per move (FAST.md), so a solve is O(n^2); `-s` instead
applies every move to the whole cube, O(n^3), with the same moves, and
checks the solution by replaying it.  Options follow brobdicube's names
where they overlap.

## Build and run

    make
    ./refsolve 20              # solve a random 20-cube, report moves
    ./refsolve -M 10 33        # 10 random 33-cubes, with the average
    ./refsolve -r 200 -o 12    # 200 random moves, print the solution
    ./refsolve -i 9 < scr.txt  # scramble moves from stdin
    ./refsolve -f 9 < fl.txt   # facelets from stdin (URFDLB, n*n each)
    ./refsolve -e 1000000000   # estimate moves for a 1e9-cube
    ./refsolve -P 64 1e9       # estimates for 64, 128, 256, ...
    ./refsolve -w -e 4096      # worst case instead of average
    ./refsolve -s 40           # slow: every move on the whole cube, checked
    ./refsolve -S -d 40        # per-phase statistics, every band
    ./refsolve -seed 7 40      # another random cube
    ./refsolve -g 128          # greedy band layout (default: DP)
    ./refsolve -B both -e 4096 # greedy and DP layouts, estimated
    ./refsolve -plain 128      # onion only, even in a CERT/GULLI build
    ./refsolve -c nets/hg5.chain 64   # one chain only (default: all)
    ./refsolve -T 13           # self-test, sizes 2..13

Moves use brobdicube notation: `kF` turns the single layer at depth k
from face F (`F` alone is depth 1), with `'` and `2` as usual.
Output lines start with a space.  Two counts are given: raw (moves as
emitted) and merged (consecutive same-axis turns combined, with layers
whose turns cancel removed; this is the metric used throughout).

## Optional: certified solvers ("work harder on smaller cubes")

    make clean ; make CERT=1
    ./refsolve 40                                # -C get is the default
    ./refsolve -C path/to/obliques/certificate 40    # a local clone
    ./refsolve -plain 40                         # without them

A CERT=1 build uses the certified solvers by default (as `-C get`);
`-plain` turns them (and gullicube, below) off for an onion-only solve.
With `make CERT=1` and `-C dir` (the `certificate/` directory of
https://github.com/rokicki/obliques, whose `pools/` beside it are also
read; `-C get` fetches both with a sparse git clone into
`~/.cache/refsolve/obliques`, about 60 MB, nothing of it in this
repository), three certified stage solvers come in, with proven bounds
per orbit:

* x-centre orbits (d, d): 44, in place of the 3-cycle leftovers
  (`cert.cpp`);
* wings: the certificate's relative 3-cycle lines (`wing/relcycles.txt`,
  longest 9; also `cycles.txt` and the wing algorithms) join the batched
  3-cycle library; with the pair lines of `wing/relpairs.txt` (two
  orbits that both need a 9-move 3-cycle share one line of at most 17)
  a step costs at most 8.5 per unit of need: 102 an orbit + 6 once
  (one unpaired orbit a round), + 20 once for the frame (12 3-cycles at most; the solver
  uses the fewest, need = (24 - odd cycles) / 2).  For each 3-cycle the
  library takes the line with the least slice moves + w x outer moves;
  the solve uses the one w with the lowest expected moves for its
  number of wing orbits, or with -w the lowest proven bound (short
  lines win on small cubes, few slice moves on large ones, where
  batching pays the outer moves once a round; the average crossover is
  near n = 2048-4096, the worst-case one between 4096 and 16384).
  Trying every w and keeping the shortest saved under 0.6% of the wing
  moves at 6x the wing time (`REFSOLVE_WINGALL=1` still does it).  The certificate's staged wing method
  (162, or 155 on even orbits) is dominated and not used;
* oblique pairs (p, q) / (q, p) of the inner subcube: 69 a pair, used
  tentatively (`certobl.cpp`, the P = 80 small certificate with
  certsolve's boundary choice: 1ud + 2ud <= 33, 3ax + 4op <= 38
  guarantees 71; 69 is proved, but not yet that this search reaches it).  The plain table
  lines are tried first; the search for an alternative first-stage
  line runs only when they exceed the budget, and its actions (pool
  algorithms) are built on first use.  These lines may change wing
  parity; after the centres, every orbit left odd is fixed at once by
  S D2 S D2 S D2 S D2 S (S = a quarter turn of each such orbit's slice;
  4 + 5 per orbit, keeping centres, corners and the other orbits).
  `-Co 0` leaves the pairs out.

With the certified pairs the DP's inner subcube (the innermost band,
no onion) is solved by them, its x-centres by the certified diagonal
solver and, for odd n, its middle lines (r, mid) by the certified mid
solver (certificate/mid: stages none..UD and UD..LFRB, worst 18 + 21 =
39 per orbit; same concise rule as the diagonal, lines checked on a
5x5x5).  The worst-case bound then equals certsolve's exactly,
P k(k-1)/2 + (D + W) k + 30 for even n and P k(k-1)/2 + (D + M + W) k
+ 30 for odd n (P = 69, D = 44, M = 39, W = 107), up to the first onion
band (n = 137 odd, ~136 even), and is lower beyond (n = 201: -11,895;
n = 511: -578,079).

The certified x-centre, middle-line and wing solvers are used in
average mode too, because they are also the cheapest on average
(`tools/lcmeasure`, 2000 random orbits each):

| orbit | 3-cycle beam (-L 4) | -L 64 | certified |
|---|---|---|---|
| x-centre (d, d) | 64.7 | 61.7 | 36.0 |
| middle line (r, mid) | 63.0 | 60.3 | 31.8 |
| wing, 1-64 orbits | 98-94 (plain library) | | 67-64 (with the lines) |

The certified pairs average 65.1 moves a mirror pair (the 3-cycle pair
beam: 103.5 at -Lp 1, 95.9 at -Lp 4), but they serve only the inner
subcube: their lines keep the orbits of shallower depths, not deeper
ones, so in a band they would undo the onion's solved hooks.  With
gullicube (below) the inner subcube is gullicube's in average mode.
The run header names the solver used for each kind of orbit.

The first run rebuilds the stage tables from the small certificates,
single-threaded (x-centre tables about 10 minutes, mid tables about
40 minutes (114M positions), the four pair
tables longer, about 1.6 GB on disk), cached in `~/.cache/refsolve`
(or `-Cc dir`); later runs load them.  Without CERT=1 none of this is
compiled, and a plain build rejects `-C`.

## Optional: gullicube's centre solver (inner subcube and band squares)

    make clean ; make GULLI=1          # fetches gullicube into ext/gullicube
    ./refsolve 128                     # uses ext/gullicube/data by default
    ./refsolve -plain 128              # without it

A GULLI=1 build uses gullicube's solver by default, with the data of
the gullicube make fetched (`-I dir` for another copy; `-plain` for an
onion-only solve).

`make GULLI=1` compiles gullicube's centre solver (pair, diagonal and
mid beams with finish tables, one merge; from `GULLISRC`, default
`ext/gullicube/src`, which make fetches from
https://github.com/rokicki/gullicube at a pinned commit, about 35 MB) into the executable (`gulli.cpp`, C++20,
single-threaded), and `-I datadir` (its `*.cls` data) makes it the
inner-subcube solver for average-case solves (`-Ib w`: beam width,
default 16; `-time s` instead picks the width by gullicube's own time
budget: probes at widths 1, 2, 4, ..., then the widest its calibrated
curve predicts to fit).  The DP's core is 80-83 depths at every n from
200 to 65536 (a ~168-cube), where width 16 takes ~86 s single-threaded
(widths 4/8/16/32: 23/42/86/172 s, 25.3/24.5/23.8/23.3 moves per
orbit).  Its cost per size is sampled once (to 128 depths; flat per
orbit beyond) and cached.  It has no
proven bound, so worst-case plans do not use it.  Measured (DP
layout): n = 64 26,945 moves (plain 45,725), n = 128 101,268 (138,775).

In average mode gullicube also solves each band's same-band square (the
w(w-1)/2 mirror pairs and w x-centres of depths lo..hi, and the middle
line when the onion left it): a (2w+2)-cube, at 27-30 moves an orbit
against about 52 for the 3-cycle leftovers (with the certified
x-centres), so every band uses it (w = 1: 30.5 against 36.0).  The
planner compares the two expected costs per band (`-Iq 0`: leftovers
only).  Its centre algorithms keep every other orbit, deeper and
shallower; checked by replayed solves.  Solves (moves, default against
`-Iq 0`): n = 256 352,733 / 361,142; n = 257 355,925 / 361,267;
n = 1024 3,859,219 / 3,915,424.  Estimates: -1.6% at n = 256, -1.4% at
1024, -0.7% at 4096, -0.1% at 65536.

When the plan is one inner subcube (no onion band; in average mode up
to n = 160-175), the edges go first, with the centres free:
gullicube's frame-free wings (each wing orbit only *paired* relative to
a reference, odd n: the middle edges after orienting the centre
centres; even n: orbit 0, paired first without OLL / PLL parity; a
joint beam over groups of up to 64 orbits, `src/full/freewings.h`),
then a two-phase 3x3 solve; gullicube's centre algorithms then keep
them.  About 19-20 moves a wing orbit + 24, against ~65 + parity + 21
for the wings relative to the frame (`tools/fecost`, 3-8 random cubes
per size, gives the planner's cost table).  The DP adds the difference
to an inner subcube that covers the whole cube, so it may plan no band
where it otherwise would (n = 160: 3 bands without).  Solves (seed 1,
checked; edges first / `-Fe 0`): n = 64 24,612 / 26,045, n = 65
25,353 / 26,669, n = 128 96,684 / 99,328, n = 160 152,154 / 153,035;
estimates 24,636, 96,748 and 151,436 at 64, 128 and 160.  The
frame-free method builds its tables on first use (4-13 s) and takes
~35 s for its edges at n = 128 single-threaded.  No proven bound, so
worst-case plans keep the usual order.

## Solve order

0. **Edges first, frame free** (average mode, plans with no onion band
   only; above): wings, corners and middle edges by gullicube's
   frame-free method; steps 1 and 4-5 then have nothing to do.
1. **Wing parity.**  Each wing orbit with an odd permutation gets one
   slice quarter turn.  Nothing later changes wing parity (onion
   stages turn each layer from both sides alike, and 3-cycles are
   even), except the certified pair lines (see above).
2. **Centres** (`onion.cpp`).  Bands of depths, from the centre
   outwards.  For a band with rows R, and deep layers D (deeper than R),
   the hook orbits (r, c) and (c, r) are solved by the chain
   of stages: each orbit gets one on/off bit per stage from the
   planner, and each stage turns every deep column once, grouped by row
   pattern.  For odd n the middle-line orbits (r, mid) of the band
   rows ride along: the middle layer, turned once per stage anyway, is
   turned in the group of the rows whose middle-line orbit takes that
   stage on (each stage gives such an orbit a double 3-cycle; the
   phase planners on those menus reach every state).  This costs
   almost nothing beyond a few more groups (-Lm 0: the old way, by
   leftovers; the innermost band, with no deep layers, always uses
   leftovers).  Then the same-band orbits are solved: in average mode
   with gullicube, by gullicube as a (2w+2)-cube (above); otherwise by
   pure 3-cycles (`leftover.cpp`): fewest
   3-cycles for the colours, then a beam (-L, default 4) over their
   order and realisations so that setups cancel (about 63 merged moves
   an orbit).  Mirror orbits (r, c) and (c, r) are planned together
   (-Lp, default 1): one slice commutator can advance both (about 104
   moves a pair against 128).
3. **Colours** are renamed so the centres carry the standard colours
   (the onion leaves the cube in some rotation; the frame).
4. **Wings relative to the frame** (`wings.cpp`).  The frame (corners,
   middle edges, every other wing orbit) moves only by outer turns, so
   each wing orbit is solved relative to it, tracked on a 7x7x7
   stand-in (on even n its edges are virtual, with the corners'
   parity).  Orbits made odd after step 1 (certified pairs) first get
   the shared parity fix S D2 S D2 S D2 S D2 S (4 + 5 per orbit).  Then
   at most 12 relative 3-cycles per orbit (the fewest), batched across
   depths; a line's outer turns need no undo.  Lines: brobdicube's
   base algorithms, and with -C the certificate's (`relcycles.txt`,
   longest 9: 108 an orbit).
5. **The frame** as one 3x3x3, two-phase with outer turns only
   (`corners.cpp`): phase-1 solutions are tried in order until the
   total is at most 20 (worst cases count 20, the bound when run to
   the end; with its effort limit, 300 phase-1 solutions, a position
   may take a few more, which the self-test reports).  This solves the
   corners, the middle edges and every wing orbit with them.

The final cube is checked, and in the self-test the emitted solution is
replayed on an independent sticker simulator (`stickercube.cpp`).

## Files

| file | what it does |
|------|--------------|
| `util`, `moves` | basic types, move parsing and printing |
| `xorbit.h`, `threecube.h`, `xcube` | cube state (from brobdicube): one 24-element orbit per centre class, wings, a 3x3x3 for corners |
| `stickercube` | independent 3D sticker simulator (tests only) |
| `sink` | where moves go: apply, count raw and merged, print |
| `stage` | onion stage files, executing a stage, measuring its effect on hook orbits |
| `planner` | which stages each orbit must take (backward reachable sets) |
| `chain` | a chain file: phases of stages, frames, planners |
| `bands` | the band layout (width rule, average or worst case) |
| `onion` | the band loop |
| `cycles` | solving a permutation with 3-cycles |
| `leftover` | pure 3-cycle libraries for centre orbits |
| `corners`, `wings` | the 3x3x3 part and the wings |
| `inner.h` | the inner-subcube solver interface |
| `cert`, `certobl`, `certcommon.h` | optional (make CERT=1): certified x-centre, wing and oblique pair stages |
| `gulli` | optional (make GULLI=1): gullicube's centre solver for the inner subcube and band squares |
| `solve` | the whole solve, and the self-test |
| `estimate` | move counts for any n without solving |
| `main.cpp` | options |
| `tools/` | `bandcheck` (estimator formula against the executor), `stagedump` (a stage's effect), `allpat` (the worst-case band bound against brute force), `gaincmp` (its class bound against the exact one); `make tools`.  `lcmeasure` (average moves per orbit of every leftover, certified and gullicube solver): `make CERT=1 GULLI=1 tools/lcmeasure`; `fecost` (gullicube's frame-free edges against n): `make GULLI=1 tools/fecost` |
| `nets/` | the stage nets and chains (all loaded by default; cheapest `nets/hg5s150.chain`: hg5 with the 17-stage xx0011 net from search s150, 1-2% under hg5 at every n) |

## Estimates

`-e` and `-P` predict the merged move count without solving.

* Average case: the onion part is an exact formula (`bandmath.h`): the
  merged count of a band splits into pieces that depend only on
  neighbouring row-pattern groups, measured by running the real stage
  executor into a merge counter, weighted by exact probabilities from
  the planners' bit probabilities.  It matches the executor move for
  move except when some stage has a single group (tiny D w; a move or
  two).  Leftovers, wings and corners use sampled per-orbit costs.
* Worst case (`-w`): a proven upper bound.  A band with at least as
  many columns as row patterns (2D + [odd] >= 2^w; nearly every band at
  large n) is charged the merged count of its stage walk with every
  pattern present (fixed Gray order: from one group to the next only
  the changed rows turn), from the same exact split as the average
  case, plus the most that leaving groups out can add: an exact
  maximum over the sets of groups present, by a dynamic program along
  the Gray order (`tools/allpat` checks it against every set for
  w <= 4 and random sets up to w = 10, on every chain; at most a few
  hundred moves a stage at w = 14).  Past w = 22 the 2^w groups are not
  visited: the walk counts come in closed form from the reflected Gray
  code's recursion, and the subset gain is bounded by summing, over
  classes of groups (low 7 bits, weight of the rest), the best single
  gap starting there (`tools/gaincmp`: never below the exact maximum on
  any chain, about 1e-4 of the band overhead above it).  Runs merging across a joint only
  lower the count, so the split is an upper bound.  Narrower bands keep
  the raw-count bound (each group's full setup and undo).  Until
  2026-11-30 every band used the raw bound, which ignores the Gray
  cancellation and charged 2.4x (w 4) to 6.5x (w 13) the real overhead,
  so the worst-case plans kept bands at width 9 or less
  (`REFSOLVE_OLDWORST=1` restores it).  Worst case / average, whole
  solve: n = 1024 1.114 (was 1.414), 4096 1.063 (1.347), 32768 1.026
  (1.277), 65536 1.020 (1.260), 262144 1.015 (1.235), 2^20 1.012
  (1.213), 2^30 1.009 (1.156).
* The bands are laid out by dynamic programming (a chain per band; the
  default, `-B dp`) or by a greedy rule (`-g` / `-B greedy`); plans
  print as width x count runs from the centre out.
* Speed.  The planner evaluates the average-case formula exactly for
  D <= 64 deep layers and, above that, by a cubic in log D through grid
  points 2^(1/8) apart (error well under a move).  Grid values are
  computed when first needed and kept for the run (no disk cache).
  Bands narrower than 12 rows use the exact formula; wider ones assume
  the row-pattern groups occur independently (exact marginals), which
  turns a stage into a recursion over the reflected Gray code, O(w^3)
  instead of ~2^w: within about 1e-5 of the band's moves at w = 12-13
  and 1e-7 or less from w = 16 on (`REFSOLVE_EXACT=1` forces the exact
  formula everywhere, at ~2^w per stage).  A DP estimate from scratch
  takes about 4 s at n = 2^20 and 22 s at n = 2^30; widths up to
  `-Wmax` (default 30).

DP solves against the DP average estimate (whole solve, one random
position each, seed 1):

| n    | estimate   | solve      |
|------|------------|------------|
| 64   | 48,983     | 48,879     |
| 256  | 425,657    | 425,153    |
| 1024 | 4,251,060  | 4,248,895  |
| 4096 | 48,429,500 | 48,424,813 |

(Before the leftover planners: 52,696, 444,659, 4,351,743 and
48,946,158 moves.  The n = 4096 solve takes about 3 minutes, mostly
the mirror-pair planner; -Lp 0 skips it.)

Against actual solves (4 solves each, greedy layout, older estimator):

| n  | estimate | actual average |
|----|----------|----------------|
| 16 | 7020     | 6903           |
| 17 | 7922     | 7837           |
| 32 | 21404    | 21170          |

For large n the count tends to L / (4 w) n^2, with L stages per chain
and band width w.  The greedy layout (`-g`) gives each band the
width with the lowest exact cost per depth (onion plus leftover moves,
divided by w), by a local search starting from a simple cost model
(`-cg`, `-K`; `-cgw` uses the model alone, the rule before 2026-11-29,
which picked about one width too narrow: 3-6% more moves from n = 128
on).  Widths are capped by `-Wmax` (default 30; it was 11 until
2026-11-29, which made large estimates Theta(n^2)).

## Caches

Bit probabilities are cached in `nets/<chain>.bits` and leftover
(3-cycle) costs in `nets/leftover.cost` (both shipped).  The band
costs are not cached: they are computed on each run (seconds, see
Estimates).

## Related

* brobdicube (https://github.com/rokicki/brobdicube): the O(n^2 / lg n)
  solver this one borrows notation, cube representation and base
  algorithms from; option names follow it where they overlap.
* gullicube (https://github.com/rokicki/gullicube): beam solver used
  optionally for the inner subcube (GULLI=1).
* obliques (https://github.com/rokicki/obliques): certificates for the
  optional certified stages (CERT=1, `-C get`).
* slotsolver (https://github.com/rokicki/slotsolver): `quad`, the
  quadrant (strip) slotnet solver, which builds on a copy of this code.

## License

This work is dual-licensed under the Mozilla Public License 2.0 and GPL 3.0 (or
any later version). If you use this work, you can choose either (or both) license terms to adhere to.
The license texts are in `LICENSE-MPL.md` and `LICENSE-GPL.md`.

`SPDX-License-Identifier: MPL-2.0 OR GPL-3.0-or-later`

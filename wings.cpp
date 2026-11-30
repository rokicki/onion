#include "wings.h"
#include <map>
#include <random>
#include <tuple>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include "corners.h"
#include "cycles.h"

// Rotations of the cube as face maps (brobdicube's rots table, the
// first three generators expanded to all 24).
static std::vector<std::vector<int>> faceRotations() {
   std::vector<std::vector<int>> rots = {
      {0, 1, 2, 3, 4, 5}, {0, 2, 3, 4, 1, 5}, {2, 1, 5, 3, 0, 4}
   } ;
   for (size_t i=0; i<rots.size() && rots.size()<24; i++)
      for (int g=1; g<3; g++) {
         std::vector<int> w(6) ;
         for (int f=0; f<6; f++)
            w[f] = rots[i][rots[g][f]] ;
         if (std::find(rots.begin(), rots.end(), w) == rots.end())
            rots.push_back(w) ;
      }
   if (rots.size() != 24)
      error("! wrong rotation count") ;
   return rots ;
}

static const char *wing_base_algs[] = {
   "F D 2B' D' F' D 2B D'", "F' L' 2B L F L' 2B' L",
   "F D 2B2 D' F' D 2B2 D'", "F' L' 2B2 L F L' 2B2 L",
   "F D 2B D' F' D 2B' D'", "F' L' 2B' L F L' 2B L",
   "F D 2F' D' F' D 2F D'", "F' L' 2F L F L' 2F' L",
   "F D 2F2 D' F' D 2F2 D'", "F' L' 2F2 L F L' 2F2 L",
   "F D2 F' 2D F D2 F' 2D'", "F' L2 F 2L' F' L2 F 2L",
   "F D2 F' 2D2 F D2 F' 2D2", "F' L2 F 2L2 F' L2 F 2L2",
   "F D2 F' 2D' F D2 F' 2D", "F' L2 F 2L F' L2 F 2L'",
   "F D2 F' 2U F D2 F' 2U'", "F' L2 F 2R' F' L2 F 2R",
   "F D' 2B2 D F' D' 2B2 D", "F' L 2B2 L' F L 2B2 L'",
   "F D2 F' 2U2 F D2 F' 2U2", "F' L2 F 2R2 F' L2 F 2R2",
   "F D' 2F2 D F' D' 2F2 D", "F' L 2F2 L' F L 2F2 L'",
   "F D2 F' 2U' F D2 F' 2U", "F' L2 F 2R F' L2 F 2R'",
   "F D' F' 2D2 F D F' 2D2", "F' L F 2L2 F' L' F 2L2",
   "F D' F' 2D' F D F' 2D", "F' L F 2L F' L' F 2L'",
   "F D' F' 2U F D F' 2U'", "F' L F 2R' F' L' F 2R",
   "F D' F' 2U2 F D F' 2U2", "F' L F 2R2 F' L' F 2R2",
   "F 2D F' D2 F 2D' F' D2", "F' 2L' F L2 F' 2L F L2",
   "F 2D F' U2 F 2D' F' U2", "F' 2L' F R2 F' 2L F R2",
   "F 2D2 F' D2 F 2D2 F' D2", "F' 2L2 F L2 F' 2L2 F L2",
   "F 2D2 F' U2 F 2D2 F' U2", "F' 2L2 F R2 F' 2L2 F R2",
   "F 2D' F' U2 F 2D F' U2", "F' 2L F R2 F' 2L' F R2",
   "F D 2B D' F D 2B' D' F2", "F' L' 2B' L F' L' 2B L F2",
   "F D 2B' D' F D 2B D' F2", "F D 2F D' F D 2F' D' F2",
   "F D 2B D' F2 D 2B' D' F", "F' L' 2B' L F2 L' 2B L F'",
   "F D F 2D F' D' F 2D' F2", "F' L' F' 2L' F L F' 2L F2",
   "F D2 F 2D F' D2 F 2D' F2", "F' L2 F' 2L' F L2 F' 2L F2",
   "F D' F 2D F' D F 2D' F2", "F' L F' 2L' F L' F' 2L F2",
   "F D' F 2D2 F' D F 2D2 F2", "F' L F' 2L2 F L' F' 2L2 F2",
   "F 2D F D2 F' 2D' F D2 F2", "F 2D F U F' 2D' F U' F2",
   "F' 2L' F' R' F 2L F' R F2", "F 2D2 F D F' 2D2 F D' F2",
   "F 2D2 F U F' 2D2 F U' F2", "F B D F' 2D' F D' F' 2D B'",
   "F B D F' 2U F D' F' 2U' B'", "F B D' F' 2D' F D F' 2D B'",
   "F' B' L F 2L F' L' F 2L' B", "F B 2D2 F' D F 2D2 F' D' B'",
   "F' B' 2L2 F L' F' 2L2 F L B", "F B' D F' 2D' F D' F' 2D B",
   "F' B L' F 2L F' L F 2L' B'", "F D R' 2D2 R D' R' 2D2 R F'",
   "F D R' 2U2 R D' R' 2U2 R F'", "F D2 L' 2D' L D2 L' 2D L F'",
   "F' L2 D 2L D' L2 D 2L' D' F",
   "F D B2 L' 2F L B2 L' 2F' L D' F'",
   "F D' L F' D 2L D' F L' D F' 2L'",
   "F' L D' F L' 2D' L F' D L' F 2D",
   "F D' L F' D 2L2 D' F L' D F' 2L2",
   "F D' L 2F2 L' D F' L D' 2F2 D L'",
   "F' L D' 2F2 D L' F D' L 2F2 L' D",
   "F D' L 2F' L' D F' L D' 2F D L'",
   "F' L D' 2F D L' F D' L 2F' L' D",
   "F D L' F 2D' F' L D' F L' 2D L F2",
   "F' L' D F' 2L F D' L F' D 2L' D' F2",
   "F D L' F 2U F' L D' F L' 2U' L F2",
   "F' L' D F' 2R' F D' L F' D 2R D' F2",
} ;

// The relative 3-cycle (on wing orbit 0) that a move sequence performs,
// or -1.  The frame (corners, middle edges, other wing orbits) moves
// only by outer turns: with W the line's wing state and G that of its
// outer turns alone, the wings relative to the frame are R with
// R[G[s]] = W[s].  A line whose outer turns cancel (a pure 3-cycle) has
// R = W.
static int wingCycleOf(const std::vector<mv> &moves) {
   xcube cw(7, 'U'), cg(7, 'U') ;
   for (auto m : moves) {
      cw.move(m) ;
      if (m.dep == 1)
         cg.move(m) ;
   }
   const xorbit &W = cw.wingorbit(0), &G = cg.wingorbit(0) ;
   int R[24], dest[24] ;
   for (int s=0; s<24; s++)
      R[G.a[s]] = W.a[s] ;
   for (int t=0; t<24; t++)
      dest[R[t]] = t ;
   int t1 = -1, moved = 0 ;
   for (int s=0; s<24; s++)
      if (dest[s] != s) {
         moved++ ;
         if (t1 < 0)
            t1 = s ;
      }
   if (moved != 3)
      return -1 ;
   return cycleIndex(t1, dest[t1], dest[dest[t1]]) ;
}

typedef std::vector<std::vector<mv>> Lib ;

// Every known line for each 3-cycle: brobdicube's base algorithms
// under the 24 rotations and inversion, and the certificate's wing
// algorithms and 3-cycle lines (-C).
static std::vector<Lib> pool ;
static bool poolCert = false ;
// Pair lines by (relative cycle at depth 2, at depth 3): depth 2 is one
// orbit, depth 3 another (each cycle read with the other depth's turns
// deleted).  The shortest line for each pair.
static std::unordered_map<int, std::vector<mv>> pairLib ;

static void buildPool(const WingPlanner *cert) {
   if (!pool.empty() && poolCert == (cert != nullptr))
      return ;
   pool.assign(4048, {}) ;
   poolCert = cert != nullptr ;
   auto add = [&](const std::vector<mv> &v) {
      int idx = wingCycleOf(v) ;
      if (idx < 0)
         return ;
      for (auto &x : pool[idx])
         if (x.size() == v.size() &&
             std::equal(x.begin(), x.end(), v.begin(),
                        [](const mv &p, const mv &q) {
                           return p.dep == q.dep && p.face == q.face &&
                                  p.twist == q.twist ; }))
            return ;
      pool[idx].push_back(v) ;
   } ;
   auto rots = faceRotations() ;
   for (const char *a : wing_base_algs) {
      std::vector<mv> m0 = parse_moves(a) ;
      for (auto &rot : rots)
         for (int inv=0; inv<2; inv++) {
            std::vector<mv> v = m0 ;
            if (inv) {
               std::reverse(v.begin(), v.end()) ;
               for (auto &m : v)
                  m.twist = (short)((4 - m.twist) & 3) ;
            }
            for (auto &m : v)
               m.face = (short)rot[m.face] ;
            add(v) ;
         }
   }
   if (cert)
      for (auto &l : cert->lines()) {
         std::vector<mv> v ;
         for (auto &t : l)
            v.push_back(mv{t.d == 1 ? 1 : 2, (short)t.f, (short)t.q}) ;
         add(v) ;
      }
   for (auto &c : pool)
      if (c.empty())
         error("! wing algorithms do not cover all 3-cycles") ;
   pairLib.clear() ;
   if (cert)
      for (auto &l : cert->pairLines()) {
         std::vector<mv> full, a, b ;
         for (auto &t : l) {
            mv m{t.d, (short)t.f, (short)t.q} ;
            full.push_back(m) ;
            if (t.d != 3)
               a.push_back(m) ;
            if (t.d != 2)
               b.push_back(mv{t.d == 3 ? 2 : 1, m.face, m.twist}) ;
         }
         int ra = wingCycleOf(a), rb = wingCycleOf(b) ;
         if (ra < 0 || rb < 0)
            continue ;
         auto &e = pairLib[ra * 4048 + rb] ;
         if (e.empty() || full.size() < e.size())
            e = full ;
      }
   if (getenv("WINGDEBUG"))
      fprintf(stderr, "wing pair lines: %zu pairs\n", pairLib.size()) ;
}

// For a library: do the pair lines cover every ordered pair of its
// longest (9-move) lines in at most 17?  Then a step costs at most 8.5
// per unit of need, but for one unpaired orbit per round.
static bool pairsCover(const Lib &L) {
   std::vector<int> nine ;
   for (int i=0; i<4048; i++) {
      if (L[i].size() > 9)
         return false ;
      if (L[i].size() == 9)
         nine.push_back(i) ;
   }
   for (int a : nine)
      for (int b : nine) {
         auto it = pairLib.find(a * 4048 + b) ;
         if (it == pairLib.end() || it->second.size() > 17)
            return false ;
      }
   return true ;
}

static int slicesOf(const std::vector<mv> &v) {
   int s = 0 ;
   for (auto &m : v)
      s += m.dep != 1 ;
   return s ;
}

// The libraries: for each 3-cycle the line with the least slice moves +
// w x outer moves (ties: shorter).  Batched over many orbits a line's
// slice moves are paid by every orbit and its outer moves once a
// round, so w = 1 (shortest lines) suits few orbits, small w many.
static const double WEIGHTS[] = {1, 0.5, 0.25, 0.1, 0.03, 0} ;
static const int NW = 6 ;

static const Lib &library(int wi, const WingPlanner *cert) {
   static Lib libs[NW] ;
   static bool libCert[NW] ;
   buildPool(cert) ;
   Lib &L = libs[wi] ;
   if (!L.empty() && libCert[wi] == (cert != nullptr))
      return L ;
   libCert[wi] = cert != nullptr ;
   L.assign(4048, {}) ;
   double w = WEIGHTS[wi] ;
   for (int i=0; i<4048; i++) {
      double best = 1e9 ;
      for (auto &v : pool[i]) {
         int s = slicesOf(v) ;
         double c = s + w * (double)(v.size() - s) + 1e-6 * v.size() ;
         if (c < best)
            best = c, L[i] = v ;
      }
   }
   return L ;
}

static double estimateLib(double orbits, int samples, bool worst,
                          const Lib &algs, std::mt19937_64 &g) ;

double estimateWingLib(int wi, double orbits, int samples, bool worst,
                       const WingPlanner *cert) {
   return wi < 0 || wi >= NW ? -1
          : estimateLib(orbits, samples, worst, library(wi, cert), rng) ;
}

// The library to use for `orbits` orbits: the one with the lowest
// expected moves (average) or the lowest proven bound (worst), among
// the distinct ones (without the certified lines all six are the same;
// with them, short lines win on small cubes and few slice moves on
// large ones).  Sampled with a generator of its own (a fixed seed), so
// choosing during a solve leaves the scrambles alone.
int chooseWingLib(double orbits, bool worst, const WingPlanner *cert) {
   static std::map<std::tuple<double, bool, bool>, int> cache ;
   auto key = std::make_tuple(orbits, worst, cert != nullptr) ;
   auto it = cache.find(key) ;
   if (it != cache.end())
      return it->second ;
   int best = 0 ;
   double bc = 1e300 ;
   for (int wi=0; wi<NW; wi++) {
      bool dup = false ;
      for (int v=0; v<wi && !dup; v++)
         dup = library(v, cert) == library(wi, cert) ;
      if (dup)
         continue ;
      std::mt19937_64 g(7177 + wi) ;
      double c = estimateLib(orbits, worst ? 100 : 20000, worst,
                             library(wi, cert), g) ;
      if (c < bc)
         bc = c, best = wi ;
   }
   return cache[key] = best ;
}

double estimateWingMoves(double orbits, int samples, bool worst,
                         const WingPlanner *cert) {
   return estimateLib(orbits, samples, worst,
                      library(chooseWingLib(orbits, worst, cert), cert), rng) ;
}

static double estimateLib(double orbits, int samples, bool worst,
                          const Lib &algs, std::mt19937_64 &g) {
   if (orbits <= 0)
      return 0 ;
   std::vector<int> slices(4048, 0) ;
   for (int i=0; i<4048; i++)
      for (auto &m : algs[i])
         if (m.dep == 2)
            slices[i]++ ;
   std::vector<std::vector<int>> hist ;
   double sliceMoves = 0 ;
   std::vector<int> p(24) ;
   for (int s=0; s<samples; s++) {
      for (int i=0; i<24; i++)
         p[i] = i ;
      std::shuffle(p.begin(), p.end(), g) ;
      if (permParity(p))
         std::swap(p[0], p[1]) ;
      auto seq = solveWithCycles(p) ;
      if (hist.size() < seq.size())
         hist.resize(seq.size(), std::vector<int>(4048, 0)) ;
      for (size_t r=0; r<seq.size(); r++) {
         hist[r][seq[r]]++ ;
         sliceMoves += slices[seq[r]] ;
      }
   }
   if (worst) {
      // Every orbit needs the longest sequence, and every round needs
      // as many distinct 3-cycles as possible.
      // Or, since batching only removes moves, every orbit its own
      // longest algorithms.
      int maxs = 0, maxl = 0, maxa = 0 ;
      for (int i=0; i<4048; i++) {
         maxs = std::max(maxs, slices[i]) ;
         maxl = std::max(maxl, (int)algs[i].size() - slices[i]) ;
         maxa = std::max(maxa, (int)algs[i].size()) ;
      }
      double rounds = 12 ;   // proven: at most need <= 12 3-cycles
      double per = orbits * maxa ;
      // with pair lines: 8.5 per step, one unpaired 9 per round
      if (maxa == 9 && pairsCover(algs))
         per = std::min(per, orbits * 8.5 + 0.5) ;
      return rounds * std::min(orbits * maxs +
                               std::min(orbits, 4048.0) * maxl, per) ;
   }
   double total = orbits * sliceMoves / samples ;
   for (auto &h : hist)
      for (int i=0; i<4048; i++)
         if (h[i]) {
            double q = (double)h[i] / samples ;
            double distinct = -std::expm1(orbits * std::log1p(-q)) ;
            if (q >= 1)
               distinct = 1 ;
            total += distinct * (double)(algs[i].size() - slices[i]) ;
         }
   return total ;
}

ll fixWingParity(xcube &cube, MoveSink &sink, int skipFrom) {
   ll r = 0 ;
   for (int k=0; k<cube.My && k+2<skipFrom; k++)
      if (cube.wingparity(k)) {
         sink.move(3, k + 2, 1) ;
         r++ ;
      }
   return r ;
}

ll fixWingParityAfter(xcube &cube, MoveSink &sink) {
   std::vector<int> X ;
   for (int k=0; k<cube.My; k++)
      if (cube.wingparity(k))
         X.push_back(k) ;
   if (X.empty())
      return 0 ;
   ll r = 0 ;
   for (int i=0; i<5; i++) {
      for (int k : X) {
         sink.move(2, k + 2, 1) ;   // a quarter turn of slice k+2 (F)
         r++ ;
      }
      if (i < 4) {
         sink.move(5, 1, 2) ;       // D2
         r++ ;
      }
   }
   return r ;
}

// The batched relative 3-cycles that solve every wing orbit, then the
// 3x3x3 solve of the frame.  aux is a 7x7x7 cube whose corners and
// middle edges are the frame (on even n the edges are virtual) and
// whose wing orbit shows where the frame puts each wing: A[s] = wing
// in slot s when every wing is home relative to the frame.  Each orbit
// is kept as Q with Q[A[s]] = P[s] (wing labels; outer turns leave it
// alone), and a line with relative cycle R acts on Q as A R A^-1.
static std::vector<mv> batchedWings(const xcube &cube, xcube aux,
                                    const Lib &algs, size_t &frameAt) {
   std::vector<mv> out ;
   // 3-cycles of one orbit do not commute, so each orbit's sequence is
   // applied in order: round i does the i-th cycle of every orbit, and
   // orbits needing the same cycle in a round share one algorithm.
   std::vector<std::vector<int>> seq(cube.My) ;
   {
      xorbit A = aux.wingorbit(0) ;
      for (int k=0; k<cube.My; k++) {
         xorbit o = cube.wingorbit(k) ;
         std::vector<int> q(24) ;
         for (int s=0; s<24; s++)
            q[A.a[s]] = o.a[s] ;
         seq[k] = solveWithCycles(q) ;
      }
   }
   size_t rounds = 0 ;
   for (auto &s : seq)
      rounds = std::max(rounds, s.size()) ;
   for (size_t rd=0; rd<rounds; rd++) {
      std::vector<std::vector<int>> by(4048) ;
      for (int k=0; k<cube.My; k++)
         if (rd < seq[k].size())
            by[seq[k][rd]].push_back(k) ;
      // the cycle on labels, as a cycle on the frame's slots now
      auto slotCycle = [&](int idx) {
         xorbit A = aux.wingorbit(0) ;
         int at[24], a, b, c ;
         for (int s=0; s<24; s++)
            at[A.a[s]] = s ;
         cycleTriple(idx, a, b, c) ;
         return cycleIndex(at[a], at[b], at[c]) ;
      } ;
      auto play = [&](const std::vector<mv> &line,
                      const std::vector<int> &d2, int d3) {
         for (auto m : line) {
            if (m.dep == 2) {
               for (int k : d2)
                  out.push_back(mv{k + 2, m.face, m.twist}) ;
            } else if (m.dep == 3)
               out.push_back(mv{d3 + 2, m.face, m.twist}) ;
            else {
               out.push_back(m) ;
               aux.move(m) ;
            }
         }
      } ;
      // shared cycles first; single orbits after, two orbits that both
      // need a 9-move line then share a pair line (at most 17)
      std::vector<std::pair<int,int>> single ;   // (orbit, label cycle)
      for (int idx=0; idx<4048; idx++) {
         if (by[idx].empty())
            continue ;
         if (by[idx].size() == 1 && !pairLib.empty()) {
            single.push_back({by[idx][0], idx}) ;
            continue ;
         }
         play(algs[slotCycle(idx)], by[idx], -1) ;
      }
      int held = -1, heldIdx = -1 ;
      for (auto &x : single) {
         int r = slotCycle(x.second) ;
         if (algs[r].size() < 9) {
            play(algs[r], {x.first}, -1) ;
            continue ;
         }
         if (held >= 0) {
            int rh = slotCycle(heldIdx) ;
            if (algs[rh].size() < 9) {
               play(algs[rh], {held}, -1) ;
               held = -1 ;
            }
         }
         if (held < 0) {
            held = x.first ;
            heldIdx = x.second ;
            continue ;
         }
         int rh = slotCycle(heldIdx) ;
         auto it = pairLib.find(rh * 4048 + r) ;
         if (it != pairLib.end() &&
             it->second.size() < algs[rh].size() + algs[r].size())
            play(it->second, {held}, x.first) ;
         else {
            play(algs[rh], {held}, -1) ;   // moves the frame: x anew
            play(algs[slotCycle(x.second)], {x.first}, -1) ;
         }
         held = -1 ;
      }
      if (held >= 0)
         play(algs[slotCycle(heldIdx)], {held}, -1) ;
   }
   // the frame: corners and (virtual) edges
   std::vector<mv> fin ;
   MoveSink s(7, &aux, nullptr) ;
   s.record = &fin ;
   solveCorners(aux, s) ;
   frameAt = out.size() ;
   out.insert(out.end(), fin.begin(), fin.end()) ;
   return out ;
}

static ll mergedLength(int n, const std::vector<mv> &v) {
   MergeCounter mc(n) ;
   for (auto &m : v)
      mc.add(m) ;
   return mc.count() ;
}

ll solveWings(xcube &cube, MoveSink &sink, const WingPlanner *cert,
              bool worst) {
   ll before = sink.raw() ;
   if (cube.My == 0) {
      sink.phase("corners") ;
      solveCorners(cube, sink) ;
      return sink.raw() - before ;
   }
   // orbits left odd (by certified pair lines) first
   fixWingParityAfter(cube, sink) ;
   // The frame: a 7x7x7 cube with the real corners (and on odd n the
   // middle edges): the inverse of a solution of the real 3x3x3 part
   // (on even n of the corners alone; its edges then are virtual, with
   // the parity the corners need).
   xcube aux(7, 'C') ;
   {
      xcube tmp = cube ;
      std::vector<mv> s0 ;
      MoveSink s(cube.n, &tmp, nullptr) ;
      s.record = &s0 ;
      solveCorners(tmp, s) ;
      for (size_t i=s0.size(); i-- > 0; )
         aux.move(mv{1, s0[i].face, (short)(4 - s0[i].twist)}) ;
   }
   // the batched relative 3-cycles from the library chosen for this
   // many orbits and this mode, with the frame solve
   // (REFSOLVE_WINGALL=1: try every library, keep the shortest)
   std::vector<mv> moves ;
   ll best = -1 ;
   size_t fs = 0 ;
   static const bool all = getenv("REFSOLVE_WINGALL") != nullptr ;
   int pick = chooseWingLib(cube.My, worst, cert) ;
   for (int wi=0; wi<NW; wi++) {
      if (!all && wi != pick)
         continue ;
      size_t at ;
      std::vector<mv> c = batchedWings(cube, aux, library(wi, cert), at) ;
      ll len = mergedLength(cube.n, c) ;
      if (best < 0 || len < best) {
         best = len ;
         moves.swap(c) ;
         fs = at ;
      }
   }
   for (size_t i=0; i<moves.size(); i++) {
      if (i == fs)
         sink.phase("corners") ;
      sink.move(moves[i]) ;
   }
   for (int k=0; k<cube.My; k++) {
      xorbit o = cube.wingorbit(k) ;
      for (int i=0; i<24; i++)
         if (o.a[i] != i)
            error("! wings not solved") ;
   }
   return sink.raw() - before ;
}

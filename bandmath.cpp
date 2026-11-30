#include <chrono>
#include <string>
#include <cstdio>
#include "bandmath.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <cstdlib>
#include <set>
#include <random>
#include <tuple>
#include "onion.h"
#include "solve.h"

// The bit probabilities are fixed for a chain, and enumerating the
// planner states takes seconds for a big phase, so they are cached in
// <chain file>.bits, tagged with a hash of the chain's stage texts (a
// stale or unreadable cache is recomputed and rewritten).
static unsigned long long chainHash(Chain &chain) {
   unsigned long long h = 1469598103934665603ULL ;
   for (auto &ph : chain.phases) {
      for (char c : ph.key)
         h = (h ^ (unsigned char)c) * 1099511628211ULL ;
      for (auto &st : ph.net)
         for (char c : st.text + "\n")
            h = (h ^ (unsigned char)c) * 1099511628211ULL ;
   }
   return h ;
}


const std::vector<std::vector<std::array<double,3>>> &bitProbs(Chain &chain) {
   static std::map<Chain *, std::vector<std::vector<std::array<double,3>>>>
      cache ;
   auto it = cache.find(&chain) ;
   if (it != cache.end())
      return it->second ;
   auto &m = cache[&chain] ;
   int nph = (int)chain.phases.size() ;
   m.resize(nph) ;
   for (int ph=0; ph<nph; ph++)
      m[ph].assign(chain.phases[ph].net.size(), {0, 0, 0}) ;
   unsigned long long h = chainHash(chain) ^ 3 ;   // 3 per stage
   std::string file = chain.name + ".bits" ;
   {
      std::ifstream in(file) ;
      unsigned long long h2 = 0 ;
      bool ok = (bool)(in >> std::hex >> h2 >> std::dec) && h2 == h ;
      for (int ph=0; ok && ph<nph; ph++)
         for (auto &pr : m[ph])
            ok = (bool)(in >> pr[0] >> pr[1] >> pr[2]) ;
      if (ok)
         return m ;
   }
   Frame R = idFrame() ;
   xorbit ref ;
   oclear(ref) ;
   for (int ph=0; ph<nph; ph++) {
      auto sds = chain.phaseData(ph, R) ;
      xorbit refI = papply(pinv(rotationOf(R)), ref) ;
      for (int role=0; role<2; role++) {
         auto pr = chain.planner(ph, refI, role).bitProbabilities() ;
         for (size_t s=0; s<sds.size(); s++)
            m[ph][s][role] = pr[s] ;
      }
      xorbit fc ;   // the middle-line orbit's colours: by face
      for (int i=0; i<24; i++)
         fc.a[i] = refI.a[4 * (i / 4)] ;
      auto pm = chain.midPlanner(ph, fc).bitProbabilities() ;
      for (size_t s=0; s<sds.size(); s++)
         m[ph][s][2] = pm[s] ;
      ref = chain.refAfter(ph, R, ref) ;
      R = sds.back()->after ;
   }
   std::ofstream out(file) ;
   if (out) {
      out << std::hex << h << std::dec << "\n" ;
      out.precision(17) ;
      for (int ph=0; ph<nph; ph++)
         for (auto &pr : m[ph])
            out << pr[0] << " " << pr[1] << " " << pr[2] << "\n" ;
   }
   return m ;
}

namespace {

typedef std::vector<std::array<int,3>> Moves ;   // (face, depth, q)

TurnFn recorder(Moves &m) {
   return [&m](int f, int k, int q) { m.push_back({f, k, q}) ; } ;
}

const int NV = 200 ;   // virtual cube size for the tables (depths < 100)

ll merged(const Moves &a, const Moves &b = {}, const Moves &c = {}) {
   MergeCounter mc(NV) ;
   for (const Moves *m : {&a, &b, &c})
      for (auto &x : *m)
         mc.add(mv{x[1], (short)x[0], (short)x[2]}) ;
   return mc.count() ;
}

// axis of each face, as in MergeCounter (opposite faces 0-5, 1-3, 2-4)
const int AXIS3[6] = {1, 0, 2, 0, 2, 1} ;

bool singleAxis(const Moves &m) {
   for (auto &x : m)
      if (AXIS3[x[0]] != AXIS3[m[0][0]])
         return false ;
   return true ;
}

const int POS3[6] = {1, 0, 1, 1, 0, 0} ;

// Axes of the runs left after merging (as MergeCounter merges).
std::vector<int> runAxes(const Moves &m) {
   struct Run { int axis ; std::map<int,int> q ; } ;
   std::vector<Run> runs ;
   for (auto &x : m) {
      int f = x[0], a = AXIS3[f] ;
      int lay = POS3[f] ? x[1] : NV + 1 - x[1] ;
      int q = POS3[f] ? x[2] : (4 - x[2]) & 3 ;
      if (runs.empty() || runs.back().axis != a)
         runs.push_back({a, {}}) ;
      auto &g = runs.back().q ;
      int v = (g[lay] + q) & 3 ;
      if (v)
         g[lay] = v ;
      else
         g.erase(lay) ;
      if (g.empty())
         runs.pop_back() ;
   }
   std::vector<int> r ;
   for (auto &u : runs)
      r.push_back(u.axis) ;
   return r ;
}

// One stage of the band in band order, with its tables.  I tables are
// indexed [t] with t = 1 when transparent blocks lie between.
struct StageTab {
   const Stage *st ;
   const StageData *sd ;
   double pn, pf, pm ;        // P(bit on): near, far side, middle line
   std::vector<char> trans ;  // by group size: transparent block?
   std::vector<double> Ob ;   // by group size: merged(block) alone
   std::vector<double> IJ[2], IE[2] ;   // joint -> block, block -> joint
   std::vector<double> T[2] ; // block -> block, by (|g&h|,|g-h|,|h-g|)
   double JJ1 = 0 ;           // joint -> joint through transparent ones
   int colAx ;                // axis of the column turns
   std::vector<int> startAx, endAx ;   // by group size, after merging
   Moves head, tail ;
} ;

struct BandTab {
   int w ;
   std::vector<StageTab> st ;
   double joints = 0 ;        // sum of merged(J) over the joints
   // jointAx[s]: the axis of joint s if it merges to a single run (runs
   // could then pass through it), else -1
   std::vector<int> jointAx ;
   size_t ti(int i, int j, int k) const {
      return ((size_t)i * (w + 1) + j) * (w + 1) + k ;
   }
} ;

std::vector<int> rowDepths(int w) {
   std::vector<int> r ;
   for (int i=0; i<w; i++)
      r.push_back(2 + i) ;
   return r ;
}

const BandTab &bandTab(Chain &chain, int w) {
   static std::map<std::pair<Chain *, int>, BandTab> cache ;
   auto key = std::make_pair(&chain, w) ;
   auto it = cache.find(key) ;
   if (it != cache.end())
      return it->second ;
   if (w + 6 >= NV / 2)
      error("! band too wide for the band tables") ;
   BandTab &b = cache[key] ;
   b.w = w ;
   const auto &bp = bitProbs(chain) ;
   std::vector<int> rows = rowDepths(w) ;
   Frame R = idFrame() ;
   for (int ph=0; ph<(int)chain.phases.size(); ph++) {
      auto sds = chain.phaseData(ph, R) ;
      for (size_t s=0; s<sds.size(); s++) {
         StageTab t ;
         t.st = &chain.phases[ph].net[s] ;
         t.sd = sds[s] ;
         int rn = t.sd->side[0] == 0 ? 0 : 1 ;
         t.pn = bp[ph][s][rn] ;
         t.pf = bp[ph][s][1 - rn] ;
         t.pm = bp[ph][s][2] ;
         execHead(recorder(t.head), *t.st, t.sd->R, rows) ;
         execTail(recorder(t.tail), *t.st, t.sd->R, rows, t.sd->fx) ;
         b.st.push_back(t) ;
      }
      R = sds.back()->after ;
   }
   int L = (int)b.st.size() ;
   // joints: J_0 = head_0, J_s = tail_{s-1} head_s, J_L = tail_{L-1}
   std::vector<Moves> J(L + 1) ;
   std::vector<double> mJ(L + 1) ;
   for (int s=0; s<=L; s++) {
      if (s > 0)
         J[s] = b.st[s-1].tail ;
      if (s < L)
         J[s].insert(J[s].end(), b.st[s].head.begin(), b.st[s].head.end()) ;
      mJ[s] = (double)merged(J[s]) ;
      b.joints += mJ[s] ;
   }
   int c1 = w + 2, c2 = w + 3, c3 = w + 4 ;  // representative columns
   size_t TS = (size_t)(w + 1) * (w + 1) * (w + 1) ;
   // A joint that merges to a single run lets the units on its two
   // sides interact when both end on its axis next to it.  That is not
   // in the split; expectedBandMoves bounds it (see crossBound).
   b.jointAx.assign(L + 1, -1) ;
   for (int s=1; s<L; s++) {
      auto ax = runAxes(J[s]) ;
      if (ax.size() == 1)
         b.jointAx[s] = ax[0] ;
   }
   for (int s=0; s<L; s++) {
      StageTab &t = b.st[s] ;
      // block selecting rows [0, a) and [c, d)
      auto block = [&](int a, int c, int d, int col) {
         std::vector<int> sel ;
         for (int i=0; i<a; i++)
            sel.push_back(rows[i]) ;
         for (int i=c; i<d; i++)
            sel.push_back(rows[i]) ;
         Moves m ;
         execGroup(recorder(m), *t.st, t.sd->R, sel, col) ;
         return m ;
      } ;
      t.trans.assign(w + 1, 0) ;
      t.Ob.assign(w + 1, 0) ;
      t.startAx.assign(w + 1, -1) ;
      t.endAx.assign(w + 1, -1) ;
      for (auto &x : block(0, 0, 0, c1))
         if (x[1] == c1)
            t.colAx = AXIS3[x[0]] ;
      Moves tb ;                     // a transparent block, if any
      int tbk = -1 ;
      for (int k=0; k<=w; k++) {
         Moves m = block(k, 0, 0, c1) ;
         t.Ob[k] = (double)merged(m) ;
         auto ra = runAxes(m) ;
         t.startAx[k] = ra.front() ;
         t.endAx[k] = ra.back() ;
         if (singleAxis(m) && t.Ob[k] != 1)
            error("! band tables: a single-axis block with a net "
                  "turn besides its column") ;
         if (t.Ob[k] == 1) {   // reduces to its column turn
            t.trans[k] = 1 ;
            if (tb.empty()) {
               tb = block(k, 0, 0, c3) ;
               tbk = k ;
            }
         }
      }
      for (int f=0; f<2; f++) {
         t.IJ[f].assign(w + 1, 0) ;
         t.IE[f].assign(w + 1, 0) ;
         t.T[f].assign(TS, 0) ;
      }
      if (!tb.empty())
         t.JJ1 = (double)merged(J[s], tb, J[s+1]) - mJ[s] - mJ[s+1] - 1 ;
      for (int k=0; k<=w; k++) {
         if (t.trans[k])
            continue ;
         Moves m = block(k, 0, 0, c1) ;
         t.IJ[0][k] = (double)merged(J[s], m) - mJ[s] - t.Ob[k] ;
         t.IE[0][k] = (double)merged(m, J[s+1]) - t.Ob[k] - mJ[s+1] ;
         if (!tb.empty()) {
            t.IJ[1][k] = (double)merged(J[s], tb, m) - mJ[s] - t.Ob[k] - 1 ;
            t.IE[1][k] = (double)merged(m, tb, J[s+1]) - t.Ob[k]
                         - mJ[s+1] - 1 ;
         }
      }
      for (int i=0; i<=w; i++)
         for (int j=0; i+j<=w; j++) {
            if (t.trans[i + j])
               continue ;
            auto sel = [&](int a, int c, int d) {
               std::vector<int> v ;
               for (int x=0; x<a; x++)
                  v.push_back(rows[x]) ;
               for (int x=c; x<d; x++)
                  v.push_back(rows[x]) ;
               return v ;
            } ;
            // the two groups in a row, with the executor's transition
            for (int k=0; i+j+k<=w; k++) {
               if ((j == 0 && k == 0) || t.trans[i + k])
                  continue ;
               auto sg = sel(i + j, 0, 0), sh = sel(i, i + j, i + j + k) ;
               double base = t.Ob[i + j] + t.Ob[i + k] ;
               Moves gh ;
               execGroups(recorder(gh), *t.st, t.sd->R,
                          {{sg, c1}, {sh, c2}}) ;
               t.T[0][b.ti(i, j, k)] = (double)merged(gh) - base ;
               if (!tb.empty()) {
                  Moves gth ;
                  execGroups(recorder(gth), *t.st, t.sd->R,
                             {{sg, c1}, {sel(tbk, 0, 0), c3}, {sh, c2}}) ;
                  t.T[1][b.ti(i, j, k)] = (double)merged(gth) - base - 1 ;
               }
            }
         }
   }
   return b ;
}

// P(a column's pattern is p), by the number of bits of p.
std::vector<double> weightProbs(int w, double p) {
   std::vector<double> q(w + 1, 0) ;
   if (p <= 0)
      q[0] = 1 ;
   else if (p >= 1)
      q[w] = 1 ;
   else
      for (int k=0; k<=w; k++)
         q[k] = std::exp(k * std::log(p) + (w - k) * std::log1p(-p)) ;
   return q ;
}

// The same for the middle layer's pattern: none (odd 0), always
// pattern 0 (odd 1), or bits on with probability p (odd 2).
std::vector<double> midWeights(int w, double p, int odd) {
   if (odd == 2)
      return weightProbs(w, p) ;
   std::vector<double> q(w + 1, 0) ;
   if (odd == 1)
      q[0] = 1 ;
   return q ;
}

unsigned grayPattern(unsigned u) { return u ^ (u >> 1) ; }

unsigned grayRank(unsigned p) {
   for (int s=1; s<32; s<<=1)
      p ^= p >> s ;
   return p ;
}

// When every group that can occur surely occurs, the walk over the
// groups is fixed: count, for the kept classes (by number of rows) and
// the transparent ones, the consecutive opaque pairs by table index and
// "transparent between" flag, and the first and last opaque groups.
// Integer work only, cached by (w, kept classes, transparent classes).
struct Walk {
   std::vector<double> cnt[2] ;     // by BandTab::ti index
   int firstK = -1, firstF = 0, lastK = -1, lastF = 0 ;
} ;

const Walk &walkCounts(const BandTab &b, unsigned keep, unsigned trans) {
   static std::map<std::tuple<int, unsigned, unsigned>, Walk> cache ;
   auto key = std::make_tuple(b.w, keep, trans) ;
   auto it = cache.find(key) ;
   if (it != cache.end())
      return it->second ;
   Walk &wk = cache[key] ;
   int w = b.w ;
   size_t G = (size_t)1 << w, TS = (size_t)(w + 1) * (w + 1) * (w + 1) ;
   wk.cnt[0].assign(TS, 0) ;
   wk.cnt[1].assign(TS, 0) ;
   long prev = -1 ;
   bool between = false ;
   for (size_t u=0; u<G; u++) {
      unsigned p = grayPattern((unsigned)u) ;
      int k = __builtin_popcount(p) ;
      if (!(keep >> k & 1))
         continue ;
      if (trans >> k & 1) {
         between = true ;
         continue ;
      }
      if (prev < 0) {
         wk.firstK = k ;
         wk.firstF = between ;
      } else {
         unsigned pg = grayPattern((unsigned)prev) ;
         wk.cnt[between][b.ti(__builtin_popcount(pg & p),
                              __builtin_popcount(pg & ~p),
                              __builtin_popcount(p & ~pg))] += 1 ;
      }
      prev = (long)u ;
      between = false ;
   }
   if (prev >= 0) {
      wk.lastK = __builtin_popcount(grayPattern((unsigned)prev)) ;
      wk.lastF = between ;
   }
   return wk ;
}

// Expected merged moves of one stage beyond its joints.  identErr gets
// the largest error in the probability identities; startP[a] / endP[a]
// the chance that the stage's first / last unit (after merging) starts /
// ends on axis a.
// log1p and expm1, by their series near 0 (exact to double precision
// there: the first dropped term is below 1e-19 relative)
static inline double fastLog1p(double x) {
   // x <= -1: the mass left is 0 (x = -1 up to rounding, e.g. when only
   // the two groups of a pair remain); log1p would give NaN below -1
   if (x <= -1)
      return -INFINITY ;
   double ax = std::fabs(x) ;
   if (ax < 1e-5)   // first dropped term x^5 / 5 < 1e-20 relative
      return x * (1 - x * (1.0 / 2 - x * (1.0 / 3 - x * (1.0 / 4)))) ;
   if (ax < 1e-2)   // x^10 / 10 < 1e-19 relative
      return x * (1 - x * (1.0 / 2 - x * (1.0 / 3 - x * (1.0 / 4 -
             x * (1.0 / 5 - x * (1.0 / 6 - x * (1.0 / 7 - x * (1.0 / 8 -
             x * (1.0 / 9))))))))) ;
   return std::log1p(x) ;
}
static inline double fastExpm1(double y) {
   double ay = std::fabs(y) ;
   if (ay < 1e-5)   // y^5 / 120 < 1e-22 relative
      return y * (1 + y * (1.0 / 2 + y * (1.0 / 6 + y * (1.0 / 24)))) ;
   if (ay < 1e-2)   // y^8 / 8! < 1e-20 relative
      return y * (1 + y * (1.0 / 2 + y * (1.0 / 6 + y * (1.0 / 24 +
             y * (1.0 / 120 + y * (1.0 / 720 + y * (1.0 / 5040))))))) ;
   return std::expm1(y) ;
}
// P(x and y occur, the rest of S absent) / a(S), from the shares
// xn = q_x / c_n etc.: with e_x = expm1(D (log(1 - xn) + log(1 - xf))),
// it is e_x e_y + (1 + e_x)(1 + e_y) expm1(delta), delta = D (log1p(
// -xn yn / ((1 - xn)(1 - yn))) + the same for f) (exact: log(1-a-b) -
// log(1-a) - log(1-b) = log1p(-ab / ((1-a)(1-b))); no cancellation)
static inline double pairShare(double ex, double ey, double xn, double yn,
                               double xf, double yf, double Dd) {
   double dn = xn * yn / ((1 - xn) * (1 - yn)) ;
   double df = xf * yf / ((1 - xf) * (1 - yf)) ;
   double delta = Dd * (fastLog1p(-dn) + fastLog1p(-df)) ;
   return ex * ey + (1 + ex) * (1 + ey) * fastExpm1(delta) ;
}

// The even-n pair loop stops for u once "u occurs and no opaque group
// in (u, h)" has probability below this: the pair terms left are
// disjoint events within it, so each u loses at most this times a pair
// cost (about 1e-10 of a band's moves; the loop was 4x longer at 1e-16).
const double PAIR_TAIL = 1e-8 ;

// ------------------------------------------------------------------
// The general path of stageExpect without walking the 2^w Gray
// positions.  Everything in it depends on a position only through the
// popcounts of the groups near it in Gray order (and, for a pair g, h,
// on |g & h|, |g - h|, |h - g|).  Write a position u as its low m bits
// L0 and its high bits H (R = w - m of them).  For the next 2^m - 1
// positions u + j the low bits follow from L0 alone; the high bits
// change at most once, when the carry out of the low part arrives
// (at j = 2^m - L0): H + 1 flips exactly one Gray bit above m - 1 (at
// m + s, s = the trailing ones of H; it sets it if H_{s+1} = 0, else
// clears it), or runs off the top (H all ones: no positions beyond),
// and Gray bit m - 1 = L0_{m-1} ^ H_0 ^ carry.  So the window of u
// depends on (L0, H_0, kind of flip, popcount of H's Gray bits), and
// the number of H of each kind is a binomial count (H_0 is the parity
// of H's Gray bits).  The pair terms are summed over these classes;
// the window of a class stops once P(u occurs, no opaque group in
// (u, u + j]) times the largest pair cost is below 1e-13 (if a window
// of 2^m - 1 is not enough, m grows; failing that, the caller walks
// the positions).  The first / last terms are summed directly from
// each end until the prefix / suffix makes them negligible.
// Complements are kept as deficits (1 - c = dropped mass + gap mass),
// so a(S) has no rounding from sums near 1 even at D ~ 2^30.
static bool stageExpectGray(const BandTab &b, const StageTab &t, ll D,
                            int odd, unsigned keep, unsigned sure,
                            const std::vector<double> &qwn,
                            const std::vector<double> &qwf,
                            const std::vector<double> &qwm,
                            const std::vector<double> &presK,
                            const std::vector<double> &binom,
                            const double drop[3], double &totalOut,
                            double sPo[3], double ePo[3],
                            double &maxIdent) {
   const int w = b.w ;
   const double Dd = (double)D ;
   const size_t G = (size_t)1 << w ;
   auto kept = [&](int k) { return (keep >> k & 1) != 0 ; } ;
   auto opq = [&](int k) { return kept(k) && !t.trans[k] ; } ;
   auto L1 = [](double x) { return fastLog1p(x) ; } ;
   // a(S) from the deficits of its complement
   auto aDef = [&](const double *d) -> double {
      if (d[0] >= 1 || d[1] >= 1 || (odd && d[2] >= 1))
         return 0 ;
      return std::exp(Dd * (L1(-d[0]) + L1(-d[1])) +
                      (odd ? L1(-d[2]) : 0)) ;
   } ;
   const double *Q[3] = {qwn.data(), qwf.data(), qwm.data()} ;
   // P(u occurs, S does not), class k, deficits d of S's complement
   auto one = [&](int k, const double *d) -> double {
      double A = aDef(d) ;
      if (A == 0)
         return 0.0 ;
      double dl = Dd * (L1(-Q[0][k] / (1 - d[0])) +
                        L1(-Q[1][k] / (1 - d[1]))) ;
      if (odd && Q[2][k] > 0)
         dl += L1(-Q[2][k] / (1 - d[2])) ;
      return A * -fastExpm1(dl) ;
   } ;
   // P(u, h occur, S does not)
   auto two = [&](int ku, int kh, const double *d) -> double {
      double A = aDef(d) ;
      if (A == 0)
         return 0.0 ;
      double x[3], y[3] ;
      for (int i=0; i<3; i++) {
         x[i] = Q[i][ku] / (1 - d[i]) ;
         y[i] = Q[i][kh] / (1 - d[i]) ;
      }
      double dx = Dd * (L1(-x[0]) + L1(-x[1])) ;
      double dy = Dd * (L1(-y[0]) + L1(-y[1])) ;
      if (odd) {
         dx += L1(-x[2]) ;
         dy += L1(-y[2]) ;
      }
      double ex = fastExpm1(dx), ey = fastExpm1(dy) ;
      if (1 + ex <= 0 || 1 + ey <= 0)
         return A * ex * ey ;
      // log(1-x-y) - log(1-x) - log(1-y) = log1p(-xy / ((1-x)(1-y)))
      double del = 0 ;
      for (int i=0; i<(odd ? 3 : 2); i++) {
         double s = x[i] * y[i] / ((1 - x[i]) * (1 - y[i])) ;
         del += (i < 2 ? Dd : 1.0) * L1(-s) ;
      }
      return A * (ex * ey + (1 + ex) * (1 + ey) * fastExpm1(del)) ;
   } ;
   double total = (double)(2 * D + (odd ? 1 : 0)) ;
   double sP[3] = {0, 0, 0}, eP[3] = {0, 0, 0}, viaT0 = 0, viaT1 = 0 ;
   double opMass[3] = {0, 0, 0} ;
   for (int k=0; k<=w; k++) {
      if (!kept(k))
         continue ;
      double pres = (sure >> k & 1) ? 1 : presK[k] ;
      total += binom[k] * pres * (t.Ob[k] - 1) ;
      if (opq(k))
         for (int i=0; i<3; i++)
            opMass[i] += binom[k] * Q[i][k] ;
   }
   // no opaque group at all
   double sumFirst = 0 ;
   {
      double d[3] ;
      for (int i=0; i<3; i++)
         d[i] = drop[i] + opMass[i] ;
      double P = aDef(d) ;
      sumFirst += P ;
      total += P * t.JJ1 ;
      viaT0 += P ;
      viaT1 += P ;
   }
   const double NEG = 1e-20 ;
   const size_t ENDMAX = (size_t)1 << 22 ;
   // first opaque: from position 0 up
   {
      double pa[3] = {0, 0, 0}, po[3] = {0, 0, 0} ;
      for (size_t u=0; u<G; u++) {
         if (u >= ENDMAX)
            return false ;
         double dA[3], dO[3] ;
         for (int i=0; i<3; i++) {
            dA[i] = drop[i] + pa[i] ;
            dO[i] = drop[i] + po[i] ;
         }
         if (aDef(dO) < NEG)
            break ;
         int k = __builtin_popcount((unsigned)(u ^ (u >> 1))) ;
         if (opq(k) && ((sure >> k & 1) || presK[k] > 0)) {
            double P0 = one(k, dA), Pa = one(k, dO) ;
            sumFirst += Pa ;
            total += P0 * t.IJ[0][k] + (Pa - P0) * t.IJ[1][k] ;
            sP[t.startAx[k]] += P0 ;
            viaT0 += Pa - P0 ;
         }
         for (int i=0; i<3; i++) {
            pa[i] += Q[i][k] ;
            if (opq(k))
               po[i] += Q[i][k] ;
         }
      }
   }
   // last opaque: from the end down
   {
      double pa[3] = {0, 0, 0}, po[3] = {0, 0, 0} ;
      for (size_t c=0; c<G; c++) {
         if (c >= ENDMAX)
            return false ;
         size_t u = G - 1 - c ;
         double dA[3], dO[3] ;
         for (int i=0; i<3; i++) {
            dA[i] = drop[i] + pa[i] ;
            dO[i] = drop[i] + po[i] ;
         }
         if (aDef(dO) < NEG)
            break ;
         int k = __builtin_popcount((unsigned)(u ^ (u >> 1))) ;
         if (opq(k) && ((sure >> k & 1) || presK[k] > 0)) {
            double L0 = one(k, dA), La = one(k, dO) ;
            total += L0 * t.IE[0][k] + (La - L0) * t.IE[1][k] ;
            eP[t.endAx[k]] += L0 ;
            viaT1 += La - L0 ;
         }
         for (int i=0; i<3; i++) {
            pa[i] += Q[i][k] ;
            if (opq(k))
               po[i] += Q[i][k] ;
         }
      }
   }
   // pairs, by classes
   double Tmax = 0 ;
   for (int f=0; f<2; f++)
      for (double x : t.T[f])
         Tmax = std::max(Tmax, std::fabs(x)) ;
   // neglected pair terms: at most 1e-11 (2D + 1) moves a stage, spread
   // over the classes (a class's window stops once count x P(u occurs,
   // no opaque group in the window) x the largest pair cost is below
   // its share)
   const double BUDGET = 1e-11 * (double)(2 * D + 1) ;
   double pairs = 0 ;
   bool done = false ;
   static const int grayMmax = getenv("REFSOLVE_GRAYM")
                               ? atoi(getenv("REFSOLVE_GRAYM")) : 7 ;
   for (int m=3; m<=std::min(w - 2, grayMmax) && !done; m+=2) {
      const int R = w - m ;
      const unsigned L = (1u << m) - 1 ;
      std::vector<double> C(R + 2, 0) ;   // binomials of r <= R, row by row
      auto choose = [&](int n, int k) {
         if (k < 0 || k > n)
            return 0.0 ;
         double c = 1 ;
         for (int i=1; i<=k; i++)
            c = c * (n - k + i) / i ;
         return c ;
      } ;
      // counts of H: none (no carry in the window): [h0][c];
      // carry: [kind 0 set, 1 clear, 2 off the top][h0][c]
      std::vector<std::array<double,2>> cntNone(R + 2, {0, 0}) ;
      std::vector<std::array<std::array<double,2>,3>> cnt(R + 3) ;
      for (auto &a : cnt)
         for (auto &x : a)
            x = {0, 0} ;
      for (int c=0; c<=R; c++)
         cntNone[c][c & 1] += choose(R, c) ;
      for (int s=0; s<=R; s++) {
         int h0 = s >= 1 ? 1 : 0 ;
         if (s == R)
            cnt[1][2][h0] += 1 ;             // all ones: one Gray bit set
         else if (s == R - 1)
            cnt[h0][0][h0] += 1 ;            // b = 0, nothing above
         else {
            int r = R - s - 1 ;
            for (int bb=0; bb<2; bb++)
               for (int c2=bb; c2<=r; c2+=2)
                  cnt[h0 + bb + c2][bb][h0] += choose(r, c2) ;
         }
      }
      std::vector<int> pcl(L + 1), dmn(L + 1), dpl(L + 1) ;
      bool fail = false ;
      double acc = 0, resid = 0 ;
      const double TAIL = BUDGET / ((double)(L + 1) * 8.0 * (R + 1)) ;
      for (unsigned L0=0; L0<=L && !fail; L0++)
         for (int h0=0; h0<2 && !fail; h0++) {
            unsigned g0 = 0 ;
            for (unsigned j=0; j<=L; j++) {
               unsigned v = L0 + j, cj = v >> m, lv = v & L ;
               unsigned g = ((lv ^ (lv >> 1)) & ((1u << (m - 1)) - 1)) |
                            ((((lv >> (m - 1)) & 1) ^ (unsigned)h0 ^ cj)
                             << (m - 1)) ;
               if (j == 0)
                  g0 = g ;
               pcl[j] = __builtin_popcount(g) ;
               dmn[j] = __builtin_popcount(g0 & ~g) ;
               dpl[j] = __builtin_popcount(g & ~g0) ;
            }
            unsigned tau = L0 == 0 ? L + 1 : (1u << m) - L0 ;
            for (int kind=(L0 == 0 ? 3 : 0); kind<(L0 == 0 ? 4 : 3) && !fail;
                 kind++)
               for (int c=0; c<=R; c++) {
                  double count = kind == 3 ? cntNone[c][h0] : cnt[c][kind][h0] ;
                  if (count == 0)
                     continue ;
                  int ku = pcl[0] + c ;
                  if (!opq(ku) || !((sure >> ku & 1) || presK[ku] > 0))
                     continue ;
                  unsigned jmax = kind == 2 ? tau - 1 : L ;
                  double gA[3] = {0, 0, 0}, gO[3] = {0, 0, 0} ;
                  double dA[3], dO[3] ;
                  bool brk = false ;
                  for (unsigned j=1; j<=jmax; j++) {
                     bool fl = j >= tau ;
                     int kh = pcl[j] + c +
                              (fl ? (kind == 0 ? 1 : kind == 1 ? -1 : 0) : 0) ;
                     for (int i=0; i<3; i++) {
                        dA[i] = drop[i] + gA[i] ;
                        dO[i] = drop[i] + gO[i] ;
                     }
                     if (opq(kh)) {
                        double Qa = two(ku, kh, dO) ;
                        double Q0 = (gA[0] == gO[0] && gA[1] == gO[1] &&
                                     gA[2] == gO[2]) ? Qa : two(ku, kh, dA) ;
                        int dm = dmn[j] + (fl && kind == 1) ;
                        int dp = dpl[j] + (fl && kind == 0) ;
                        size_t ix = b.ti(ku - dm, dm, dp) ;
                        acc += count * (Q0 * t.T[0][ix] +
                                        (Qa - Q0) * t.T[1][ix]) ;
                     }
                     if (kept(kh))
                        for (int i=0; i<3; i++) {
                           gA[i] += Q[i][kh] ;
                           if (!t.trans[kh])
                              gO[i] += Q[i][kh] ;
                        }
                     if (opq(kh)) {
                        for (int i=0; i<3; i++)
                           dO[i] = drop[i] + gO[i] ;
                        if (count * one(ku, dO) * Tmax < TAIL) {
                           brk = true ;
                           break ;
                        }
                     }
                  }
                  if (!brk && kind != 2) {
                     for (int i=0; i<3; i++)
                        dO[i] = drop[i] + gO[i] ;
                     resid += count * one(ku, dO) * Tmax ;
                     if (resid > BUDGET)
                        fail = true ;
                  }
               }
         }
      static const bool grayDbg = getenv("REFSOLVE_GRAYDBG") != nullptr ;
      if (grayDbg)
         fprintf(stderr, "gray w %d D %lld m %d %s resid %.3g (/2D %.3g) pn %.3f\n", w, (long long)D, m,
                 fail ? "fail" : "ok", resid, resid / (2.0 * Dd), t.pn) ;
      if (!fail) {
         pairs = acc ;
         done = true ;
      }
   }
   if (!done)
      return false ;
   total += pairs ;
   maxIdent = std::max(maxIdent, std::abs(sumFirst - 1)) ;
   sP[t.colAx] += viaT0 ;
   eP[t.colAx] += viaT1 ;
   for (int i=0; i<3; i++) {
      sPo[i] = sP[i] ;
      ePo[i] = eP[i] ;
   }
   totalOut = total ;
   return true ;
}

// ------------------------------------------------------------------
// Independent-presence model of a stage (for planning; -exact walks).
// Each group (Gray position) occurs independently with its exact
// marginal probability pi_k (k = its number of rows).  The stage is
// then a recursion over the reflected Gray code: a block of k low bits
// whose high bits have popcount c runs Gamma_k forwards or backwards;
// Gamma_k = [0 Gamma_{k-1}] [1 Gamma_{k-1}^R] and its reverse is
// [1 Gamma_{k-1}] [0 Gamma_{k-1}^R].  A block keeps, for gaps "all
// absent" (v = 0) and "opaque absent" (v = 1): the product of absences,
// the weight of each opaque group being first present (S) and last
// present (F) - totals, by popcount, and per low bit - and the sum of
// its internal pair terms.  Pairs across the middle factor into
// F(first half) x S(second half); with the pair cost modelled as
// T_f = g1_f(|g|) + g2_f(|h|) + beta_f |g & h| their sum needs only
// those summaries (|g & h| = the common high bits + the per-bit
// products; the top bits differ).  O(w^3) a stage.  The model is fitted
// per stage by least squares, trimming entries it cannot fit; the rest,
// dT = T - model (only for nearly equal g, h in the stages seen), is
// added for pairs at most 2^7 - 1 positions apart by the window classes
// of stageExpectGray.
struct TModel {
   std::vector<double> g1[2], g2[2] ;
   double beta[2] = {0, 0} ;
   std::vector<double> dT[2] ;   // T - model, by b.ti
   bool anyDT = false ;
} ;

static TModel fitTModel(const BandTab &b, const StageTab &t) {
   const int w = b.w ;
   TModel M ;
   for (int f=0; f<2; f++) {
      // unknowns: g1[0..w], g2[1..w] (g2[0] = 0: the gauge), beta
      const int NU = (w + 1) + w + 1 ;
      struct E { int a, bb, i ; double v ; } ;
      std::vector<E> es ;
      for (int i=0; i<=w; i++)
         for (int j=0; i+j<=w; j++)
            for (int k=0; i+j+k<=w; k++) {
               if (j + k == 0)
                  continue ;          // g = h: never a pair
               es.push_back({i + j, i + k, i, t.T[f][b.ti(i, j, k)]}) ;
            }
      std::vector<char> use(es.size(), 1) ;
      std::vector<double> x(NU, 0) ;
      for (int round=0; round<40; round++) {
         std::vector<double> A((size_t)NU * NU, 0), r(NU, 0) ;
         for (size_t e=0; e<es.size(); e++) {
            if (!use[e])
               continue ;
            int idx[3] = {es[e].a, es[e].bb > 0 ? w + es[e].bb : -1, NU - 1} ;
            double co[3] = {1, 1, (double)es[e].i} ;
            for (int p=0; p<3; p++) {
               if (idx[p] < 0)
                  continue ;
               r[idx[p]] += co[p] * es[e].v ;
               for (int q=0; q<3; q++)
                  if (idx[q] >= 0)
                     A[(size_t)idx[p] * NU + idx[q]] += co[p] * co[q] ;
            }
         }
         for (int p=0; p<NU; p++)
            A[(size_t)p * NU + p] += 1e-12 ;   // unknowns no entry fixes
         // Gaussian elimination with partial pivoting
         std::vector<double> rr = r ;
         std::vector<int> perm(NU) ;
         for (int p=0; p<NU; p++)
            perm[p] = p ;
         for (int c=0; c<NU; c++) {
            int pv = c ;
            for (int q=c+1; q<NU; q++)
               if (std::fabs(A[(size_t)q * NU + c]) > std::fabs(A[(size_t)pv * NU + c]))
                  pv = q ;
            if (pv != c) {
               for (int q=0; q<NU; q++)
                  std::swap(A[(size_t)c * NU + q], A[(size_t)pv * NU + q]) ;
               std::swap(rr[c], rr[pv]) ;
            }
            double d = A[(size_t)c * NU + c] ;
            for (int q=c+1; q<NU; q++) {
               double fct = A[(size_t)q * NU + c] / d ;
               if (fct == 0)
                  continue ;
               for (int s=c; s<NU; s++)
                  A[(size_t)q * NU + s] -= fct * A[(size_t)c * NU + s] ;
               rr[q] -= fct * rr[c] ;
            }
         }
         for (int c=NU-1; c>=0; c--) {
            double s = rr[c] ;
            for (int q=c+1; q<NU; q++)
               s -= A[(size_t)c * NU + q] * x[q] ;
            x[c] = s / A[(size_t)c * NU + c] ;
         }
         // trim: drop the worst-fitting tenth of the entries in use
         std::vector<std::pair<double,size_t>> res ;
         for (size_t e=0; e<es.size(); e++)
            if (use[e]) {
               double m = x[es[e].a] + (es[e].bb > 0 ? x[w + es[e].bb] : 0) +
                          x[NU - 1] * es[e].i ;
               res.push_back({std::fabs(m - es[e].v), e}) ;
            }
         std::sort(res.rbegin(), res.rend()) ;
         if (res.empty() || res[0].first < 1e-9 ||
             res.size() < es.size() / 2)
            break ;
         size_t drop = std::max<size_t>(1, res.size() / 10) ;
         for (size_t q=0; q<drop && res[q].first >= 1e-9; q++)
            use[res[q].second] = 0 ;
      }
      M.g1[f].assign(w + 1, 0) ;
      M.g2[f].assign(w + 1, 0) ;
      for (int a=0; a<=w; a++)
         M.g1[f][a] = x[a] ;
      for (int bb=1; bb<=w; bb++)
         M.g2[f][bb] = x[w + bb] ;
      M.beta[f] = x[NU - 1] ;
      M.dT[f].assign(t.T[f].size(), 0) ;
      for (int i=0; i<=w; i++)
         for (int j=0; i+j<=w; j++)
            for (int k=0; i+j+k<=w; k++) {
               if (j + k == 0)
                  continue ;
               double m = M.g1[f][i + j] + M.g2[f][i + k] + M.beta[f] * i ;
               double d = t.T[f][b.ti(i, j, k)] - m ;
               if (std::fabs(d) < 1e-9)
                  d = 0 ;
               M.dT[f][b.ti(i, j, k)] = d ;
               M.anyDT |= d != 0 ;
            }
   }
   return M ;
}

static const TModel &tModel(const BandTab &b, const StageTab &t) {
   static std::map<const StageTab *, TModel> cache ;
   auto it = cache.find(&t) ;
   if (it == cache.end())
      it = cache.emplace(&t, fitTModel(b, t)).first ;
   return it->second ;
}

struct IBlock {
   double Z[2] ;                      // P(all absent), P(opaque absent)
   double St[2], Ft[2] ;              // totals
   std::vector<double> Spc[2], Fpc[2] ;   // by full popcount
   std::vector<double> Sb[2], Fb[2] ;     // by low bit
   double pairs ;
} ;

static double stageExpectIndep(const BandTab &b, const StageTab &t, ll D,
                               int odd, unsigned keep,
                               const std::vector<double> &pik,
                               const std::vector<double> &binom,
                               double sPo[3], double ePo[3]) {
   const int w = b.w ;
   const TModel &M = tModel(b, t) ;
   auto opq = [&](int k) { return (keep >> k & 1) && !t.trans[k] ; } ;
   // blocks[k][c][dir]
   std::vector<std::vector<std::array<IBlock,2>>> bl(w + 1) ;
   for (int k=0; k<=w; k++)
      bl[k].resize(w - k + 1) ;
   for (int c=0; c<=w; c++)
      for (int d=0; d<2; d++) {
         IBlock &B = bl[0][c][d] ;
         double p = (keep >> c & 1) ? pik[c] : 0 ;
         bool o = opq(c) ;
         B.Z[0] = 1 - p ;
         B.Z[1] = o ? 1 - p : 1 ;
         for (int v=0; v<2; v++) {
            B.St[v] = B.Ft[v] = o ? p : 0 ;
            B.Spc[v].assign(w + 1, 0) ;
            B.Fpc[v].assign(w + 1, 0) ;
            B.Spc[v][c] = B.Fpc[v][c] = B.St[v] ;
         }
         B.pairs = 0 ;
      }
   for (int k=1; k<=w; k++)
      for (int c=0; c<=w-k; c++)
         for (int d=0; d<2; d++) {
            int t1 = d == 0 ? 0 : 1, t2 = 1 - t1 ;
            const IBlock &P1 = bl[k-1][c + t1][0] ;   // Gamma_{k-1} forward
            const IBlock &P2 = bl[k-1][c + t2][1] ;   // Gamma_{k-1} reversed
            IBlock &B = bl[k][c][d] ;
            B.pairs = P1.pairs + P2.pairs ;
            double X[2][2] ;
            for (int v=0; v<2; v++) {
               double z1 = P1.Z[v], z2 = P2.Z[v] ;
               B.St[v] = P1.St[v] + z1 * P2.St[v] ;
               B.Ft[v] = z2 * P1.Ft[v] + P2.Ft[v] ;
               B.Spc[v].assign(w + 1, 0) ;
               B.Fpc[v].assign(w + 1, 0) ;
               for (int a=0; a<=w; a++) {
                  B.Spc[v][a] = P1.Spc[v][a] + z1 * P2.Spc[v][a] ;
                  B.Fpc[v][a] = z2 * P1.Fpc[v][a] + P2.Fpc[v][a] ;
               }
               B.Sb[v].assign(k, 0) ;
               B.Fb[v].assign(k, 0) ;
               for (int q=0; q<k-1; q++) {
                  B.Sb[v][q] = P1.Sb[v][q] + z1 * P2.Sb[v][q] ;
                  B.Fb[v][q] = z2 * P1.Fb[v][q] + P2.Fb[v][q] ;
               }
               B.Sb[v][k-1] = t1 * P1.St[v] + t2 * z1 * P2.St[v] ;
               B.Fb[v][k-1] = t1 * z2 * P1.Ft[v] + t2 * P2.Ft[v] ;
               // pairs across the middle: g last present in P1, h first
               // present in P2, |g & h| = c + common low bits
               double FS = P1.Ft[v] * P2.St[v], bits = 0 ;
               for (int q=0; q<k-1; q++)
                  bits += P1.Fb[v][q] * P2.Sb[v][q] ;
               for (int f=0; f<2; f++) {
                  double g1s = 0, g2s = 0 ;
                  for (int a=0; a<=w; a++) {
                     g1s += P1.Fpc[v][a] * M.g1[f][a] ;
                     g2s += P2.Spc[v][a] * M.g2[f][a] ;
                  }
                  X[v][f] = g1s * P2.St[v] + P1.Ft[v] * g2s +
                            M.beta[f] * (c * FS + bits) ;
               }
            }
            B.pairs += X[0][0] + X[1][1] - X[0][1] ;
            B.Z[0] = P1.Z[0] * P2.Z[0] ;
            B.Z[1] = P1.Z[1] * P2.Z[1] ;
         }
   const IBlock &W = bl[w][0][0] ;
   double total = (double)(2 * D + (odd ? 1 : 0)) ;
   double sP[3] = {0, 0, 0}, eP[3] = {0, 0, 0}, viaT0 = 0, viaT1 = 0 ;
   for (int k=0; k<=w; k++)
      if (keep >> k & 1)
         total += binom[k] * pik[k] * (t.Ob[k] - 1) ;
   total += W.Z[1] * t.JJ1 ;
   viaT0 += W.Z[1] ;
   viaT1 += W.Z[1] ;
   for (int k=0; k<=w; k++) {
      double s0 = W.Spc[0][k], sa = W.Spc[1][k] ;
      double f0 = W.Fpc[0][k], fa = W.Fpc[1][k] ;
      if (s0 == 0 && sa == 0 && f0 == 0 && fa == 0)
         continue ;
      total += s0 * t.IJ[0][k] + (sa - s0) * t.IJ[1][k] ;
      total += f0 * t.IE[0][k] + (fa - f0) * t.IE[1][k] ;
      sP[t.startAx[k]] += s0 ;
      eP[t.endAx[k]] += f0 ;
      viaT0 += sa - s0 ;
      viaT1 += fa - f0 ;
   }
   total += W.pairs ;
   // dT for near pairs (window classes, independent presences)
   if (M.anyDT) {
      static const int dtm = getenv("REFSOLVE_DTM") ? atoi(getenv("REFSOLVE_DTM")) : 7 ;
      const int m = std::min(dtm, w - 2) ;
      if (m >= 1) {
         const int R = w - m ;
         const unsigned L = (1u << m) - 1 ;
         auto choose = [&](int n, int k) {
            if (k < 0 || k > n)
               return 0.0 ;
            double c = 1 ;
            for (int i=1; i<=k; i++)
               c = c * (n - k + i) / i ;
            return c ;
         } ;
         std::vector<std::array<double,2>> cntNone(R + 2, {0, 0}) ;
         std::vector<std::array<std::array<double,2>,3>> cnt(R + 3) ;
         for (auto &a : cnt)
            for (auto &x : a)
               x = {0, 0} ;
         for (int c=0; c<=R; c++)
            cntNone[c][c & 1] += choose(R, c) ;
         for (int s=0; s<=R; s++) {
            int h0 = s >= 1 ? 1 : 0 ;
            if (s == R)
               cnt[1][2][h0] += 1 ;
            else if (s == R - 1)
               cnt[h0][0][h0] += 1 ;
            else {
               int r = R - s - 1 ;
               for (int bb=0; bb<2; bb++)
                  for (int c2=bb; c2<=r; c2+=2)
                     cnt[h0 + bb + c2][bb][h0] += choose(r, c2) ;
            }
         }
         std::vector<double> lq(w + 1) ;
         for (int k=0; k<=w; k++) {
            double p = (keep >> k & 1) ? pik[k] : 0 ;
            lq[k] = p >= 1 ? -INFINITY : std::log1p(-p) ;
         }
         auto pk = [&](int k) { return (keep >> k & 1) ? pik[k] : 0.0 ; } ;
         std::vector<int> pcl(L + 1), dmn(L + 1), dpl(L + 1) ;
         double acc = 0 ;
         for (unsigned L0=0; L0<=L; L0++)
            for (int h0=0; h0<2; h0++) {
               unsigned g0 = 0 ;
               for (unsigned j=0; j<=L; j++) {
                  unsigned v = L0 + j, cj = v >> m, lv = v & L ;
                  unsigned g = ((lv ^ (lv >> 1)) & ((1u << (m - 1)) - 1)) |
                               ((((lv >> (m - 1)) & 1) ^ (unsigned)h0 ^ cj)
                                << (m - 1)) ;
                  if (j == 0)
                     g0 = g ;
                  pcl[j] = __builtin_popcount(g) ;
                  dmn[j] = __builtin_popcount(g0 & ~g) ;
                  dpl[j] = __builtin_popcount(g & ~g0) ;
               }
               unsigned tau = L0 == 0 ? L + 1 : (1u << m) - L0 ;
               for (int kind=(L0 == 0 ? 3 : 0); kind<(L0 == 0 ? 4 : 3); kind++)
                  for (int c=0; c<=R; c++) {
                     double count = kind == 3 ? cntNone[c][h0] : cnt[c][kind][h0] ;
                     if (count == 0)
                        continue ;
                     int ku = pcl[0] + c ;
                     if (!opq(ku) || pk(ku) <= 0)
                        continue ;
                     double pu = pk(ku), la = 0, lo = 0 ;
                     unsigned jmax = kind == 2 ? tau - 1 : L ;
                     for (unsigned j=1; j<=jmax; j++) {
                        bool fl = j >= tau ;
                        int kh = pcl[j] + c +
                                 (fl ? (kind == 0 ? 1 : kind == 1 ? -1 : 0) : 0) ;
                        if (opq(kh)) {
                           int dm = dmn[j] + (fl && kind == 1) ;
                           int dp = dpl[j] + (fl && kind == 0) ;
                           size_t ix = b.ti(ku - dm, dm, dp) ;
                           double d0 = M.dT[0][ix], d1 = M.dT[1][ix] ;
                           if (d0 != 0 || d1 != 0) {
                              double pp = pu * pk(kh) ;
                              double W0 = pp * std::exp(la) ;
                              double Wa = pp * std::exp(lo) ;
                              acc += count * (W0 * d0 + (Wa - W0) * d1) ;
                           }
                           lo += lq[kh] ;
                        }
                        la += lq[kh] ;
                        if (count * pu * std::exp(lo) < 1e-12)
                           break ;
                     }
                  }
            }
         total += acc ;
      }
   }
   sP[t.colAx] += viaT0 ;
   eP[t.colAx] += viaT1 ;
   for (int i=0; i<3; i++) {
      sPo[i] = sP[i] ;
      ePo[i] = eP[i] ;
   }
   return total ;
}

double stageExpect(const BandTab &b, const StageTab &t, ll D, int odd,
                   double *identErr, double *startP = nullptr,
                   double *endP = nullptr) {
   double sP[3] = {0, 0, 0}, eP[3] = {0, 0, 0}, viaT0 = 0, viaT1 = 0 ;
   int w = b.w ;
   size_t G = (size_t)1 << w ;
   double Dd = (double)D ;
   auto qwn = weightProbs(w, t.pn), qwf = weightProbs(w, t.pf) ;
   auto qwm = midWeights(w, t.pm, odd) ;
   // Classes of groups by number of rows k.  "Sure": a group of the
   // class is absent with probability < 1e-18 (taken as present).
   // Dropped (taken as absent): the classes expected to have the
   // fewest groups present, as long as those expectations add up to at
   // most 1e-7 (each present group changes the count by at most a few
   // dozen moves, so this is far below 1e-4 moves).
   std::vector<double> binom(w + 1, 1), presK(w + 1) ;
   for (int k=1; k<=w; k++)
      binom[k] = binom[k-1] * (w - k + 1) / k ;
   unsigned keep = 0, sure = 0, trans = 0 ;
   std::vector<std::pair<double,int>> expect ;
   for (int k=0; k<=w; k++) {
      double la = Dd * (std::log1p(-qwn[k]) + std::log1p(-qwf[k])) +
                  std::log1p(-qwm[k]) ;
      presK[k] = -std::expm1(la) ;
      keep |= 1u << k ;
      if (la < -41.5)
         sure |= 1u << k ;
      if (t.trans[k])
         trans |= 1u << k ;
      expect.push_back({binom[k] * presK[k], k}) ;
   }
   std::sort(expect.begin(), expect.end()) ;
   double dropped = 0, dropMass[3] = {0, 0, 0} ;
   for (auto &e : expect) {
      if (dropped + e.first > 1e-7)
         break ;
      dropped += e.first ;
      dropMass[0] += binom[e.second] * qwn[e.second] ;
      dropMass[1] += binom[e.second] * qwf[e.second] ;
      dropMass[2] += binom[e.second] * qwm[e.second] ;
      keep &= ~(1u << e.second) ;
      qwn[e.second] = qwf[e.second] = qwm[e.second] = 0 ;
   }
   // independent presences (planning): REFSOLVE_EXACT=1 for the exact
   // formula at every width
   static const bool exactAll = getenv("REFSOLVE_EXACT") != nullptr ;
   static const int indepW = getenv("REFSOLVE_INDEPW")
                             ? atoi(getenv("REFSOLVE_INDEPW")) : 12 ;
   if (!exactAll && w >= indepW) {
      double s3[3], e3[3] ;
      double tot = stageExpectIndep(b, t, D, odd, keep, presK, binom, s3, e3) ;
      for (int i=0; i<3; i++) {
         if (startP)
            startP[i] = s3[i] ;
         if (endP)
            endP[i] = e3[i] ;
      }
      return tot ;
   }
   if ((keep & ~sure) == 0) {
      // every kept group occurs: a fixed walk
      const Walk &wk = walkCounts(b, keep, trans) ;
      double total = (double)(2 * D + (odd ? 1 : 0)) ;
      for (int k=0; k<=w; k++)
         if (keep >> k & 1)
            total += binom[k] * (t.Ob[k] - 1) ;
      for (int f=0; f<2; f++)
         for (size_t i=0; i<wk.cnt[f].size(); i++)
            if (wk.cnt[f][i] != 0)
               total += wk.cnt[f][i] * t.T[f][i] ;
      int sa, ea ;
      if (wk.firstK < 0) {
         total += t.JJ1 ;
         sa = ea = t.colAx ;
      } else {
         total += t.IJ[wk.firstF][wk.firstK] + t.IE[wk.lastF][wk.lastK] ;
         sa = wk.firstF ? t.colAx : t.startAx[wk.firstK] ;
         ea = wk.lastF ? t.colAx : t.endAx[wk.lastK] ;
      }
      for (int i=0; i<3; i++) {
         if (startP)
            startP[i] = i == sa ;
         if (endP)
            endP[i] = i == ea ;
      }
      return total ;
   }
   // by Gray classes (no walk over the 2^w positions) when it applies;
   // REFSOLVE_DIRECT=1: always walk (for checking)
   static const bool direct = getenv("REFSOLVE_DIRECT") != nullptr ;
   double grayChk = -1 ;
   static const int grayW = getenv("REFSOLVE_GRAYW")
                            ? atoi(getenv("REFSOLVE_GRAYW")) : 10 ;
   if (!direct && w >= grayW) {
      double tot, s3[3], e3[3], mi = 0 ;
      if (stageExpectGray(b, t, D, odd, keep, sure, qwn, qwf, qwm, presK,
                          binom, dropMass, tot, s3, e3, mi)) {
         static const bool grayChkOn = getenv("REFSOLVE_GRAYCHK") != nullptr ;
         if (!grayChkOn) {
            if (identErr)
               *identErr = std::max(*identErr, mi) ;
            for (int i=0; i<3; i++) {
               if (startP)
                  startP[i] = s3[i] ;
               if (endP)
                  endP[i] = e3[i] ;
            }
            return tot ;
         }
         grayChk = tot ;
      }
   }
   std::vector<double> qn(G), qf(G), qm(G) ;
   // prefix / suffix sums: all groups (P, S), transparent ones (PT, ST)
   std::vector<double> Pn(G + 1, 0), Pf(G + 1, 0), Sn(G + 1, 0),
      Sf(G + 1, 0), PTn(G + 1, 0), PTf(G + 1, 0), STn(G + 1, 0),
      STf(G + 1, 0), Pm(G + 1, 0), Sm(G + 1, 0), PTm(G + 1, 0),
      STm(G + 1, 0) ;
   std::vector<int> pc(G) ;
   std::vector<char> tr(G) ;
   for (size_t u=0; u<G; u++) {
      pc[u] = __builtin_popcount(grayPattern((unsigned)u)) ;
      tr[u] = t.trans[pc[u]] ;
      qn[u] = qwn[pc[u]] ;
      qf[u] = qwf[pc[u]] ;
      qm[u] = qwm[pc[u]] ;
   }
   for (size_t u=0; u<G; u++) {
      Pn[u+1] = Pn[u] + qn[u] ;
      Pf[u+1] = Pf[u] + qf[u] ;
      PTn[u+1] = PTn[u] + (tr[u] ? qn[u] : 0) ;
      PTf[u+1] = PTf[u] + (tr[u] ? qf[u] : 0) ;
      Pm[u+1] = Pm[u] + qm[u] ;
      PTm[u+1] = PTm[u] + (tr[u] ? qm[u] : 0) ;
   }
   for (size_t u=G; u-->0; ) {
      Sn[u] = Sn[u+1] + qn[u] ;
      Sf[u] = Sf[u+1] + qf[u] ;
      STn[u] = STn[u+1] + (tr[u] ? qn[u] : 0) ;
      STf[u] = STf[u+1] + (tr[u] ? qf[u] : 0) ;
      Sm[u] = Sm[u+1] + qm[u] ;
      STm[u] = STm[u+1] + (tr[u] ? qm[u] : 0) ;
   }
   // Total kept mass, exactly 1 - the dropped mass (the q of all
   // classes sum to 1).  Complements are formed as this minus the gap
   // (a difference of prefix sums), not as prefix + suffix sums: those
   // carry up to ~1e-12 of rounding over 2^w terms, which the D-th power
   // in a(S) turned into relative errors of D x 1e-12.
   const double Tn = 1 - dropMass[0], Tf = 1 - dropMass[1] ;
   const double Tm = odd ? 1 - dropMass[2] : 1 ;
   // a(S) from the complements of S (cn, cf, cm: the probabilities of
   // a near / far / middle-layer pattern outside S)
   // (even n: no middle layer, cm ignored)
   auto a = [&](double cn, double cf, double cm) {
      if (!odd)
         cm = 1 ;
      if (cn <= 0 || cf <= 0 || cm <= 0)
         return 0.0 ;
      return std::exp(Dd * (std::log(cn) + std::log(cf)) + std::log(cm)) ;
   } ;
   // log(a(S + X) / a(S)), X with probabilities xn, xf, xm (-inf when X
   // holds all that is left of the middle layer)
   auto dl = [&](double xn, double cn, double xf, double cf, double xm,
                 double cm) {
      double r = Dd * (fastLog1p(-xn / cn) + fastLog1p(-xf / cf)) ;
      if (!odd || xm <= 0)
         return r ;
      return xm >= cm ? -INFINITY : r + fastLog1p(-xm / cm) ;
   } ;
   // P(x occurs, S does not) = a(S) - a(S + x)
   auto one = [&](size_t x, double cn, double cf, double cm) {
      double A = a(cn, cf, cm) ;
      if (A == 0)
         return 0.0 ;
      return A * -fastExpm1(dl(qn[x], cn, qf[x], cf, qm[x], cm)) ;
   } ;
   // P(x, y occur, S does not), x < y
   auto two = [&](size_t x, size_t y, double cn, double cf, double cm) {
      double A = a(cn, cf, cm) ;
      if (A == 0)
         return 0.0 ;
      double dx = dl(qn[x], cn, qf[x], cf, qm[x], cm) ;
      double dy = dl(qn[y], cn, qf[y], cf, qm[y], cm) ;
      double dxy = dl(qn[x] + qn[y], cn, qf[x] + qf[y], cf,
                      qm[x] + qm[y], cm) ;
      return A * (-fastExpm1(dx) - fastExpm1(dy) + fastExpm1(dxy)) ;
   } ;
   // next group after each position whose class is in a mask; the
   // pairs from g only visit classes with pres(g) pres(h) >= 1e-18
   // (presence events are negatively associated, so a skipped pair
   // has probability below that)
   std::map<unsigned, std::vector<unsigned>> nextIn ;
   auto nextArr = [&](unsigned mask) -> const std::vector<unsigned> & {
      auto it = nextIn.find(mask) ;
      if (it != nextIn.end())
         return it->second ;
      auto &v = nextIn[mask] ;
      v.assign(G + 1, (unsigned)G) ;
      for (size_t u=G; u-->0; )
         v[u] = (mask >> pc[u] & 1) ? (unsigned)u : v[u+1] ;
      return v ;
   } ;
   struct ChkOut {
      double &g ; const StageTab &t ; double &tot ;
      ~ChkOut() {
         if (g >= 0 && std::fabs(g - tot) > 1e-6 * std::max(1.0, std::fabs(tot)))
            fprintf(stderr, "GRAYCHK pn %.4f pf %.4f direct %.10g gray %.10g diff %.4g\n",
                    t.pn, t.pf, tot, g, g - tot) ;
      }
   } ;
   double total = (double)(2 * D + (odd ? 1 : 0)) ;
   ChkOut chkOut{grayChk, t, total} ;
   double maxIdent = 0 ;
   // no opaque group at all: joint to joint through transparent ones
   double sumFirst = 0 ;
   {
      double P = a(PTn[G], PTf[G], PTm[G]) ;
      sumFirst += P ;
      total += P * t.JJ1 ;
      viaT0 += P ;
      viaT1 += P ;
   }
   // Shortcuts (exact to 1e-18): nothing is first after a sure group
   // (or, for "first opaque", after a sure opaque one), nothing is last
   // before one, and two sure groups with no kept group between are
   // consecutive.
   auto isSure = [&](size_t u) { return (sure >> pc[u] & 1) != 0 ; } ;
   auto isKept = [&](size_t u) { return (keep >> pc[u] & 1) != 0 ; } ;
   size_t firstSure = G, firstSureO = G, lastSure = 0, lastSureO = 0 ;
   bool anySure = false, anySureO = false ;
   for (size_t u=0; u<G; u++)
      if (isKept(u) && isSure(u)) {
         firstSure = std::min(firstSure, u) ;
         lastSure = u ;
         anySure = true ;
         if (!tr[u]) {
            firstSureO = std::min(firstSureO, u) ;
            lastSureO = u ;
            anySureO = true ;
         }
      }
   const auto &nextKeptArr = nextArr(keep) ;
   for (size_t u=0; u<G; u++) {
      if (!isKept(u))
         continue ;
      double pres = isSure(u) ? 1 : presK[pc[u]] ;
      total += pres * (t.Ob[pc[u]] - 1) ;   // the -1: its column turn
      if (tr[u] || pres <= 0)
         continue ;
      // u first opaque: [0, u) absent (P0) or its opaque part (Pany)
      double P0 = u > firstSure ? 0 : one(u, Tn - Pn[u], Tf - Pf[u], Tm - Pm[u]) ;
      double Pa = u > firstSureO ? 0
                : one(u, Tn - (Pn[u] - PTn[u]), Tf - (Pf[u] - PTf[u]),
                      Tm - (Pm[u] - PTm[u])) ;
      sumFirst += Pa ;
      total += P0 * t.IJ[0][pc[u]] + (Pa - P0) * t.IJ[1][pc[u]] ;
      sP[t.startAx[pc[u]]] += P0 ;
      viaT0 += Pa - P0 ;
      // u last opaque: (u, G) absent, or its opaque part
      double L0 = anySure && u < lastSure ? 0
                : one(u, Tn - Sn[u+1], Tf - Sf[u+1], Tm - Sm[u+1]) ;
      double La = anySureO && u < lastSureO ? 0
                : one(u, Tn - (Sn[u+1] - STn[u+1]), Tf - (Sf[u+1] - STf[u+1]),
                      Tm - (Sm[u+1] - STm[u+1])) ;
      total += L0 * t.IE[0][pc[u]] + (La - L0) * t.IE[1][pc[u]] ;
      eP[t.endAx[pc[u]]] += L0 ;
      viaT1 += La - L0 ;
      double sumPair = 0 ;
      unsigned pg = grayPattern((unsigned)u) ;
      unsigned mask = 0 ;
      for (int k=0; k<=w; k++)
         if ((keep >> k & 1) && presK[k] * pres >= 1e-18)
            mask |= 1u << k ;
      const auto &nx = nextArr(mask) ;
      size_t hn = nextKeptArr[u+1] ;
      if (isSure(u) && hn < G && isSure(hn) && !tr[hn]) {
         // the next kept group is opaque and sure: it follows u
         unsigned ph = grayPattern((unsigned)hn) ;
         total += t.T[0][b.ti(__builtin_popcount(pg & ph),
                              __builtin_popcount(pg & ~ph),
                              __builtin_popcount(ph & ~pg))] ;
         maxIdent = std::max(maxIdent, std::abs(1 + La - pres)) ;
         continue ;
      }
      if (!odd) {
         // even n: the same terms, with the logs of the complements
         // carried from one h to the next (each step removes a little
         // mass: log1p by its series) and shared subexpressions
         double qnu = qn[u], qfu = qf[u] ;
         double pcn = 0, pcf = 0, pon = 0, pof = 0 ;   // reciprocals
         double AO = 0, A0 = 0 ;
         bool firstO = true, first0 = true ;
         // c: the complement now (r = 1 / c), p: 1 / c before; A = a(c)
         // carried multiplicatively (each step removes a little mass)
         auto upd = [&](double &A, double &pn_, double &pf_, double cn_,
                        double cf_, double rn_, double rf_, bool &f) {
            if (f)
               A = std::exp(Dd * (std::log(cn_) + std::log(cf_))) ;
            else
               A *= 1 + fastExpm1(Dd * (fastLog1p(cn_ * pn_ - 1) +
                                        fastLog1p(cf_ * pf_ - 1))) ;
            pn_ = rn_, pf_ = rf_, f = false ;
         } ;
         for (size_t h=nx[u+1]; h<G; h=nx[h+1]) {
            double cn = Tn - (Pn[h] - Pn[u+1]), cf = Tf - (Pf[h] - Pf[u+1]) ;
            double cnO = cn + (PTn[h] - PTn[u+1]) ;
            double cfO = cf + (PTf[h] - PTf[u+1]) ;
            if (cnO <= 0 || cfO <= 0)
               break ;
            double rnO = 1 / cnO, rfO = 1 / cfO ;
            upd(AO, pon, pof, cnO, cfO, rnO, rfO, firstO) ;
            double eO = fastExpm1(Dd * (fastLog1p(-qnu * rnO) +
                                        fastLog1p(-qfu * rfO))) ;
            // the pair terms of u from h on are disjoint events within
            // "u occurs and no opaque group in (u, h)"
            if (AO * -eO < PAIR_TAIL)
               break ;
            if (tr[h])
               continue ;
            double qnh = qn[h], qfh = qf[h] ;
            double xnO = qnu * rnO, xfO = qfu * rfO ;
            double ynO = qnh * rnO, yfO = qfh * rfO ;
            // Q0 <= Qa <= a(cO) e_x e_y, |e_y| <= D (yn + yf) / (1 - y):
            // pairs below 1e-14 are dropped (at most ~1e10 pairs at
            // n = 2^30, each costing < 100 moves: < 0.01 moves)
            if (AO * -eO * Dd * (ynO + yfO) * 1.01 < 1e-14 &&
                ynO < 1e-3 && yfO < 1e-3)
               continue ;
            if (cn <= 0 || cf <= 0)
               continue ;
            double eyO = fastExpm1(Dd * (fastLog1p(-ynO) + fastLog1p(-yfO))) ;
            double Qa = AO * pairShare(eO, eyO, xnO, ynO, xfO, yfO, Dd) ;
            if (Qa == 0)
               continue ;
            double Q0 = Qa ;
            if (cn != cnO || cf != cfO) {
               // transparent groups in (u, h): the all-groups version
               double rn = 1 / cn, rf = 1 / cf ;
               upd(A0, pcn, pcf, cn, cf, rn, rf, first0) ;
               double xn = qnu * rn, xf = qfu * rf ;
               double yn = qnh * rn, yf = qfh * rf ;
               double ex = fastExpm1(Dd * (fastLog1p(-xn) + fastLog1p(-xf))) ;
               double ey = fastExpm1(Dd * (fastLog1p(-yn) + fastLog1p(-yf))) ;
               Q0 = A0 == 0 ? 0 : A0 * pairShare(ex, ey, xn, yn, xf, yf, Dd) ;
            }
            sumPair += Qa ;
            unsigned ph = grayPattern((unsigned)h) ;
            size_t ix = b.ti(__builtin_popcount(pg & ph),
                             __builtin_popcount(pg & ~ph),
                             __builtin_popcount(ph & ~pg)) ;
            total += Q0 * t.T[0][ix] + (Qa - Q0) * t.T[1][ix] ;
         }
      } else
      for (size_t h=nx[u+1]; h<G; h=nx[h+1]) {
         double cn = Tn - (Pn[h] - Pn[u+1]), cf = Tf - (Pf[h] - Pf[u+1]) ;
         double cm = Tm - (Pm[h] - Pm[u+1]) ;
         double cnO = cn + (PTn[h] - PTn[u+1]) ;
         double cfO = cf + (PTf[h] - PTf[u+1]) ;
         double cmO = cm + (PTm[h] - PTm[u+1]) ;
         if (a(cnO, cfO, cmO) < 1e-16)
            break ;
         if (tr[h])
            continue ;
         double Q0 = two(u, h, cn, cf, cm) ;
         double Qa = two(u, h, cnO, cfO, cmO) ;
         if (Qa == 0)
            continue ;
         sumPair += Qa ;
         unsigned ph = grayPattern((unsigned)h) ;
         size_t ix = b.ti(__builtin_popcount(pg & ph),
                          __builtin_popcount(pg & ~ph),
                          __builtin_popcount(ph & ~pg)) ;
         total += Q0 * t.T[0][ix] + (Qa - Q0) * t.T[1][ix] ;
      }
      // an opaque group that occurs has a next opaque one or is last
      maxIdent = std::max(maxIdent, std::abs(sumPair + La - pres)) ;
   }
   maxIdent = std::max(maxIdent, std::abs(sumFirst - 1)) ;
   if (identErr)
      *identErr = std::max(*identErr, maxIdent) ;
   sP[t.colAx] += viaT0 ;
   eP[t.colAx] += viaT1 ;
   for (int i=0; i<3; i++) {
      if (startP)
         startP[i] = sP[i] ;
      if (endP)
         endP[i] = eP[i] ;
   }
   return total ;
}

}

double expectedBandMoves(Chain &chain, int w, ll D, int odd,
                         double *errBound) {
   if (errBound)
      *errBound = 0 ;
   const BandTab &b = bandTab(chain, w) ;
   if (D == 0 && !odd) {         // no groups at all: run it directly
      Moves m ;
      for (auto &t : b.st) {
         m.insert(m.end(), t.head.begin(), t.head.end()) ;
         m.insert(m.end(), t.tail.begin(), t.tail.end()) ;
      }
      return (double)merged(m) ;
   }
   double total = b.joints, bound = 0 ;
   std::vector<std::array<double,3>> sP(b.st.size()), eP(b.st.size()) ;
   for (size_t s=0; s<b.st.size(); s++)
      total += stageExpect(b, b.st[s], D, odd, nullptr, sP[s].data(),
                           eP[s].data()) ;
   // Joints that merge to one run: when the units on both sides touch
   // it on its axis, layers on that axis (at most the 2D + 1 column
   // turns, w rows and 2 outer layers) may merge across it, each
   // changing the count by at most 2.
   for (size_t s=1; s<b.st.size(); s++) {
      int ax = b.jointAx[s] ;
      if (ax >= 0)
         bound += std::min(eP[s-1][ax], sP[s][ax]) *
                  2.0 * (double)(2 * D + 1 + w + 2) ;
   }
   if (errBound)
      *errBound = bound ;
   return total ;
}

int checkBandMath(Chain &chain, int w, ll D, int odd, int trials) {
   const BandTab &b = bandTab(chain, w) ;
   std::vector<int> rows = rowDepths(w) ;
   int bad = 0, events = 0 ;
   std::uniform_real_distribution<double> U(0, 1) ;
   for (int tr=0; tr<trials; tr++) {
      int nv = 2 * (w + 4 + (int)D) + (odd ? 1 : 0) ;
      int mid = odd ? (nv + 1) / 2 : 0 ;
      MergeCounter mc(nv) ;
      TurnFn turn = [&](int f, int k, int q) {
         mc.add(mv{k, (short)f, (short)q}) ;
      } ;
      std::vector<int> deep ;
      for (ll i=0; i<D; i++)
         deep.push_back(w + 2 + (int)i) ;
      double formula = b.joints ;
      std::vector<int> firstAx, lastAx ;
      bool single = false ;
      for (auto &t : b.st) {
         std::vector<int> nearp(D, 0), farp(D, 0) ;
         for (ll c=0; c<D; c++)
            for (int i=0; i<w; i++) {
               if (U(rng) < t.pn)
                  nearp[c] |= 1 << i ;
               if (U(rng) < t.pf)
                  farp[c] |= 1 << i ;
            }
         int midp = 0 ;
         if (odd == 2)
            for (int i=0; i<w; i++)
               if (U(rng) < t.pm)
                  midp |= 1 << i ;
         execStage(turn, *t.st, t.sd->R, rows, deep, nearp, farp, mid,
                   t.sd->fx, 0, midp) ;
         // the groups that occur, in Gray order
         std::vector<unsigned> ranks ;
         for (ll c=0; c<D; c++) {
            ranks.push_back(grayRank((unsigned)nearp[c])) ;
            ranks.push_back(grayRank((unsigned)farp[c])) ;
         }
         if (odd)
            ranks.push_back(grayRank((unsigned)midp)) ;
         std::sort(ranks.begin(), ranks.end()) ;
         ranks.erase(std::unique(ranks.begin(), ranks.end()), ranks.end()) ;
         if (ranks.empty())
            error("! checkBandMath needs D > 0 or a middle layer") ;
         formula += (double)(2 * D + (odd ? 1 : 0)) - (double)ranks.size() ;
         // walk the opaque units: -1 stands for the joints
         long prev = -1 ;
         bool between = false ;
         for (unsigned r : ranks) {
            int k = __builtin_popcount(grayPattern(r)) ;
            formula += t.Ob[k] ;
            if (t.trans[k]) {
               between = true ;
               continue ;
            }
            int f = between ? 1 : 0 ;
            if (prev < 0)
               formula += t.IJ[f][k] ;
            else {
               unsigned pg = grayPattern((unsigned)prev), ph = grayPattern(r) ;
               formula += t.T[f][b.ti(__builtin_popcount(pg & ph),
                                      __builtin_popcount(pg & ~ph),
                                      __builtin_popcount(ph & ~pg))] ;
            }
            prev = r ;
            between = false ;
         }
         if (prev < 0)
            formula += t.JJ1 ;
         else
            formula += t.IE[between ? 1 : 0]
                           [__builtin_popcount(grayPattern((unsigned)prev))] ;
         if (ranks.size() == 1)
            single = true ;
         int k0 = __builtin_popcount(grayPattern(ranks[0])) ;
         firstAx.push_back(t.trans[k0] ? t.colAx : t.startAx[k0]) ;
         lastAx.push_back(prev < 0 || between ? t.colAx
               : t.endAx[__builtin_popcount(grayPattern((unsigned)prev))]) ;
      }
      bool event = single ;
      for (size_t s=1; s<b.st.size(); s++)
         if (b.jointAx[s] >= 0 && lastAx[s-1] == b.jointAx[s] &&
             firstAx[s] == b.jointAx[s])
            event = true ;
      if (event) {
         events++ ;
         continue ;
      }
      if (formula != (double)mc.count()) {
         if (bad < 5)
            std::cout << "checkBandMath w=" << w << " D=" << D << " odd="
                      << odd << ": formula " << formula << " executor "
                      << mc.count() << std::endl ;
         bad++ ;
      }
   }
   if (events && getenv("BMEVENTS"))
      std::cout << "checkBandMath w=" << w << " D=" << D << ": " << events
                << " of " << trials << " trials had a crossing joint"
                << std::endl ;
   double err = 0 ;
   for (auto &t : b.st)
      stageExpect(b, t, D, odd, &err) ;
   if (err > 1e-6) {   // dropped classes: up to 1e-7
      std::cout << "checkBandMath w=" << w << " D=" << D
                << ": probability identities off by " << err << std::endl ;
      bad++ ;
   }
   return bad ;
}

double lowerBandMoves(Chain &chain, int w, ll D, int odd) {
   const BandTab &b = bandTab(chain, w) ;
   if (D == 0 && !odd)
      return expectedBandMoves(chain, w, D, odd) ;
   double Dd = (double)D, total = b.joints ;
   std::vector<double> binom(w + 1, 1) ;
   for (int k=1; k<=w; k++)
      binom[k] = binom[k-1] * (w - k + 1) / k ;
   for (auto &t : b.st) {
      // in[k]: the smallest interface into an opaque group of k rows
      // (from a joint or a group of any size); out: the smallest last
      // interface (to the joint, or joint to joint)
      std::vector<double> in(w + 1, 1e300) ;
      double out = t.JJ1 ;
      for (int f=0; f<2; f++) {
         for (int k=0; k<=w; k++)
            if (!t.trans[k]) {
               in[k] = std::min(in[k], t.IJ[f][k]) ;
               out = std::min(out, t.IE[f][k]) ;
            }
         for (int i=0; i<=w; i++)
            for (int j=0; i+j<=w; j++)
               for (int k=0; i+j+k<=w; k++)
                  if (!(j == 0 && k == 0) && !t.trans[i+j] && !t.trans[i+k])
                     in[i+k] = std::min(in[i+k], t.T[f][b.ti(i, j, k)]) ;
      }
      auto qwn = weightProbs(w, t.pn), qwf = weightProbs(w, t.pf) ;
      auto qwm = midWeights(w, t.pm, odd) ;
      double s = (double)(2 * D + (odd ? 1 : 0)) ;
      for (int k=0; k<=w; k++) {
         // P(a given group of k rows occurs)
         double pres = -std::expm1(Dd * (std::log1p(-qwn[k]) +
                                         std::log1p(-qwf[k])) +
                                   std::log1p(-qwm[k])) ;
         double cnt = binom[k] * pres ;
         s += cnt * (t.Ob[k] - 1) ;
         if (!t.trans[k])
            s += cnt * in[k] ;
      }
      // one interface into each opaque group that occurs, plus the last
      total += s + out ;
   }
   return total ;
}

// ------------------------------------------------ all patterns present
//
// The worst case: once a band has at least as many columns as row
// patterns (2D + [odd] >= 2^w), take every pattern as present.  The walk
// over the groups is then fixed (Gray order), and the split above gives
// its merged count exactly: joints, each group's block, the interfaces
// between consecutive opaque groups, the first and last interfaces, and
// one move per column beyond one per group.  checkAllPatterns confirms
// on the tables that leaving groups out never costs more.

namespace {
// Merged moves of one stage beyond its joints, one column per present
// group (present == nullptr: all), and the axes its first and last
// units start / end on.
double stageWalk(const BandTab &b, const StageTab &t,
                 const std::vector<char> *present, int &firstAx,
                 int &lastAx) {
   int w = b.w ;
   size_t G = (size_t)1 << w ;
   double total = 0 ;
   long prev = -1 ;
   bool between = false, any = false ;
   firstAx = lastAx = -1 ;
   for (size_t u=0; u<G; u++) {
      unsigned p = grayPattern((unsigned)u) ;
      if (present && !(*present)[p])
         continue ;
      int k = __builtin_popcount(p) ;
      total += t.Ob[k] ;
      if (!any)
         firstAx = t.trans[k] ? t.colAx : t.startAx[k] ;
      any = true ;
      if (t.trans[k]) {
         between = true ;
         continue ;
      }
      if (prev < 0)
         total += t.IJ[between][k] ;
      else {
         unsigned pg = (unsigned)prev ;
         total += t.T[between][b.ti(__builtin_popcount(pg & p),
                                    __builtin_popcount(pg & ~p),
                                    __builtin_popcount(p & ~pg))] ;
      }
      prev = (long)p ;
      between = false ;
   }
   if (prev >= 0) {
      total += t.IE[between][__builtin_popcount((unsigned)prev)] ;
      lastAx = between ? t.colAx
                       : t.endAx[__builtin_popcount((unsigned)prev)] ;
   } else if (any) {
      total += t.JJ1 ;
      lastAx = t.colAx ;
   }
   return total ;
}

// The same with every group present, from the cached walk counts.
// The walk counts with every group present when at most the empty
// pattern is transparent, without visiting the 2^w patterns: in the
// reflected Gray code G_w = 0 G_{w-1}, 1 rev(G_{w-1}) each step turns one
// bit on or off, so the steps are counted by (weight before, direction):
// those of G_{w-1}, the middle step (weight 1 -> 2), and each step of
// G_{w-1} reversed with a 1 in front (weight k -> k + d becomes
// k + d + 1 -> k + 1).  The empty pattern is first; the last pattern,
// 10...0, has weight 1.
const Walk &grayWalkCounts(const BandTab &b, bool trans0) {
   static std::map<std::pair<int, bool>, Walk> cache ;
   auto key = std::make_pair(b.w, trans0) ;
   auto it = cache.find(key) ;
   if (it != cache.end())
      return it->second ;
   Walk &wk = cache[key] ;
   int w = b.w ;
   // up[k] / dn[k]: steps from weight k turning a bit on / off
   std::vector<double> up(w + 2, 0), dn(w + 2, 0) ;
   up[0] = 1 ;   // G_1: 0 -> 1
   for (int m=2; m<=w; m++) {
      std::vector<double> u2 = up, d2 = dn ;
      u2[1] += 1 ;                               // the middle step
      for (int k=0; k<=m; k++) {
         if (up[k] != 0)                          // k -> k+1 reversed
            d2[k + 2] += up[k] ;                  // k+2 -> k+1
         if (k >= 1 && dn[k] != 0)                // k -> k-1 reversed
            u2[k] += dn[k] ;                      // k -> k+1
      }
      up.swap(u2) ;
      dn.swap(d2) ;
   }
   size_t TS = (size_t)(w + 1) * (w + 1) * (w + 1) ;
   wk.cnt[0].assign(TS, 0) ;
   wk.cnt[1].assign(TS, 0) ;
   for (int k=0; k<=w; k++) {
      double u = up[k] ;
      if (k == 0 && trans0)
         u -= 1 ;   // the step out of the transparent empty pattern
      if (u != 0 && k + 1 <= w)
         wk.cnt[0][b.ti(k, 0, 1)] += u ;
      if (k >= 1 && dn[k] != 0)
         wk.cnt[0][b.ti(k - 1, 1, 0)] += dn[k] ;
   }
   wk.firstK = trans0 ? (w >= 1 ? 1 : -1) : 0 ;
   wk.firstF = trans0 ? 1 : 0 ;
   wk.lastK = w >= 1 ? 1 : 0 ;
   wk.lastF = 0 ;
   if (trans0 && w == 0)
      wk.lastK = -1 ;
   return wk ;
}

double stageAll(const BandTab &b, const StageTab &t, int &firstAx,
                int &lastAx) {
   int w = b.w ;
   unsigned keep = (w >= 31) ? ~0u : ((1u << (w + 1)) - 1), trans = 0 ;
   for (int k=0; k<=w; k++)
      if (t.trans[k])
         trans |= 1u << k ;
   static const bool direct = getenv("REFSOLVE_WALKDIRECT") != nullptr ;
   const Walk &wk = (trans & ~1u) == 0 && !direct
                    ? grayWalkCounts(b, trans != 0)
                    : walkCounts(b, keep, trans) ;
   double total = 0, binom = 1 ;
   for (int k=0; k<=w; k++) {
      total += binom * t.Ob[k] ;
      binom = binom * (w - k) / (k + 1) ;
   }
   size_t TS = (size_t)(w + 1) * (w + 1) * (w + 1) ;
   for (int f=0; f<2; f++)
      for (size_t i=0; i<TS; i++)
         if (wk.cnt[f][i] != 0)
            total += wk.cnt[f][i] * t.T[f][i] ;
   // pattern 0 comes first in Gray order
   firstAx = t.trans[0] ? t.colAx : t.startAx[0] ;
   if (wk.firstK >= 0) {
      total += t.IJ[wk.firstF][wk.firstK] + t.IE[wk.lastF][wk.lastK] ;
      lastAx = wk.lastF ? t.colAx : t.endAx[wk.lastK] ;
   } else {
      total += t.JJ1 ;
      lastAx = t.colAx ;
   }
   return total ;
}
}

// The most a stage can cost (one column per present group, the column
// turns not counted) over every nonempty set of groups present, as a
// gain over all groups present.  The cost splits at the opaque groups
// present: the first interface, one interface between each consecutive
// pair (transparent groups between only choose which table applies, at
// no cost of their own, so the larger allowed one is taken), the last
// interface, and each opaque group's block less its column.  A dynamic
// program over the opaque groups in Gray order gives the maximum.  A
// jump from group i to j is never needed when its interface is at most
// what the walk through every group between costs (that walk is a
// valid set too), and that walk's cost grows with j when each group
// adds a nonnegative amount to it (checked), so the scan from i stops
// once that cost reaches the largest interface.
namespace {
double stageMaxGain(const BandTab &b, const StageTab &t) {
   int w = b.w ;
   size_t G = (size_t)1 << w ;
   std::vector<unsigned> op ;          // opaque patterns, Gray order
   std::vector<long> tcnt(1, 0) ;      // transparent groups before op[i]
   long tseen = 0 ;
   for (size_t u=0; u<G; u++) {
      unsigned p = grayPattern((unsigned)u) ;
      if (t.trans[__builtin_popcount(p)]) {
         tseen++ ;
         continue ;
      }
      op.push_back(p) ;
      tcnt.push_back(tseen) ;
   }
   // tcnt[i + 1] = transparent groups before op[i]; tseen = all of them
   size_t m = op.size() ;
   auto K = [&](size_t i) { return __builtin_popcount(op[i]) ; } ;
   auto ob = [&](size_t i) { return t.Ob[K(i)] - 1 ; } ;
   auto Tf = [&](size_t i, size_t j, int f) {
      unsigned a = op[i], c = op[j] ;
      return t.T[f][b.ti(__builtin_popcount(a & c), __builtin_popcount(a & ~c),
                         __builtin_popcount(c & ~a))] ;
   } ;
   // transparent between op[i] and op[j] (i < j)?
   auto tb = [&](size_t i, size_t j) { return tcnt[j + 1] > tcnt[i + 1] ; } ;
   auto Tbest = [&](size_t i, size_t j) {
      double v = Tf(i, j, 0) ;
      if (tb(i, j))
         v = std::max(v, Tf(i, j, 1)) ;
      return v ;
   } ;
   // all groups present
   if (m == 0)
      return 0 ;   // only transparent groups: one cost, no choice
   double full = t.IJ[tcnt[1] > 0][K(0)] + ob(0) ;
   std::vector<double> inc(m, 0) ;     // inc[j]: walk cost added by op[j]
   for (size_t j=1; j<m; j++) {
      inc[j] = Tf(j - 1, j, tb(j - 1, j)) + ob(j) ;
      full += inc[j] ;
   }
   bool tAfter = tseen > tcnt[m] ;
   full += t.IE[tAfter][K(m - 1)] ;
   // the largest interface of any kind (for stopping the scans)
   double Tmax = -1e300, IJmax = -1e300 ;
   for (int f=0; f<2; f++) {
      for (double v : t.T[f])
         Tmax = std::max(Tmax, v) ;
      for (int k=0; k<=w; k++)
         if (!t.trans[k])
            IJmax = std::max(IJmax, t.IJ[f][k]) ;
   }
   for (size_t j=1; j<m; j++)
      if (inc[j] < 0)
         error("! worst-case band bound: a group lowers the full walk "
               "(the scan cannot stop early)") ;
   // best[j]: the most a set whose last opaque group is op[j] costs, up
   // to and including op[j]'s block
   std::vector<double> best(m, -1e300) ;
   // jumps from the start: the walk through every earlier group costs
   // pre[j] = full cost up to op[j] with op[j]'s own block excluded
   {
      double walk = t.IJ[tcnt[1] > 0][K(0)] ;  // into op[0]
      for (size_t j=0; j<m; j++) {
         if (j > 0)
            walk += ob(j - 1) + Tf(j - 1, j, tb(j - 1, j)) ;
         double v = t.IJ[0][K(j)] ;
         if (tcnt[j + 1] > 0)
            v = std::max(v, t.IJ[1][K(j)]) ;
         best[j] = std::max(best[j], std::max(v, walk) + ob(j)) ;
         if (j > 0 && walk >= IJmax)
            break ;
      }
      // past the break the walk dominates: best[j] >= the walk itself,
      // which the jumps between groups below carry forward
   }
   for (size_t i=0; i<m; i++) {
      if (best[i] <= -1e299)
         continue ;
      double walk = 0 ;   // the walk from op[i] into op[j], blocks between
      for (size_t j=i+1; j<m; j++) {
         walk += (j > i + 1 ? ob(j - 1) : 0) + Tf(j - 1, j, tb(j - 1, j)) ;
         double v = std::max(Tbest(i, j), j == i + 1 ? -1e300 : walk) ;
         best[j] = std::max(best[j], best[i] + v + ob(j)) ;
         if (j > i + 1 && walk >= Tmax)
            break ;
      }
   }
   double most = -1e300 ;
   for (size_t j=0; j<m; j++) {
      double v = t.IE[0][K(j)] ;
      if (tseen > tcnt[j + 1])
         v = std::max(v, t.IE[1][K(j)]) ;
      most = std::max(most, best[j] + v) ;
   }
   if (tseen > 0)
      most = std::max(most, t.JJ1) ;   // only transparent groups present
   if (most < full - 1e-9)
      error("! worst-case band bound: the maximum is below the full walk") ;
   return most - full ;
}

// Per stage gains for (chain, w), cached.
const std::vector<double> &stageGains(Chain &chain, int w) {
   static std::map<std::pair<Chain *, int>, std::vector<double>> cache ;
   auto key = std::make_pair(&chain, w) ;
   auto it = cache.find(key) ;
   if (it != cache.end())
      return it->second ;
   const BandTab &b = bandTab(chain, w) ;
   std::vector<double> g ;
   for (auto &t : b.st)
      g.push_back(stageMaxGain(b, t)) ;
   return cache[key] = g ;
}
}

namespace {
// An upper bound on stageMaxGain without visiting the 2^w groups (wide
// bands).  The gain of a set of groups is a sum over its gaps (from one
// present opaque group to the next, and from the start / to the end),
// each gap's gain G(i, j) = its interface - the full walk from op[i] to
// op[j]; gaps start at distinct groups, so the gain is at most
//     sum over i of max(0, max_j G(i, j))  (+ start and end terms).
// G(i, j) <= 0 once the walk reaches the largest interface (the walk
// only grows), so only j within a short window of i matter, and there
// the patterns differ from op[i] only in its low B bits and at most one
// higher bit (the step carrying into bit B).  So G depends only on the
// low B bits of the pattern, the weight of the rest, and the value of
// that one higher bit (both values are tried: a bound).  Counting the
// patterns by low bits and weight gives the sum.  Start and end
// windows are walked explicitly.  Needs only the empty pattern
// transparent (else -1).
std::map<unsigned, double> *gainDebug = nullptr ;
double stageGainBound(const BandTab &b, const StageTab &t) {
   int w = b.w ;
   for (int k=1; k<=w; k++)
      if (t.trans[k])
         return -1 ;
   const int B = std::min(w, 7) ;
   const unsigned LM = (1u << B) - 1 ;
   double Tmax = -1e300, IJmax = -1e300, IEmax = -1e300 ;
   for (double v : t.T[0])
      Tmax = std::max(Tmax, v) ;
   for (int f=0; f<2; f++)
      for (int k=0; k<=w; k++)
         if (!t.trans[k]) {
            IJmax = std::max(IJmax, t.IJ[f][k]) ;
            IEmax = std::max(IEmax, t.IE[f][k]) ;
         }
   auto ob = [&](int k) { return t.Ob[k] - 1 ; } ;
   auto T0 = [&](int both, int gOnly, int hOnly) {
      return t.T[0][b.ti(both, gOnly, hOnly)] ;
   } ;
   // every Gray step (one row turned on or off, then the block) adds a
   // nonnegative amount to the walk, so a window can stop at Tmax
   for (int k=0; k<=w; k++) {
      if (k + 1 <= w && T0(k, 0, 1) + ob(k + 1) < 0)
         error("! worst-case class bound: a step lowers the walk") ;
      if (k >= 1 && T0(k - 1, 1, 0) + ob(k - 1) < 0)
         error("! worst-case class bound: a step lowers the walk") ;
   }
   // a pattern in a window: low B bits, the one higher bit X, and the
   // weight of the other higher bits (the same throughout a window)
   struct P { unsigned lo ; int x ; } ;
   int other = 0 ;   // the higher bits other than X set (in every pattern of a window)
   auto rel = [&](const P &g, const P &h, int &both, int &go, int &ho) {
      both = __builtin_popcount(g.lo & h.lo) + (g.x & h.x) + other ;
      go = __builtin_popcount(g.lo & ~h.lo) + (g.x & !h.x) ;
      ho = __builtin_popcount(h.lo & ~g.lo) + (h.x & !g.x) ;
   } ;
   double total = 0 ;
   std::vector<double> binom(w - B + 2, 0) ;
   binom[0] = 1 ;
   for (int i=1; i<=w-B; i++)
      for (int j=i; j>=1; j--)
         binom[j] += binom[j-1] ;
   for (unsigned plo=0; plo<=LM; plo++)
      for (int hw=0; hw<=w-B; hw++) {
         double best = 0 ;
         for (int v=0; v<2; v++) {
            // X is one of the higher bits: v = 1 needs hw >= 1, and it
            // is counted in hw; v = 0 needs a zero higher bit
            // (w == B: no higher bits, X absent; v = 0 only)
            if (w == B ? v == 1
                       : (v == 1 && hw < 1) || (v == 0 && hw > w - B - 1))
               continue ;
            other = hw - v ;
            // Gray rank of the low part: u's low B bits and its bit B
            // (= the parity of the higher pattern bits)
            unsigned uB = (unsigned)(hw & 1) ;
            unsigned u = uB << B, carry = uB ;
            for (int j=B-1; j>=0; j--) {
               unsigned bit = ((plo >> j) & 1) ^ carry ;
               u |= bit << j ;
               carry = bit ;
            }
            std::vector<P> win(1, P{plo, v}) ;
            bool flipped = false ;
            unsigned uu = u ;
            double walk = 0 ;
            for (int s=1; ; s++) {
               uu++ ;
               P nx = win.back() ;
               if ((uu & LM) == 0) {     // the carry: the higher bit X
                  if (w == B)
                     break ;              // past the end of the code
                  if (flipped)
                     error("! worst-case class bound: window too long") ;
                  flipped = true ;
                  nx.x ^= 1 ;
               } else
                  nx.lo ^= 1u << __builtin_ctz(uu & LM) ;
               win.push_back(nx) ;
               size_t j = win.size() - 1 ;
               auto K = [&](const P &p) {
                  return __builtin_popcount(p.lo) + p.x + other ;
               } ;
               int bo, go, ho ;
               rel(win[j-1], win[j], bo, go, ho) ;
               double step = T0(bo, go, ho) ;
               if (j >= 2)
                  walk += ob(K(win[j-1])) ;
               walk += step ;
               if (j >= 2) {
                  rel(win[0], win[j], bo, go, ho) ;
                  best = std::max(best, T0(bo, go, ho) - walk) ;
                  if (walk >= Tmax)
                     break ;
               }
               if (s > (int)LM)
                  error("! worst-case class bound: window too long") ;
            }
         }
         total += binom[hw] * best ;
         if (gainDebug)
            (*gainDebug)[(plo << 8) | hw] = best ;
      }
   // start and end windows, explicitly (patterns of the first and last
   // positions): the start / end interface against the full walk
   size_t G = (size_t)1 << w ;
   auto K = [&](unsigned p) { return __builtin_popcount(p) ; } ;
   {
      bool tr0 = t.trans[0] ;
      size_t u0 = tr0 ? 1 : 0 ;               // first opaque position
      unsigned p0 = grayPattern((unsigned)u0) ;
      double walk = t.IJ[tr0][K(p0)] ;        // into op[0]
      double best = 0 ;
      unsigned prev = p0 ;
      for (size_t u=u0+1; u<G; u++) {
         unsigned p = grayPattern((unsigned)u) ;
         walk += ob(K(prev)) + T0(K(prev & p), K(prev & ~p), K(p & ~prev)) ;
         double v = t.IJ[0][K(p)] ;
         if (tr0)
            v = std::max(v, t.IJ[1][K(p)]) ;
         best = std::max(best, v - walk) ;
         prev = p ;
         if (walk >= IJmax)
            break ;
      }
      total += best ;
   }
   {
      // from op[i] straight to the end, against the walk to the end
      double best = 0, walk = t.IE[0][K(grayPattern((unsigned)(G - 1)))] ;
      unsigned next = grayPattern((unsigned)(G - 1)) ;
      for (size_t u=G-1; u>=1; u--) {
         unsigned p = grayPattern((unsigned)(u - 1)) ;
         if (t.trans[K(p)])
            break ;
         walk += ob(K(next)) + T0(K(p & next), K(p & ~next), K(next & ~p)) ;
         best = std::max(best, t.IE[0][K(p)] - walk) ;
         next = p ;
         if (walk >= IEmax)
            break ;
      }
      total += best ;
   }
   return total ;
}

// The same bound by visiting every group (for checking the classes).
double stageGainBoundDirect(const BandTab &b, const StageTab &t) {
   int w = b.w ;
   size_t G = (size_t)1 << w ;
   double Tmax = -1e300 ;
   for (double v : t.T[0])
      Tmax = std::max(Tmax, v) ;
   auto ob = [&](int k) { return t.Ob[k] - 1 ; } ;
   auto K = [&](unsigned p) { return __builtin_popcount(p) ; } ;
   auto T0 = [&](unsigned a, unsigned c) {
      return t.T[0][b.ti(K(a & c), K(a & ~c), K(c & ~a))] ;
   } ;
   double total = 0 ;
   for (size_t i=(t.trans[0] ? 1 : 0); i<G; i++) {
      unsigned pi = grayPattern((unsigned)i), prev = pi ;
      double walk = 0, best = 0 ;
      for (size_t j=i+1; j<G; j++) {
         unsigned p = grayPattern((unsigned)j) ;
         if (j >= i + 2)
            walk += ob(K(prev)) ;
         walk += T0(prev, p) ;
         if (j >= i + 2) {
            best = std::max(best, T0(pi, p) - walk) ;
            if (walk >= Tmax)
               break ;
         }
         prev = p ;
      }
      total += best ;
      if (gainDebug) {
         unsigned key = ((pi & 127) << 8) | K(pi >> 7) ;
         auto it = gainDebug->find(key) ;
         if (it == gainDebug->end() || it->second < best - 1e-9)
            fprintf(stderr, "group %zu pattern %x: %.1f, class %.1f\n", i, pi, best,
                    it == gainDebug->end() ? -1.0 : it->second) ;
      }
   }
   return total ;
}

const std::vector<double> &stageGainBounds(Chain &chain, int w) {
   static std::map<std::pair<Chain *, int>, std::vector<double>> cache ;
   auto key = std::make_pair(&chain, w) ;
   auto it = cache.find(key) ;
   if (it != cache.end())
      return it->second ;
   const BandTab &b = bandTab(chain, w) ;
   std::vector<double> g ;
   for (auto &t : b.st)
      g.push_back(stageGainBound(b, t)) ;
   return cache[key] = g ;
}
}

double worstAllBandMoves(Chain &chain, int w, ll D, int odd) {
   if (w > 30)
      return -1 ;
   double ap = allPatternsBandMoves(chain, w, D, odd) ;
   if (ap < 0)
      return -1 ;
   // exact maximum up to w = 22 (2^w a stage), the class bound above
   if (w <= 22) {
      for (double g : stageGains(chain, w))
         ap += g ;
   } else
      for (double g : stageGainBounds(chain, w)) {
         if (g < 0)
            return -1 ;
         ap += g ;
      }
   return ap ;
}

void compareGainBounds(Chain &chain, int w, double &exact, double &bound) {
   exact = bound = 0 ;
   const auto &e = stageGains(chain, w), &c = stageGainBounds(chain, w) ;
   const BandTab &b = bandTab(chain, w) ;
   for (size_t s=0; s<e.size(); s++) {
      exact += e[s] ;
      bound += c[s] ;
      if (c[s] < e[s] - 1e-9) {
         std::map<unsigned, double> dbg ;
         gainDebug = &dbg ;
         stageGainBound(b, b.st[s]) ;
         fprintf(stderr, "stage %zu: exact %.1f class %.1f middle gaps by groups %.1f\n",
                 s, e[s], c[s], stageGainBoundDirect(b, b.st[s])) ;
         gainDebug = nullptr ;
         error("! class bound below the exact maximum") ;
      }
   }
}

double allPatternsBandMoves(Chain &chain, int w, ll D, int odd) {
   double cols = 2.0 * (double)D + (odd ? 1 : 0) ;
   if (w > 30 || cols < std::ldexp(1.0, w))
      return -1 ;
   const BandTab &b = bandTab(chain, w) ;
   size_t L = b.st.size() ;
   double total = b.joints ;
   std::vector<int> fa(L), la(L) ;
   for (size_t s=0; s<L; s++)
      total += stageAll(b, b.st[s], fa[s], la[s]) +
               (cols - std::ldexp(1.0, w)) ;
   // runs merging across a joint that is a single run (left out of the
   // split): at most 2 a layer on its axis, as in expectedBandMoves
   for (size_t s=1; s<L; s++) {
      int ax = b.jointAx[s] ;
      if (ax >= 0 && la[s-1] == ax && fa[s] == ax)
         total += 2.0 * (cols + w + 2) ;
   }
   return total ;
}

void bandJointInfo(Chain &chain, int w) {
   const BandTab &b = bandTab(chain, w) ;
   size_t L = b.st.size() ;
   int nj = 0 ;
   for (size_t s=1; s<L; s++)
      if (b.jointAx[s] >= 0) {
         nj++ ;
         auto &t0 = b.st[s-1], &t1 = b.st[s] ;
         printf("  joint %zu axis %d; stage %zu col axis %d trans", s,
                b.jointAx[s], s - 1, t0.colAx) ;
         for (int k=0; k<=w; k++) printf("%d", (int)t0.trans[k]) ;
         printf(" endAx") ;
         for (int k=0; k<=w; k++) printf(" %d", t0.endAx[k]) ;
         printf("; stage %zu col axis %d startAx", s, t1.colAx) ;
         for (int k=0; k<=w; k++) printf(" %d", t1.startAx[k]) ;
         printf("\n") ;
      }
   int ts = 0 ;
   for (auto &t : b.st)
      for (int k=0; k<=w; k++) ts += t.trans[k] ;
   printf("w %d: %d single-run joints, %d transparent (stage, size) classes\n", w, nj, ts) ;
}

int checkAllPatterns(Chain &chain, int w, int trials, double *worstGain) {
   // Per stage: the cached Gray walk agrees with the direct one, and no
   // set of groups (all sets for w <= 4, else every prefix of `trials`
   // random removal orders) gains more over all groups present than the
   // dynamic program's maximum for that stage.
   const BandTab &b = bandTab(chain, w) ;
   const std::vector<double> &dp = stageGains(chain, w) ;
   size_t G = (size_t)1 << w ;
   std::mt19937_64 rr(4242 + w) ;
   int bad = 0 ;
   double gainMax = -1e300 ;
   for (size_t s=0; s<b.st.size(); s++) {
      auto &t = b.st[s] ;
      int fa, la, fa2, la2 ;
      double full = stageWalk(b, t, nullptr, fa, la) ;
      double full2 = stageAll(b, t, fa2, la2) ;
      if (std::fabs(full - full2) > 1e-6 || fa != fa2 || la != la2)
         bad++ ;
      auto cost = [&](const std::vector<char> &pr) {
         size_t n = 0 ;
         for (char c : pr)
            n += c ;
         return stageWalk(b, t, &pr, fa, la) + (double)(G - n) ;
      } ;
      double stageMax = 0 ;
      std::vector<char> pr(G) ;
      if (w <= 4) {
         for (size_t m=1; m<((size_t)1 << G); m++) {
            for (size_t g=0; g<G; g++)
               pr[g] = (char)(m >> g & 1) ;
            stageMax = std::max(stageMax, cost(pr) - full) ;
         }
      } else
         for (int tr=0; tr<trials; tr++) {
            std::fill(pr.begin(), pr.end(), 1) ;
            std::vector<size_t> ord(G) ;
            for (size_t g=0; g<G; g++)
               ord[g] = g ;
            std::shuffle(ord.begin(), ord.end(), rr) ;
            for (size_t i=0; i+1<G; i++) {
               pr[ord[i]] = 0 ;
               stageMax = std::max(stageMax, cost(pr) - full) ;
            }
         }
      if (stageMax > dp[s] + 1e-9)
         bad++ ;
      if (w <= 4 && std::fabs(stageMax - dp[s]) > 1e-9)
         bad++ ;   // exhaustive: the maximum must be met exactly
      gainMax = std::max(gainMax, stageMax) ;
   }
   if (worstGain)
      *worstGain = gainMax ;
   return bad ;
}

// ------------------------------------------------ the planner's table

// Grid: exact for D <= GRID0; above, D_j = round(GRID0 2^(j / 8)),
// j >= 0, with a cubic through four grid points in log D (the
// overhead, moves - 2 D L, is smooth there; tested error well under a
// move).  Values are computed when first needed and kept for the run.
namespace {
const ll GRID0 = 64 ;
const int GSTEPS = 8 ;    // grid points per octave

ll gridD(int j) {
   return (ll)std::llround((double)GRID0 * std::exp2((double)j / GSTEPS)) ;
}

double ovhAt(Chain &chain, int w, ll D, int odd) {
   // grid values, kept in memory for the run (no disk cache: computing
   // them takes seconds even at n = 2^30)
   static std::map<std::tuple<Chain *, int, int, ll>, double> memo ;
   auto key = std::make_tuple(&chain, (int)odd, w, D) ;
   auto it = memo.find(key) ;
   if (it != memo.end())
      return it->second ;
   double x = expectedBandMoves(chain, w, D, odd) -
              2.0 * (double)D * (double)chain.totalStages() ;
   if (!std::isfinite(x))
      error(("! band overhead not finite: " + chain.name + " w " +
            std::to_string(w) + " D " + std::to_string(D) + " odd " +
            std::to_string(odd)).c_str()) ;
   memo[key] = x ;
   return x ;
}
}

double plannedBandMoves(Chain &chain, int w, ll D, int odd) {
   double cols = 2.0 * (double)D * (double)chain.totalStages() ;
   if (D <= GRID0)
      return ovhAt(chain, w, D, odd) + cols ;
   // fast path: the four grid values for this (w, odd, j0) in memory
   static std::map<std::tuple<Chain *, int, int, int>,
                   std::array<double, 8>> memo ;
   double t = std::log2((double)D / GRID0) * GSTEPS ;
   int j0 = std::max(1, (int)std::floor(t)) ;
   auto key = std::make_tuple(&chain, w, odd, j0) ;
   auto it = memo.find(key) ;
   if (it == memo.end()) {
      std::array<double, 8> a ;
      for (int i=0; i<4; i++) {
         ll Dg = gridD(j0 - 1 + i) ;
         a[i] = std::log((double)Dg) ;
         a[4 + i] = ovhAt(chain, w, Dg, odd) ;
      }
      it = memo.emplace(key, a).first ;
   }
   const auto &a = it->second ;
   double x = std::log((double)D), y = 0 ;
   for (int i=0; i<4; i++) {
      double p = a[4 + i] ;
      for (int k=0; k<4; k++)
         if (k != i)
            p *= (x - a[k]) / (a[i] - a[k]) ;
      y += p ;
   }
   return y + cols ;
}

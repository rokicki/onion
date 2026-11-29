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

// The planner's cached tables also depend on how groups are walked.
static unsigned long long tableHash(Chain &chain) {
   return chainHash(chain) ^ (stageToggle ? 0x746f67676c65ULL : 0) ;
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
   double dropped = 0 ;
   for (auto &e : expect) {
      if (dropped + e.first > 1e-7)
         break ;
      dropped += e.first ;
      keep &= ~(1u << e.second) ;
      qwn[e.second] = qwf[e.second] = qwm[e.second] = 0 ;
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
   double total = (double)(2 * D + (odd ? 1 : 0)) ;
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
      double P0 = u > firstSure ? 0 : one(u, Sn[u], Sf[u], Sm[u]) ;
      double Pa = u > firstSureO ? 0
                : one(u, Sn[u] + PTn[u], Sf[u] + PTf[u], Sm[u] + PTm[u]) ;
      sumFirst += Pa ;
      total += P0 * t.IJ[0][pc[u]] + (Pa - P0) * t.IJ[1][pc[u]] ;
      sP[t.startAx[pc[u]]] += P0 ;
      viaT0 += Pa - P0 ;
      // u last opaque: (u, G) absent, or its opaque part
      double L0 = anySure && u < lastSure ? 0
                : one(u, Pn[u+1], Pf[u+1], Pm[u+1]) ;
      double La = anySureO && u < lastSureO ? 0
                : one(u, Pn[u+1] + STn[u+1], Pf[u+1] + STf[u+1],
                      Pm[u+1] + STm[u+1]) ;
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
            double cn = Pn[u+1] + Sn[h], cf = Pf[u+1] + Sf[h] ;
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
         double cn = Pn[u+1] + Sn[h], cf = Pf[u+1] + Sf[h] ;
         double cm = Pm[u+1] + Sm[h] ;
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

// ------------------------------------------------ the planner's table

// Grid: exact for D <= GRID0; above, D_j = round(GRID0 2^(j / 8)),
// j >= 0, with a cubic through four grid points in log D (the
// overhead, moves - 2 D L, is smooth there; tested error well under a
// move).  Values are cached in <chain file>.ovh ("odd w D value"
// lines after the chain hash), appended as they are computed.
namespace {
const ll GRID0 = 64 ;
const int GSTEPS = 8 ;    // grid points per octave

ll gridD(int j) {
   return (ll)std::llround((double)GRID0 * std::exp2((double)j / GSTEPS)) ;
}

struct OvhCache {
   std::map<std::tuple<int, int, ll>, double> v ;   // (odd, w, D)
   std::ofstream out ;
} ;

OvhCache &ovhCache(Chain &chain) {
   static std::map<Chain *, OvhCache> caches ;
   auto it = caches.find(&chain) ;
   if (it != caches.end())
      return it->second ;
   OvhCache &c = caches[&chain] ;
   unsigned long long h = tableHash(chain) ;
   std::string file = chain.name + (stageToggle ? ".ovh" : ".ovh0") ;
   bool ok = false ;
   {
      std::ifstream in(file) ;
      unsigned long long h2 = 0 ;
      ok = (bool)(in >> std::hex >> h2 >> std::dec) && h2 == h ;
      // line by line; a malformed or non-finite line is fatal (fix or
      // delete the file), naming the file and the line
      std::string line ;
      std::getline(in, line) ;
      int lineno = 1 ;
      while (ok && std::getline(in, line)) {
         lineno++ ;
         if (line.empty())
            continue ;
         int o, w, used = 0 ;
         long long D ;
         char xs[64] ;
         double x = NAN ;
         if (sscanf(line.c_str(), "%d %d %lld %63s %n", &o, &w, &D, xs,
                    &used) == 4 && used == (int)line.size())
            x = strtod(xs, nullptr) ;
         if (!std::isfinite(x)) {
            fprintf(stderr, "%s:%d: bad cache line \"%s\"\n", file.c_str(),
                    lineno, line.c_str()) ;
            error("! bad band-overhead cache file (fix or delete it)") ;
         }
         c.v[std::make_tuple(o, w, (ll)D)] = x ;
      }
   }
   if (ok)
      c.out.open(file, std::ios::app) ;
   else {
      c.v.clear() ;
      c.out.open(file) ;
      if (c.out)
         c.out << std::hex << h << std::dec << "\n" ;
   }
   c.out.precision(17) ;
   return c ;
}

double ovhAt(Chain &chain, int w, ll D, int odd) {
   OvhCache &c = ovhCache(chain) ;
   auto key = std::make_tuple((int)odd, w, D) ;
   auto it = c.v.find(key) ;
   if (it != c.v.end())
      return it->second ;
   // REFSOLVE_OVH_LIST=1: list the uncomputed grid points (for
   // computing them elsewhere, in parallel) instead of computing them
   static const bool listOnly = getenv("REFSOLVE_OVH_LIST") != nullptr ;
   if (listOnly) {
      static std::set<std::tuple<std::string, int, int, ll>> seen ;
      if (seen.insert({chain.name, (int)odd, w, D}).second)
         printf("OVH %s %d %d %lld\n", chain.name.c_str(), (int)odd, w,
                (long long)D) ;
      return 0 ;
   }
   double x = expectedBandMoves(chain, w, D, odd) -
              2.0 * (double)D * (double)chain.totalStages() ;
   if (!std::isfinite(x))
      error(("! band overhead not finite: " + chain.name + " w " +
            std::to_string(w) + " D " + std::to_string(D) + " odd " +
            std::to_string(odd)).c_str()) ;
   c.v[key] = x ;
   if (c.out)
      c.out << (int)odd << " " << w << " " << D << " " << x << std::endl ;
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

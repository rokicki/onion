#include <cstdlib>
#include <memory>
#include "estimate.h"
#include <random>
#include <cmath>
#include <map>
#include <tuple>
#include "bandmath.h"
#include "solve.h"
#include "wings.h"

namespace {

// Per-stage bit probabilities (exact; see bandmath.h).
struct BitModel {
   const std::vector<std::vector<std::array<double,3>>> &p ;
} ;

BitModel bitModel(Chain &chain) { return {bitProbs(chain)} ; }

// Choose, for one side of one stage, which row patterns occur among
// its D columns.
std::vector<int> drawPatterns(int w, ll D, double p, bool worst,
                              int avoidFrom) {
   std::vector<int> r ;
   int np = 1 << w ;
   if (worst) {
      // as many distinct patterns as there are columns, heaviest first,
      // starting at a different place for each side
      std::vector<int> order ;
      for (int k=w; k>=0; k--)
         for (int P=0; P<np; P++)
            if (__builtin_popcount(P) == k)
               order.push_back(P) ;
      ll take = std::min<ll>(D, np) ;
      for (ll i=0; i<take; i++)
         r.push_back(order[(size_t)((i + avoidFrom) % np)]) ;
      return r ;
   }
   std::uniform_real_distribution<double> U(0, 1) ;
   for (int P=0; P<np; P++) {
      int k = __builtin_popcount(P) ;
      double pp = pow(p, k) * pow(1 - p, w - k) ;
      double occ = -std::expm1((double)D * std::log1p(-pp)) ;
      if (pp >= 1)
         occ = 1 ;
      if (U(rng) < occ)
         r.push_back(P) ;
   }
   if (r.empty())   // at least one column exists
      r.push_back(0) ;
   return r ;
}

// One simulated pass of a band; returns merged moves.
double simulateBand(Chain &chain, int w, ll D, bool odd, bool worst,
                    bool exact) {
   const BitModel &bm = bitModel(chain) ;
   // Virtual cube: rows at depths 2..w+1, then representative columns.
   int maxcols = exact ? (int)D : 2 << w ;
   int nv = 2 * (w + 4 + maxcols) + (odd ? 1 : 0) ;
   int mid = odd ? (nv + 1) / 2 : 0 ;
   MergeCounter mc(nv) ;
   TurnFn turn = [&](int f, int k, int q) {
      mc.add(mv{k, (short)f, (short)q}) ;
   } ;
   std::vector<int> rows ;
   for (int i=0; i<w; i++)
      rows.push_back(2 + i) ;
   double extra = 0 ;
   Frame R = idFrame() ;
   xorbit ref ;
   oclear(ref) ;
   std::vector<Hook> hooks ;
   if (exact)
      for (int ri=0; ri<w; ri++)
         for (int ci=0; ci<(int)D; ci++)
            for (int role=0; role<2; role++) {
               xorbit x ;
               scramble(x) ;
               hooks.push_back({ri, ci, role, x}) ;
            }
   for (int ph=0; ph<(int)chain.phases.size(); ph++) {
      auto sds = chain.phaseData(ph, R) ;
      std::vector<uint64_t> bits ;
      P24 rho = rotationOf(R), rhoi = pinv(rho) ;
      if (exact) {
         auto sdI = chain.phaseData(ph, idFrame()) ;
         xorbit refI = papply(rhoi, ref) ;
         const Planner *pl[2] = {&chain.planner(ph, refI, 0),
                                 &chain.planner(ph, refI, 1)} ;
         for (auto &k : hooks)
            k.x = papply(rhoi, k.x) ;
         planPhase(hooks, w, (int)D, sdI, pl, false, bits) ;
         for (auto &k : hooks)
            k.x = papply(rho, k.x) ;
      }
      for (size_t s=0; s<sds.size(); s++) {
         std::vector<int> deep, nearp, farp ;
         if (exact) {
            nearp.assign(D, 0) ;
            farp.assign(D, 0) ;
            for (size_t h=0; h<hooks.size(); h++)
               if (bits[h] >> s & 1) {
                  const Hook &k = hooks[h] ;
                  auto &v = sds[s]->side[k.role] == 0 ? nearp : farp ;
                  v[k.ci] |= 1 << k.ri ;
               }
         } else {
            int rn = sds[s]->side[0] == 0 ? 0 : 1 ;
            double pn = bm.p[ph][s][rn], pf = bm.p[ph][s][1 - rn] ;
            nearp = drawPatterns(w, D, pn, worst, 0) ;
            farp = drawPatterns(w, D, pf, worst, 1 << (w - 1)) ;
            // pair the two sides into columns, padding the shorter side
            // with a pattern it already has
            size_t nc = std::max(nearp.size(), farp.size()) ;
            while (nearp.size() < nc)
               nearp.push_back(nearp[0]) ;
            while (farp.size() < nc)
               farp.push_back(farp[0]) ;
            extra += 2.0 * ((double)D - (double)nc) ;
         }
         for (size_t i=0; i<nearp.size(); i++)
            deep.push_back(w + 2 + (int)i) ;
         execStage(turn, chain.phases[ph].net[s], sds[s]->R, rows, deep,
                   nearp, farp, mid, sds[s]->fx) ;
      }
      ref = chain.refAfter(ph, R, ref) ;
      R = sds.back()->after ;
   }
   return (double)mc.count() + extra ;
}


// ------------------------------------------------------- band costs

const int SIMW = 12 ;      // widths up to this are simulated
const ll EXACT = 256 ;     // up to this many deep layers: real hooks
const ll SMALLD = 16 ;     // DP: all widths tried up to this D

// Cache key for D: exact below EXACT, 5% geometric buckets above.
ll dkey(ll D) {
   return D <= EXACT ? D
        : EXACT + 1 + (ll)std::floor(std::log((double)D / EXACT) /
                                     std::log(1.05)) ;
}

// Simulated overhead of a band (its cost minus the 2 D L column
// turns), cached by width and D bucket.
double simOverhead(Chain &chain, int w, ll D, bool odd, bool worst) {
   static std::map<std::tuple<Chain *, int, ll, bool, bool>, double> cache ;
   bool exact = !worst && D <= EXACT ;
   double L = (double)chain.totalStages() ;
   auto k = std::make_tuple(&chain, w, dkey(D), odd, worst) ;
   auto it = cache.find(k) ;
   if (it == cache.end()) {
      int reps = worst ? 1 : exact ? std::max<int>(2, (int)(512 / D)) : 4 ;
      double s = 0 ;
      for (int i=0; i<reps; i++)
         s += simulateBand(chain, w, D, odd, worst, exact) ;
      it = cache.emplace(k, s / reps - 2.0 * (double)D * L).first ;
   }
   return it->second ;
}

// Model features of a band: E0 = expected number of row-pattern groups
// summed over all stages, E1 = the same weighted by pattern weight
// (rows turned by the setup).  A group occurs when some column on
// either side has its pattern.
void features(Chain &chain, int w, ll D, bool worst, double &E0,
              double &E1) {
   const BitModel &bm = bitModel(chain) ;
   E0 = E1 = 0 ;
   std::vector<double> binom(w + 1, 1) ;
   for (int k=1; k<=w; k++)
      binom[k] = binom[k-1] * (w - k + 1) / k ;
   if (worst) {
      // as many groups as columns allow, heaviest patterns first
      double G = std::min(std::ldexp(1.0, w), 2.0 * (double)D), e0 = 0,
             e1 = 0 ;
      for (int k=w; k>=0 && G>0; k--) {
         double take = std::min(binom[k], G) ;
         e0 += take ;
         e1 += take * k ;
         G -= take ;
      }
      double L = (double)chain.totalStages() ;
      E0 = e0 * L ;
      E1 = e1 * L ;
      return ;
   }
   for (auto &ph : bm.p)
      for (auto &pr : ph)
         for (int k=0; k<=w; k++) {
            double lo = 0 ;
            for (int r=0; r<2; r++) {
               double p = std::min(std::max(pr[r], 1e-12), 1 - 1e-12) ;
               double pi = std::exp(k * std::log(p) +
                                    (w - k) * std::log1p(-p)) ;
               lo += (double)D * std::log1p(-pi) ;
            }
            double occ = -std::expm1(lo) ;
            E0 += binom[k] * occ ;
            E1 += binom[k] * occ * k ;
         }
}

// Overhead model, fitted by least squares (relative error) to
// simulations with w <= SIMW:  c0 L + c1 w L + c2 E0 + c3 E1.
struct Model { double c[4] = {0, 0, 0, 0} ; double maxerr = 0 ; } ;

void featureRow(Chain &chain, int w, ll D, bool worst, double x[4]) {
   double E0, E1, L = (double)chain.totalStages() ;
   features(chain, w, D, worst, E0, E1) ;
   x[0] = L ;
   x[1] = w * L ;
   x[2] = E0 ;
   x[3] = E1 ;
}

const Model &model(Chain &chain, bool odd, bool worst) {
   static std::map<std::tuple<Chain *, bool, bool>, Model> cache ;
   auto key = std::make_tuple(&chain, odd, worst) ;
   auto it = cache.find(key) ;
   if (it != cache.end())
      return it->second ;
   Model &m = cache[key] ;
   double A[4][5] = {} ;
   std::vector<std::pair<std::array<double,4>, double>> pts ;
   for (int w=8; w<=SIMW; w++)
      for (ll D=EXACT+44; D<=1000000; D*=3) {
         double y = simOverhead(chain, w, D, odd, worst) ;
         std::array<double,4> x ;
         featureRow(chain, w, D, worst, x.data()) ;
         pts.push_back({x, y}) ;
         double wt = 1 / (y * y) ;
         for (int i=0; i<4; i++) {
            for (int j=0; j<4; j++)
               A[i][j] += wt * x[i] * x[j] ;
            A[i][4] += wt * x[i] * y ;
         }
      }
   // Gaussian elimination with partial pivoting
   for (int i=0; i<4; i++) {
      int piv = i ;
      for (int r=i+1; r<4; r++)
         if (std::fabs(A[r][i]) > std::fabs(A[piv][i]))
            piv = r ;
      for (int j=0; j<5; j++)
         std::swap(A[i][j], A[piv][j]) ;
      for (int r=0; r<4; r++)
         if (r != i && A[i][i] != 0) {
            double f = A[r][i] / A[i][i] ;
            for (int j=i; j<5; j++)
               A[r][j] -= f * A[i][j] ;
         }
   }
   for (int i=0; i<4; i++)
      m.c[i] = A[i][i] != 0 ? A[i][4] / A[i][i] : 0 ;
   for (auto &p : pts) {
      double f = 0 ;
      for (int i=0; i<4; i++)
         f += m.c[i] * p.first[i] ;
      m.maxerr = std::max(m.maxerr, std::fabs(f / p.second - 1)) ;
   }
   return m ;
}

double modelOverhead(Chain &chain, int w, ll D, bool odd, bool worst) {
   const Model &m = model(chain, odd, worst) ;
   double x[4], f = 0 ;
   featureRow(chain, w, D, worst, x) ;
   for (int i=0; i<4; i++)
      f += m.c[i] * x[i] ;
   return f ;
}

}


// ------------------------------------------------ proven worst case
//
// Bands with at least as many columns as row patterns (2D + [odd] >=
// 2^w, nearly all of them at large n): the merged count of the stage
// walk itself, exact for every set of groups present (bandmath.h,
// worstAllBandMoves), maximized over those sets.  Narrower bands:
//
// Merged counts never exceed raw counts (each move changes the merged
// count by at most +1), so the worst case is bounded by raw counts.
// The raw count of a stage is exact given which row-pattern groups
// occur:
//   fixed(w) + 2D + [odd] + sum over groups p of block(weight of p)
// where fixed(w) = C word and its inverse (depth-2 tokens turn all w
// rows) + the inner fixes + pre + 2w row turns + post, and block(k) =
// 2 (a1 + a2 k) + |pre| + |post| (the setup A is skipped for pattern 0
// when it has no outer turns).  Pre and post turn only depth-1 layers.
// At most min(2^w, 2D + [odd]) groups occur, so the bound takes the
// costliest that many blocks.  The fixes depend on the frame; the
// largest over all 24 frames is used.

namespace {
struct StageCounts {
   int c1, c2, a1, a2, pp, fixes ;
   bool A0 ;
} ;

std::vector<Frame> allFrames() {
   std::vector<Frame> fr = {idFrame()} ;
   const Frame gen[2] = {{0, 2, 3, 4, 1, 5}, {2, 1, 5, 3, 0, 4}} ;
   for (size_t i=0; i<fr.size(); i++)
      for (auto &g : gen) {
         Frame f ;
         for (int k=0; k<6; k++)
            f[k] = g[fr[i][k]] ;
         if (std::find(fr.begin(), fr.end(), f) == fr.end())
            fr.push_back(f) ;
      }
   if (fr.size() != 24)
      error("! frame group has the wrong size") ;
   return fr ;
}

const std::vector<StageCounts> &stageCounts(Chain &chain) {
   static std::map<Chain *, std::vector<StageCounts>> cache ;
   auto it = cache.find(&chain) ;
   if (it != cache.end())
      return it->second ;
   std::vector<StageCounts> &v = cache[&chain] ;
   auto frames = allFrames() ;
   for (int ph=0; ph<(int)chain.phases.size(); ph++)
      for (int s=0; s<(int)chain.phases[ph].net.size(); s++) {
         const Stage &st = chain.phases[ph].net[s] ;
         StageCounts c{0, 0, 0, 0, 0, 0, false} ;
         for (auto &t : st.C)
            (t.d == 2 ? c.c2 : c.c1)++ ;
         for (auto &t : st.A) {
            (t.d == 2 ? c.a2 : c.a1)++ ;
            if (t.d != 2)
               c.A0 = true ;
         }
         for (auto &t : st.pre)
            if (t.d != 2)
               c.pp++ ;
         for (auto &t : st.post)
            if (t.d != 2)
               c.pp++ ;
         for (auto &R : frames) {
            const StageFix &fx = chain.stageData(ph, s, R).fx ;
            int nf = (int)fx.fix.size() ;
            for (auto &kv : fx.fixes)
               nf += (int)kv.second.size() ;
            c.fixes = std::max(c.fixes, nf) ;
         }
         v.push_back(c) ;
      }
   return v ;
}
}

double worstBandMoves(Chain &chain, int w, ll D, bool odd) {
   if (D == 0)
      return 0 ;
   // At least as many columns as row patterns (2D + [odd] >= 2^w): the
   // merged count of the walk with every pattern present, plus the most
   // that leaving groups out can add, an exact maximum over the sets of
   // groups present (bandmath: worstAllBandMoves).  Narrower rectangles
   // keep the raw-count bound below.  REFSOLVE_OLDWORST=1: the raw
   // bound everywhere (for comparison).
   if (!getenv("REFSOLVE_OLDWORST")) {
      double wb = worstAllBandMoves(chain, w, D, odd) ;
      if (wb >= 0)
         return wb ;
   }
   std::vector<double> binom(w + 1, 1) ;
   for (int k=1; k<=w; k++)
      binom[k] = binom[k-1] * (w - k + 1) / k ;
   double G0 = std::min(std::ldexp(1.0, w), 2.0 * (double)D + odd) ;
   double total = 0 ;
   for (auto &c : stageCounts(chain)) {
      double fixed = 2.0 * (c.c1 + c.c2 * w) + c.fixes + c.pp + 2.0 * w ;
      double cols = 2.0 * (double)D + odd ;
      // costliest groups first: weight w, w-1, ..., 0
      double G = G0, groups = 0 ;
      for (int k=w; k>=0 && G>0; k--) {
         double take = std::min(binom[k], G) ;
         double blk = ((k > 0 || c.A0) ? 2.0 * (c.a1 + c.a2 * k) : 0) +
                      c.pp ;
         groups += take * blk ;
         G -= take ;
      }
      total += fixed + cols + groups ;
   }
   return total ;
}

double bandOverhead(Chain &chain, int w, ll D, int odd, bool worst) {
   if (worst)   // the proven bound
      return worstBandMoves(chain, w, D, odd != 0) -
             2.0 * (double)D * (double)chain.totalStages() ;
   // average case: the exact formula (bandmath.h), on the grid
   return plannedBandMoves(chain, w, D, odd) -
          2.0 * (double)D * (double)chain.totalStages() ;
}

double estimateBand(Chain &chain, int w, ll D, int odd, bool worst) {
   return bandOverhead(chain, w, D, odd, worst) +
          2.0 * (double)D * (double)chain.totalStages() ;
}

// ------------------------------------------------------ the planners

// Per-orbit-type leftover costs (average or worst).
static const double *leftoverCosts(LeftoverSolver &left, bool worst) {
   static double c[2][5] ;
   static bool have[2] = {false, false} ;
   if (!have[worst]) {
      for (int t=0; t<4; t++)
         c[worst][t] = left.sampleMoves(t, 4000, worst) ;
      c[worst][LeftoverSolver::PAIR] =
         left.sampleMoves(LeftoverSolver::PAIR, 1000, worst) ;
      have[worst] = true ;
   }
   return c[worst] ;
}

// Cost of the same-band leftover orbits of a band of width w: mirror
// pairs and the w x-centres.
static double bandLeftover(int w, const double *lc) {
   return (double)w * (w - 1) / 2.0 * lc[LeftoverSolver::PAIR] +
          (double)w * lc[2] ;
}

// The middle-line mode of a cube for the band formula (bandmath.h):
// 0 even n, 1 middle line by leftovers, 2 middle line in the onion.
static int midMode(ll n, const OnionOptions &opt) {
   return !(n & 1) ? 0 : opt.midOnion ? 2 : 1 ;
}

// Leftover cost of a band's middle-line orbits (w of them, odd n): none
// when the onion solves them (mode 2, a band with deep layers).
static double midLeftover(int w, ll D, int mode, const double *lc) {
   return mode == 0 || (mode == 2 && D > 0) ? 0 : w * lc[3] ;
}

// Same-band orbits of a band (w rows, D deep columns): the leftover
// solvers, or (average mode, D > 0) the square solver when cheaper.
// The square solver takes the middle line too when the leftovers would
// (mode 1), so it is an odd cube then.  The solver must keep every
// other orbit, deeper ones included (gullicube does; the certified
// pairs keep only shallower ones, so they cannot be used here).
static double squareLeft(InnerSolver *sq, int w, ll D, int mode, bool worst,
                         const double *lc, bool *use = nullptr) {
   double l = bandLeftover(w, lc) + midLeftover(w, D, mode, lc) ;
   if (use)
      *use = false ;
   if (sq && !worst && D > 0) {
      double s = sq->cost(w, mode == 1, false) ;
      if (s < l) {
         if (use)
            *use = true ;
         return s ;
      }
   }
   return l ;
}

bool squareBand(const OnionOptions &opt, LeftoverSolver &left, ll n, int w,
                ll D) {
   bool use ;
   squareLeft(opt.square, w, D, midMode(n, opt), opt.bands.worst,
              leftoverCosts(left, opt.bands.worst), &use) ;
   return use ;
}

// The inner solver for a plan (worst: one with a proven bound).
InnerSolver *innerFor(const OnionOptions &opt, bool worst) {
   InnerSolver *s = worst && opt.innerWorst ? opt.innerWorst : opt.inner ;
   if (s && worst && s->cost(2, false, true) >= 1e29)
      return nullptr ;
   return s ;
}

// Cost of an inner subcube of w depths by the inner solver, with the
// x-centres and middle lines by leftovers if it does only obliques.
static double innerCost(InnerSolver *s, int w, int mode, bool worst,
                        const double *lc) {
   double c = s->cost(w, mode != 0, worst) ;
   if (s->obliquesOnly())
      c += w * lc[2] + midLeftover(w, 0, mode, lc) ;
   return c ;
}

static bool freeEdgesPossible(ll n, const OnionOptions &opt) ;
static double usualEdgeCost(ll n, const OnionOptions &opt) ;

namespace {
// Costs of bands for one cube parity, with a memo per (chain, width,
// D bucket); the column turns 2 D L are added exactly.
struct BandCoster {
   std::vector<Chain *> chains ;
   int odd ;                  // midMode
   bool worst ;
   const double *lc ;
   std::vector<std::vector<std::vector<double>>> memo ;
   BandCoster(std::vector<Chain *> ch, int o, bool w, const double *l)
      : chains(ch), odd(o), worst(w), lc(l),
        memo(ch.size(), std::vector<std::vector<double>>(64)) {}
   // onion part only.  Average: the planner's grid (bandmath.h).
   // Worst: the bound, memoized; once 2 D + 1 >= 2^w every pattern is
   // present and it grows by exactly 2 L per depth.
   double onion(int ci, int w, ll D) {
      if (D == 0)
         return 0 ;
      Chain &ch = *chains[ci] ;
      if (!worst)
         return plannedBandMoves(ch, w, D, odd) ;
      ll Dc = std::min(D, (1LL << std::min(w, 40)) / 2 + 1) ;
      auto &v = memo[ci][w] ;
      if (Dc < (1LL << 20)) {
         if ((ll)v.size() <= Dc)
            v.resize(Dc + 1, -1) ;
         if (v[Dc] < 0)
            v[Dc] = worstBandMoves(ch, w, Dc, odd != 0) ;
         return v[Dc] + 2.0 * (double)(D - Dc) *
                        (double)ch.totalStages() ;
      }
      return worstBandMoves(ch, w, D, odd != 0) ;
   }
   InnerSolver *inner = nullptr, *square = nullptr ;
   // an inner subcube of fullW depths (the whole cube) also changes the
   // edge cost by fullBonus (edges first, frame free)
   int fullW = -1 ;
   double fullBonus = 0 ;
   double left(int w, ll D) {
      if (D == 0 && inner)
         return innerCost(inner, w, odd, worst, lc) +
                (w == fullW ? fullBonus : 0) ;
      return squareLeft(square, w, D, odd, worst, lc) ;
   }
   double total(int ci, int w, ll D) {
      return onion(ci, w, D) + left(w, D) ;
   }
   // Best (chain, width) per depth for bands starting at D: a local
   // search from width `hint`.  The best width changes slowly with D
   // and the cost per depth is unimodal near its minimum (its far tail
   // at very large w stays well above the minimum), so only a few
   // widths around the previous best are ever evaluated.
   void bestPerDepth(ll D, int wcap, int hint, int &bw, int &bci,
                     double &bc) {
      bc = 1e300 ;
      bw = 1 ;
      bci = 0 ;
      for (size_t ci=0; ci<chains.size(); ci++) {
         auto c = [&](int x) { return total((int)ci, x, D) / x ; } ;
         int w = std::min(std::max(hint, 1), wcap) ;
         double cw = c(w) ;
         while (true) {
            if (w > 1 && c(w - 1) < cw) {
               w-- ;
               cw = c(w) ;
            } else if (w < wcap && c(w + 1) < cw) {
               w++ ;
               cw = c(w) ;
            } else
               break ;
         }
         if (cw < bc) {
            bc = cw ;
            bw = w ;
            bci = (int)ci ;
         }
      }
   }
} ;
}

// Greedy widths from the exact costs: the band just outside D deep
// layers gets the width minimising (onion + leftover moves) / width,
// by the same local search as the DP, from the model's width.  The
// chain is the greedy's (chains[1] from D2 deep layers).
void installExactWidths(OnionOptions &opt, LeftoverSolver &left) {
   std::vector<Chain *> chains = opt.chains ;
   int D2 = opt.D2, wmax = opt.bands.wmax ;
   bool midOnion = opt.midOnion ;
   LeftoverSolver *lp = &left ;
   auto costers = std::make_shared<std::map<int, BandCoster>>() ;
   opt.bands.exact = [=](ll n, ll D, int guess) -> int {
      OnionOptions o ;
      o.midOnion = midOnion ;
      int odd = midMode(n, o) ;
      auto it = costers->find(odd) ;
      if (it == costers->end())
         it = costers->emplace(odd, BandCoster(chains, odd, false,
                               leftoverCosts(*lp, false))).first ;
      BandCoster &bc = it->second ;
      int ci = (chains.size() > 1 && D >= D2) ? 1 : 0 ;
      int wcap = (int)std::min<ll>(D, wmax) ;
      auto c = [&](int x) { return bc.total(ci, x, D) / x ; } ;
      int w = std::min(std::max(guess, 1), wcap) ;
      double cw = c(w) ;
      while (true) {
         if (w > 1 && c(w - 1) < cw)
            cw = c(--w) ;
         else if (w < wcap && c(w + 1) < cw)
            cw = c(++w) ;
         else
            break ;
      }
      if (getenv("REFSOLVE_WDBG")) {
         fprintf(stderr, "n=%lld D=%lld guess=%d pick=%d:", (long long)n,
                 (long long)D, guess, w) ;
         for (int x=1; x<=std::min(wcap, w + 3); x++)
            fprintf(stderr, " %d:%.0f(o%.0f,l%.0f)", x, c(x),
                    bc.onion(ci, x, D) / x, bc.left(x, D) / x) ;
         fprintf(stderr, "\n") ;
      }
      return w ;
   } ;
}

BandPlan dpBands(ll n, std::vector<Chain *> chains, LeftoverSolver &left,
                 const OnionOptions &opt) {
   BandPlan plan ;
   bool worst = opt.bands.worst ;
   ll H = n / 2, T = H - 1 ;
   if (T <= 0)
      return plan ;
   BandCoster bc(chains, midMode(n, opt), worst,
                 leftoverCosts(left, worst)) ;
   bc.inner = innerFor(opt, worst) ;
   bc.square = opt.square ;
   if (freeEdgesPossible(n, opt)) {
      bc.fullW = (int)T ;
      bc.fullBonus = freeEdgeCost(n) - usualEdgeCost(n, opt) ;
   }
   int wlim = opt.dpWmax > 0 ? opt.dpWmax : 30 ;
   const ll TEX = 2000000 ;
   ll Tx = std::min(T, TEX) ;
   // f[D]: least cost of finishing the innermost D depths
   std::vector<double> f(Tx + 1, 1e300) ;
   std::vector<unsigned short> arg(Tx + 1, 0) ;
   std::vector<unsigned char> argc(Tx + 1, 0) ;
   f[0] = 0 ;
   int hint = 1 ;
   for (ll D=0; D<Tx; D++) {
      // Widths tried from here: all of them while D is small (the
      // layout is irregular there), up to 2^w <= 8 (2 D + 1) in the
      // average case, whose exact pair sums cost about 4^w / D; beyond
      // that, within 2 of the best width per depth, found by local
      // search from the previous one.  Never past Tx.
      int wlo = 1, whi = std::min(16, wlim) ;
      if (!bc.worst)
         while (whi > 1 && (1LL << whi) > 8 * (2 * D + 1))
            whi-- ;
      if (D > SMALLD) {
         int bw, bci ;
         double c ;
         bc.bestPerDepth(D, wlim, hint, bw, bci, c) ;
         hint = bw ;
         wlo = std::max(1, bw - 2) ;
         whi = std::min(wlim, bw + 2) ;
      }
      // The innermost band (D = 0) runs no onion: it is the inner
      // subcube, solved by the inner solver, and may be any width.
      if (D == 0)
         wlo = 1, whi = (int)std::min<ll>(Tx, 65535) ;
      whi = (int)std::min<ll>(whi, Tx - D) ;
      wlo = std::min(wlo, whi) ;
      for (size_t ci=0; ci<chains.size(); ci++)
         for (int w=wlo; w<=whi; w++) {
            double v = f[D] + bc.total((int)ci, w, D) ;
            if (v < f[D + w]) {
               f[D + w] = v ;
               arg[D + w] = (unsigned short)w ;
               argc[D + w] = (unsigned char)ci ;
            }
         }
   }
   // back-track the exact part
   for (ll D=Tx; D>0; ) {
      int w = arg[D], ci = argc[D] ;
      ll D0 = D - w ;
      plan.layout.push_back({(int)(H - D0 - w + 1), (int)(H - D0), ci}) ;
      plan.onion += bc.onion(ci, w, D0) ;
      plan.leftover += bc.left(w, D0) ;
      plan.widthHist[w] += 1 ;
      if (D0 > 0)
         plan.bands++ ;
      D = D0 ;
   }
   std::reverse(plan.layout.begin(), plan.layout.end()) ;
   for (auto &b : plan.layout)
      plan.addRun(b.hi - b.lo + 1, b.chain, 1) ;
   // beyond the exact range: 1% segments of constant best width
   if (T > Tx) {
      plan.exact = false ;
      plan.layout.clear() ;
      for (ll D=Tx; D<T; ) {
         ll D2 = std::min(T, std::max(D + 1, (ll)(D * 1.01))) ;
         ll Dm = (D + D2) / 2 ;
         int bw, bci ;
         double c ;
         bc.bestPerDepth(Dm, wlim, hint, bw, bci, c) ;
         hint = bw ;
         double nb = (double)(D2 - D) / bw ;
         plan.onion += nb * bc.onion(bci, bw, Dm) ;
         plan.leftover += nb * bc.left(bw, Dm) ;
         plan.widthHist[bw] += nb ;
         plan.addRun(bw, bci, nb) ;
         plan.bands += (ll)nb ;
         D = D2 ;
      }
   }
   return plan ;
}

BandPlan greedyBands(ll n, std::vector<Chain *> chains,
                     LeftoverSolver &left, const OnionOptions &opt) {
   BandPlan plan ;
   bool worst = opt.bands.worst ;
   int odd = midMode(n, opt) ;
   const double *lc = leftoverCosts(left, worst) ;
   ll H = n / 2, hi = H ;
   int w = opt.bands.wfixed > 0 ? opt.bands.wfixed : 1 ;
   bool keep = H < 4000000 ;
   while (hi >= 2) {
      ll lo = std::max<ll>(2, hi - w + 1) ;
      int bw = (int)(hi - lo + 1) ;
      ll D = H - hi ;
      int ci = (chains.size() > 1 && D >= opt.D2) ? 1 : 0 ;
      if (D > 0) {
         plan.onion += estimateBand(*chains[ci], bw, D, odd, worst) ;
         plan.bands++ ;
      }
      InnerSolver *is = innerFor(opt, worst) ;
      plan.leftover += D == 0 && is
                     ? innerCost(is, bw, odd, worst, lc)
                     : squareLeft(opt.square, bw, D, odd, worst, lc) ;
      plan.addRun(bw, ci, 1) ;
      plan.widthHist[bw] += 1 ;
      if (keep)
         plan.layout.push_back({(int)lo, (int)hi, ci}) ;
      hi = lo - 1 ;
      w = bandWidth(H - hi, opt.bands, n) ;
   }
   plan.exact = keep ;
   return plan ;
}

// Average (or worst-case) cost of the 3x3x3 part.  With wings (n >= 4)
// the last step solves the frame: corners and (on even n virtual)
// edges, two-phase, at most 20.  The averages were measured from 20
// solves of small cubes (21.2 even, 20.9 odd); the solves take about
// 3 s each, so they are rerun only with REFSOLVE_CORNERSAMPLE=reps.
static double cornerCost(bool odd, bool worst, Chain &chain,
                         LeftoverSolver &left, const OnionOptions &opt) {
   if (worst)
      return 20 ;   // two-phase continued to 20 (corners.cpp)
   static double c[2] = {21.2, 20.9} ;
   static const char *env = getenv("REFSOLVE_CORNERSAMPLE") ;
   static bool sampled[2] = {false, false} ;
   if (env && !sampled[odd]) {
      sampled[odd] = true ;
      double s = 0 ;
      const int REPS = std::max(1, atoi(env)) ;
      OnionOptions o2 = opt ;
      o2.layout.clear() ;
      for (int i=0; i<REPS; i++) {
         xcube cube(odd ? 5 : 4, 'R') ;
         MoveSink sink(cube.n, &cube, nullptr) ;
         OnionStats ost ;
         solveCube(cube, sink, chain, left, o2, ost) ;
         for (auto &p : sink.stats())
            if (p.name == "corners")
               s += (double)p.merged ;
      }
      c[odd] = s / REPS ;
   }
   return c[odd] ;
}

// Wing moves: the batched 3-cycles from the best library (with -C the
// certificate's lines join it).
static double wingCost(double orbits, int samples, bool worst,
                       const OnionOptions &opt) {
   return estimateWingMoves(orbits, samples, worst, opt.wingCert) ;
}

// The first depth of the inner subcube when its solver changes wing
// parity (those depths skip the early parity fix), else beyond all.
int innerParityFrom(ll n, const OnionOptions &opt, bool worst,
                    const std::vector<Band> &layout) {
   InnerSolver *is = innerFor(opt, worst) ;
   if (!is || is->keepsWingParity())
      return 1 << 30 ;
   for (auto &b : layout)
      if (b.hi == n / 2)
         return b.lo ;
   return 1 << 30 ;
}

// The edges-first plan is possible at all for n (average mode)?
static bool freeEdgesPossible(ll n, const OnionOptions &opt) {
   InnerSolver *is = innerFor(opt, false) ;
   return !opt.bands.worst && opt.freeEdges && n >= 4 && is &&
          is->keepsEdges() && !is->obliquesOnly() ;
}

bool freeEdgesPlan(ll n, const OnionOptions &opt,
                   const std::vector<Band> &layout) {
   return freeEdgesPossible(n, opt) && layout.size() == 1 &&
          layout[0].lo == 2 && layout[0].hi == n / 2 ;
}

// Average moves of gullicube's frame-free edges (wing pairing + 3x3)
// on random cubes, measured by tools/fecost (runs/freeedges-1.txt,
// -2.txt; 3-8 cubes each): per wing orbit after 24 once, linear in n
// between the measured sizes of the same parity, flat beyond.
double freeEdgeCost(ll n) {
   static const int N[] = {4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 17, 24,
                           25, 32, 33, 48, 49, 64, 65, 96, 97, 128, 129,
                           160, 161, 192, 193} ;
   static const double T[] = {35.8, 47.5, 58.5, 70.9, 82.9, 93.8, 106.1,
                              113.9, 127.0, 132.8, 170.8, 177.8, 248.5,
                              256.2, 325.8, 332.2, 474.9, 489.9, 636.0,
                              641.6, 925.3, 919.0, 1203.3, 1206.3, 1558.3,
                              1555.0, 1829.3, 1873.3} ;
   const int K = sizeof N / sizeof N[0] ;
   if (n < 4)
      return 0 ;
   auto per = [&](int i) { return (T[i] - 24) / ((N[i] - 2) / 2) ; } ;
   int odd = n & 1, a = -1, b = -1 ;
   for (int i=0; i<K; i++)
      if ((N[i] & 1) == odd) {
         if (N[i] <= n)
            a = i ;
         if (N[i] >= n && b < 0)
            b = i ;
      }
   double p = b < 0 ? per(a) : a == b ? per(a)
              : per(a) + (per(b) - per(a)) * (double)(n - N[a]) / (N[b] - N[a]) ;
   return 24 + p * (double)((n - 2) / 2) ;
}

// Average moves of the usual edges (wing parity before the centres,
// wings relative to the frame, the frame), for the planner's
// comparison with freeEdgeCost.
static double usualEdgeCost(ll n, const OnionOptions &opt) {
   double orbits = (double)((n - 2) / 2) ;
   return orbits / 2 + wingCost(orbits, 20000, false, opt) +
          ((n & 1) ? 20.9 : 21.2) ;
}

// Parity fixed after the centres for wing orbits whose parity an inner
// solver changed (each inner depth may be odd): S D2 S D2 S D2 S D2 S.
static double afterParity(const OnionOptions &opt, bool worst, int w) {
   InnerSolver *is = innerFor(opt, worst) ;
   if (!is || is->keepsWingParity() || w <= 0)
      return 0 ;
   return worst ? 4 + 5.0 * w : 4 * (1 - std::pow(0.5, w)) + 2.5 * w ;
}

void printEstimate(ll n, Chain &chain, LeftoverSolver &left,
                   const OnionOptions &opt, std::ostream &out) {
   bool worst = opt.bands.worst, odd = n & 1 ;
   std::vector<Chain *> chains = opt.chains ;
   if (chains.empty())
      chains = {&chain} ;
   double orbits = (double)((n - 2) / 2) ;
   double parity = worst ? orbits : orbits / 2 ;
   double wings = wingCost(orbits, 20000, worst, opt) ;
   double corners = cornerCost(odd, worst, chain, left, opt) ;
   for (int pl=0; pl<2; pl++) {
      if (opt.planner != 2 && opt.planner != pl)
         continue ;
      BandPlan p = pl ? dpBands(n, chains, left, opt)
                      : greedyBands(n, chains, left, opt) ;
      double leftover = p.leftover ;
      int wi = p.runs.empty() ? 0 : p.runs[0].w ;
      double after = afterParity(opt, worst, wi) ;
      // inner depths whose parity the inner solver changes skip the
      // early fix (they are fixed after the centres)
      double early = after > 0 ? (worst ? orbits - wi : (orbits - wi) / 2)
                               : parity ;
      double par = early + after ;
      double wg = wings, co = corners ;
      if (p.exact && freeEdgesPlan(n, opt, p.layout)) {
         // edges first, frame free (the bonus is in p.leftover for the
         // DP; take it out and charge the edges here)
         if (pl)
            leftover -= freeEdgeCost(n) - usualEdgeCost(n, opt) ;
         par = 0 ;
         wg = freeEdgeCost(n) ;
         co = 0 ;
      }
      double total = p.onion + leftover + par + wg + co ;
      std::string hist = p.runString() ;
      char buf[600] ;
      snprintf(buf, sizeof buf,
               "N %lld %s %s estimate %.6g moves (%.4f n^2): onion %.6g,"
               " leftovers %.6g, corners %.4g, wings %.6g, parity %.6g,"
               " bands %lld, %.1fs\n  plan (width x bands, centre out): %s\n",
               (long long)n, pl ? "dp" : "greedy",
               worst ? "worst-case" : "average", total,
               total / ((double)n * (double)n), p.onion, leftover,
               co, wg, par, (long long)p.bands, duration(),
               hist.c_str()) ;
      out << buf << std::flush ;
   }
}

void modelReport(Chain &chain, bool odd, bool worst, LeftoverSolver &left,
                 std::ostream &out) {
   const Model &m = model(chain, odd, worst) ;
   char buf[300] ;
   snprintf(buf, sizeof buf,
            "model: overhead = %.4g L + %.4g w L + %.4g E0 + %.4g E1,"
            " max fit error %.2f%% (w 8..%d)\n",
            m.c[0], m.c[1], m.c[2], m.c[3], 100 * m.maxerr, SIMW) ;
   out << buf ;
   for (int w : {13, 14})
      for (ll D : {10000LL, 100000LL, 1000000LL}) {
         double s = simOverhead(chain, w, D, odd, worst) ;
         double f = modelOverhead(chain, w, D, odd, worst) ;
         snprintf(buf, sizeof buf,
                  "  check w=%d D=%lld: simulated %.6g model %.6g"
                  " (%+.2f%%)\n", w, (long long)D, s, f,
                  100 * (f / s - 1)) ;
         out << buf << std::flush ;
      }
   // cost per depth c(w, D) = band cost / w, to see the shape in w
   const double *lc = leftoverCosts(left, worst) ;
   out << "cost per depth c(w, D) (moves per depth):\n" ;
   for (ll D : {10LL, 100LL, 1000LL, 10000LL, 100000LL, 1000000LL,
                10000000LL, 100000000LL}) {
      out << "  D=" << D << ":" ;
      double best = 1e300 ;
      int bw = 0 ;
      for (int w=1; w<=30; w++) {
         double c = (estimateBand(chain, w, D, odd, worst) +
                     bandLeftover(w, lc)) / w ;
         if (c < best) {
            best = c ;
            bw = w ;
         }
         snprintf(buf, sizeof buf, " %.0f", c) ;
         out << buf ;
      }
      out << "  best w=" << bw << std::endl ;
   }
}

std::string BandPlan::runString() const {
   std::string s ;
   for (auto &r : runs) {
      char b[48] ;
      snprintf(b, sizeof b, "%s%dx%.0f%s", s.empty() ? "" : " ", r.w,
               std::max(1.0, std::round(r.count)), r.chain ? "*" : "") ;
      s += b ;
   }
   return s ;
}

double worstCaseBound(ll n, const std::vector<Band> &layout,
                      Chain &chain, LeftoverSolver &left,
                      const OnionOptions &opt) {
   bool odd = n & 1 ;
   ll H = n / 2 ;
   const double *lc = leftoverCosts(left, true) ;
   double orbits = (double)((n - 2) / 2) ;
   // wing parity before the centres, but for inner depths fixed after
   int from = innerParityFrom(n, opt, true, layout) ;
   double early = from > (int)H ? orbits : (double)(from - 2) ;
   double total = early                                   // wing parity
                + wingCost(orbits, 1000, true, opt)      // wings
                + (n >= 4 || odd ? 20 : 11) ;            // frame
   for (auto &b : layout) {
      int w = b.hi - b.lo + 1 ;
      ll D = H - b.hi ;
      Chain &ch = opt.chains.empty() ? chain : *opt.chains[b.chain] ;
      InnerSolver *is = innerFor(opt, true) ;
      if (D == 0)
         total += afterParity(opt, true, w) ;
      total += worstBandMoves(ch, w, D, odd) +
               (D == 0 && is ? innerCost(is, w, midMode(n, opt), true, lc)
                : bandLeftover(w, lc) +
                  midLeftover(w, D, midMode(n, opt), lc)) ;
   }
   return total ;
}

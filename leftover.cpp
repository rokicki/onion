#include "leftover.h"
#include <array>
#include <deque>
#include <cstdio>
#include <fstream>
#include <functional>
#include <unordered_map>
#include "cycles.h"

static const int AXIS[6] = { 1, 0, 2, 0, 2, 1 } ;

// Probe geometry of each library type: cube size, target orbit, and
// the depths that tokens 2 and 3 stand for.
struct LibType { int n, r, c, d2, d3 ; bool diag ; } ;
static const LibType TYPES[4] = {
   {10, 2, 3, 2, 3, false},
   {10, 3, 2, 2, 3, false},
   {10, 2, 2, 2, 2, true},
   {11, 2, 6, 2, 6, false},
} ;

static std::vector<Tok> invert(const std::vector<Tok> &v) {
   std::vector<Tok> r(v.rbegin(), v.rend()) ;
   for (auto &t : r)
      t.q = (4 - t.q) % 4 ;
   return r ;
}

// Apply tokens to a labelled probe cube of type T.
static void applyToks(xcube &cb, const LibType &T,
                      const std::vector<Tok> &toks) {
   for (auto &t : toks) {
      int d = t.d == 1 ? 1 : t.d == 2 ? T.d2 : T.d3 ;
      cb.move(mv{d, (short)t.f, (short)t.q}) ;
   }
}

// Perm of the target orbit (content at i went to P[i]).
static P24 targetPerm(const xcube &cb, const LibType &T) {
   xorbit x = cb.getorbit(T.r, T.c) ;
   P24 P ;
   for (int j=0; j<24; j++)
      P[x.a[j]] = (uchar)j ;
   return P ;
}

// Is the probe's centre state a pure 3-cycle of the target orbit?
static bool pure3(const xcube &cb, const LibType &T) {
   for (int f=0; f<6; f++)
      if (cb.ccs[f] != f)
         return false ;
   for (int r=2; r<=cb.My+1; r++)
      for (int c=2; c<=cb.Mx+1; c++) {
         xorbit x = cb.getorbit(r, c) ;
         int moved = 0 ;
         for (int j=0; j<24; j++)
            if (x.a[j] != j)
               moved++ ;
         if (r == T.r && c == T.c) {
            if (moved != 3)
               return false ;
         } else if (moved)
            return false ;
      }
   return true ;
}

static int cycleOf(const P24 &P) {
   int t1 = -1 ;
   for (int i=0; i<24 && t1<0; i++)
      if (P[i] != i)
         t1 = i ;
   return cycleIndex(t1, P[t1], P[P[t1]]) ;
}

void LeftoverSolver::build(int type) {
   const LibType &T = TYPES[type] ;
   std::vector<CycleAlg> &L = lib[type] ;
   L.assign(4048, CycleAlg()) ;
   std::vector<int> deps = T.diag ? std::vector<int>{2}
                                  : std::vector<int>{2, 3} ;
   std::vector<Tok> slices, outers ;
   for (int f=0; f<6; f++) {
      for (int d : deps)
         for (int q : {1, 3})
            slices.push_back({f, d, q}) ;
      for (int q=1; q<=3; q++)
         outers.push_back({f, 1, q}) ;
   }
   std::vector<std::vector<Tok>> Ys = {{}} ;
   for (auto &o : outers)
      Ys.push_back({o}) ;
   std::deque<int> queue ;
   xcube cb(T.n, 'U') ;
   const xcube fresh(T.n, 'U') ;
   auto consider = [&](const std::vector<Tok> &toks) {
      cb = fresh ;
      applyToks(cb, T, toks) ;
      if (!pure3(cb, T))
         return ;
      int idx = cycleOf(targetPerm(cb, T)) ;
      if (L[idx].toks.empty() || L[idx].toks.size() > toks.size()) {
         if (L[idx].toks.empty())
            queue.push_back(idx) ;
         L[idx].toks = toks ;
      }
   } ;
   for (auto &P : slices)
      for (auto &Y : Ys)
         for (auto &W : slices) {
            if (Y.empty() && AXIS[P.f] == AXIS[W.f])
               continue ;
            std::vector<Tok> Q = Y ;
            Q.push_back(W) ;
            auto Yi = invert(Y) ;
            Q.insert(Q.end(), Yi.begin(), Yi.end()) ;
            std::vector<Tok> c = {P} ;
            c.insert(c.end(), Q.begin(), Q.end()) ;
            c.push_back({P.f, P.d, (4 - P.q) % 4}) ;
            auto Qi = invert(Q) ;
            c.insert(c.end(), Qi.begin(), Qi.end()) ;
            consider(c) ;
         }
   // Conjugation closure: X C X' is again a pure 3-cycle.
   std::vector<Tok> conj = outers ;
   for (int f=0; f<6; f++)
      for (int d : deps)
         for (int q=1; q<=3; q++)
            conj.push_back({f, d, q}) ;
   std::vector<P24> conjPerm ;
   for (auto &X : conj) {
      cb = fresh ;
      applyToks(cb, T, {X}) ;
      conjPerm.push_back(targetPerm(cb, T)) ;
   }
   while (!queue.empty()) {
      int idx = queue.front() ;
      queue.pop_front() ;
      int a, b, c ;
      cycleTriple(idx, a, b, c) ;
      for (size_t x=0; x<conj.size(); x++) {
         P24 Xi = pinv(conjPerm[x]) ;
         int nidx = cycleIndex(Xi[a], Xi[b], Xi[c]) ;
         if (!L[nidx].toks.empty())
            continue ;
         std::vector<Tok> t = {conj[x]} ;
         t.insert(t.end(), L[idx].toks.begin(), L[idx].toks.end()) ;
         t.push_back({conj[x].f, conj[x].d, (4 - conj[x].q) % 4}) ;
         L[nidx].toks = t ;
         queue.push_back(nidx) ;
      }
   }
   for (int i=0; i<4048; i++)
      if (L[i].toks.empty())
         error("! leftover library does not cover all 3-cycles") ;
}

LeftoverSolver::LeftoverSolver() {
   for (int t=0; t<4; t++) {
      build(t) ;
      buildReals(t) ;
   }
   buildPairs() ;
}

double LeftoverSolver::avgLength(int type) const {
   double s = 0 ;
   for (auto &a : lib[type])
      s += (double)a.toks.size() ;
   return s / 4048 ;
}

namespace { int cycleCost(const std::vector<int> &orb) ; }

int LeftoverSolver::solve(Centres &cen, MoveSink &sink, int n, int r,
                          int c, const xorbit &ref) {
   int type, d2, d3 ;
   if ((n & 1) && c == (n + 1) / 2) {
      type = 3 ; d2 = r ; d3 = c ;
   } else if (r == c) {
      type = 2 ; d2 = d3 = r ;
   } else if (r < c) {
      type = 0 ; d2 = r ; d3 = c ;
   } else {
      type = 1 ; d2 = c ; d3 = r ;
   }
   std::vector<Tok> toks ;
   int ncyc ;
   if (external[type]) {
      external[type]->plan(cen.get(r, c), ref, toks) ;
      ncyc = 0 ;
   } else if (beam > 0) {
      xorbit x0 = cen.get(r, c) ;
      planMoves(type, x0, ref, beam, &toks) ;
      ncyc = cycleCost(planTarget(x0, ref)) ;
   } else {
      std::vector<int> cyc = planCycles(cen.get(r, c), ref) ;
      for (int idx : cyc)
         toks.insert(toks.end(), lib[type][idx].toks.begin(),
                     lib[type][idx].toks.end()) ;
      ncyc = (int)cyc.size() ;
   }
   for (auto &t : toks) {
      int d = t.d == 1 ? 1 : t.d == 2 ? d2 : d3 ;
      sink.move(t.f, d, t.q) ;
   }
   xorbit y = cen.get(r, c) ;
   for (int i=0; i<24; i++)
      if (y.a[i] != ref.a[i])
         error("! leftover orbit not solved") ;
   return ncyc ;
}

// The plan for a mirror pair: tokens (2 = r, 3 = c) and 3-cycle steps.
int LeftoverSolver::pairPlan(const xorbit &x0, const xorbit &x1,
                             const xorbit &ref, std::vector<Tok> &toks,
                             int &steps) const {
   std::vector<Tok> t0, t1 ;
   int s = planMoves(0, x0, ref, std::max(beam, 1), &t0) +
           planMoves(1, x1, ref, std::max(beam, 1), &t1) ;
   steps = cycleCost(planTarget(x0, ref)) + cycleCost(planTarget(x1, ref)) ;
   toks = t0 ;
   toks.insert(toks.end(), t1.begin(), t1.end()) ;
   if (pairBeam > 0) {
      std::vector<Tok> tp ;
      int p = planPair(x0, x1, ref, pairBeam, &tp) ;
      // either plan has at most 24 steps of at most 14 tokens, so the
      // proven bound holds whichever is taken
      if (p < s) {
         toks = tp ;
         return p ;
      }
   }
   return s ;
}

int LeftoverSolver::solvePair(Centres &cen, MoveSink &sink, int n, int r,
                              int c, const xorbit &ref) {
   if (beam == 0) {
      int k = solve(cen, sink, n, r, c, ref) ;
      return k + solve(cen, sink, n, c, r, ref) ;
   }
   std::vector<Tok> toks ;
   int steps ;
   pairPlan(cen.get(r, c), cen.get(c, r), ref, toks, steps) ;
   for (auto &t : toks)
      sink.move(t.f, t.d == 1 ? 1 : t.d == 2 ? r : c, t.q) ;
   for (int k=0; k<2; k++) {
      xorbit y = k ? cen.get(c, r) : cen.get(r, c) ;
      for (int i=0; i<24; i++)
         if (y.a[i] != ref.a[i])
            error("! leftover pair not solved") ;
   }
   return steps ;
}

int LeftoverSolver::orbitType(int n, int r, int c) {
   if ((n & 1) && c == (n + 1) / 2)
      return 3 ;
   return r == c ? 2 : r < c ? 0 : 1 ;
}

// Colour graph of a centre orbit: an edge a -> b for each misplaced
// sticker of colour b on a position of colour a (counts by a*6+b).
// Same-coloured stickers are interchangeable, so a plan is a
// decomposition of this graph into cycles, and an even permutation
// needs (24 - odd-length cycles, fixed stickers included) / 2
// 3-cycles.  bestDecomp finds, for each parity of the number of
// even-length cycles, a decomposition with the most odd cycles:
// exhaustive over the simple cycles through the lowest vertex that has
// an edge (every decomposition has one), memoized across calls.
namespace {
typedef std::array<uchar, 36> ColGraph ;

struct CGHash {
   size_t operator()(const ColGraph &g) const {
      size_t h = 1469598103934665603ULL ;
      for (uchar c : g)
         h = (h ^ c) * 1099511628211ULL ;
      return h ;
   }
} ;

// simple directed cycles (length >= 2) on 6 vertices, lowest first
const std::vector<std::vector<int>> &simpleCycles() {
   static std::vector<std::vector<int>> cyc ;
   if (cyc.empty()) {
      std::vector<int> p ;
      std::function<void()> ext = [&]() {
         if (p.size() >= 2)
            cyc.push_back(p) ;
         for (int v=p[0]+1; v<6; v++)
            if (std::find(p.begin(), p.end(), v) == p.end()) {
               p.push_back(v) ;
               ext() ;
               p.pop_back() ;
            }
      } ;
      for (int v=0; v<6; v++) {
         p = {v} ;
         ext() ;
      }
   }
   return cyc ;
}

struct Best {
   int odd[2] = {-1, -1} ;    // most odd cycles, by parity of #even
   int arg[2] = {-1, -1} ;    // a first cycle achieving it
} ;

const Best &bestDecomp(const ColGraph &g) {
   static std::unordered_map<ColGraph, Best, CGHash> memo ;
   auto it = memo.find(g) ;
   if (it != memo.end())
      return it->second ;
   Best r ;
   int a = -1 ;
   for (int i=0; i<36 && a<0; i++)
      if (g[i])
         a = i / 6 ;
   if (a < 0)
      r.odd[0] = 0 ;
   else {
      const auto &cyc = simpleCycles() ;
      for (size_t ci=0; ci<cyc.size(); ci++) {
         const auto &c = cyc[ci] ;
         if (c[0] != a)
            continue ;
         ColGraph h = g ;
         bool ok = true ;
         for (size_t t=0; t<c.size() && ok; t++) {
            uchar &e = h[c[t] * 6 + c[(t + 1) % c.size()]] ;
            if (e == 0)
               ok = false ;
            else
               e-- ;
         }
         if (!ok)
            continue ;
         const Best &s = bestDecomp(h) ;
         bool oddLen = c.size() & 1 ;
         for (int p=0; p<2; p++)
            if (s.odd[p] >= 0) {
               int v = s.odd[p] + (oddLen ? 1 : 0) ;
               int q = oddLen ? p : p ^ 1 ;
               if (v > r.odd[q]) {
                  r.odd[q] = v ;
                  r.arg[q] = (int)ci ;
               }
            }
      }
   }
   return memo[g] = r ;
}

// 3-cycles solveWithCycles needs for an even permutation
int cycleCost(const std::vector<int> &orb) {
   int odd = 0 ;
   std::vector<bool> seen(24, false) ;
   for (int i=0; i<24; i++)
      if (!seen[i]) {
         int len = 0 ;
         for (int j=i; !seen[j]; j=orb[j]) {
            seen[j] = true ;
            len++ ;
         }
         odd += len & 1 ;
      }
   return (24 - odd) / 2 ;
}
}

std::vector<int> LeftoverSolver::planCycles(const xorbit &x,
                                            const xorbit &ref) {
   return solveWithCycles(planTarget(x, ref)) ;
}

std::vector<int> LeftoverSolver::planTarget(const xorbit &x,
                                            const xorbit &ref) {
   ColGraph g0{} ;
   std::vector<int> pos0[36] ;     // misplaced positions by edge
   std::vector<int> orb0(24, -1) ;
   for (int i=0; i<24; i++)
      if (x.a[i] == ref.a[i])
         orb0[i] = i ;
      else {
         int e = ref.a[i] * 6 + x.a[i] ;
         g0[e]++ ;
         pos0[e].push_back(i) ;
      }
   const auto &cyc = simpleCycles() ;
   std::vector<int> best ;
   int bestCost = 1 << 30 ;
   for (int par=0; par<2; par++) {
      if (bestDecomp(g0).odd[par] < 0)
         continue ;
      // follow the decomposition with this parity
      ColGraph g = g0 ;
      std::vector<int> orb = orb0, pos[36] ;
      for (int e=0; e<36; e++)
         pos[e] = pos0[e] ;
      int p = par ;
      while (true) {
         const Best &b = bestDecomp(g) ;
         int ci = b.arg[p] ;
         if (ci < 0)
            break ;
         const auto &c = cyc[ci] ;
         size_t k = c.size() ;
         std::vector<int> q(k) ;
         for (size_t t=0; t<k; t++) {
            int e = c[t] * 6 + c[(t + 1) % k] ;
            q[t] = pos[e].back() ;
            pos[e].pop_back() ;
            g[e]-- ;
         }
         // q[t] holds a sticker of colour c[t+1]; it goes to q[t+1]
         for (size_t t=0; t<k; t++)
            orb[q[t]] = q[(t + 1) % k] ;
         if (!(k & 1))
            p ^= 1 ;
      }
      for (int i=0; i<24; i++)
         if (orb[i] < 0)
            error("! leftover orbit has the wrong colour counts") ;
      if (par == 0) {
         int c = cycleCost(orb) ;
         if (c < bestCost) {
            bestCost = c ;
            best = orb ;
         }
      } else {
         // odd: swap the homes of two same-coloured stickers
         for (int i=0; i<24; i++)
            for (int j=i+1; j<24; j++)
               if (x.a[i] == x.a[j]) {
                  std::swap(orb[i], orb[j]) ;
                  if (!permParity(orb)) {
                     int c = cycleCost(orb) ;
                     if (c < bestCost) {
                        bestCost = c ;
                        best = orb ;
                     }
                  }
                  std::swap(orb[i], orb[j]) ;
               }
      }
   }
   return best ;
}

double LeftoverSolver::sampleMoves(int type, int samples,
                                   bool worst) const {
   if (type < PAIR && external[type] && worst)
      return external[type]->worst() ;
   if (type == PAIR && (beam == 0 || worst)) {
      double w = sampleMoves(0, samples, worst) +
                 sampleMoves(1, samples, worst) ;
      if (worst && pairBeam > 0 && beam > 0) {
         // the pair plan: at most h0 + h1 <= 24 steps (each lowers it),
         // each a pair commutator or a single realisation
         size_t longest = 0 ;
         for (auto &p : pairs)
            longest = std::max(longest, p.toks.size()) ;
         for (int t=0; t<2; t++)
            for (auto &rs : reals[t])
               for (auto &r : rs)
                  longest = std::max(longest, r.toks.size()) ;
         w = std::max(w, 24.0 * (double)longest) ;
      }
      return w ;
   }
   if (worst && beam > 0) {
      // proven: planTarget's permutation needs (24 - odd cycles) / 2
      // <= 12 3-cycles, the beam uses exactly that many, and each
      // realisation adds at most its token count to the merged length
      double longest = 0 ;
      for (auto &rs : reals[type])
         for (auto &r : rs)
            longest = std::max(longest, (double)r.toks.size()) ;
      return 12 * longest ;
   }
   if (worst) {
      // proven: at most 22 3-cycles (solveWithCycles fixes position i
      // with each cycle and never touches positions below i; the last
      // two follow by parity), each at most the longest algorithm
      double longest = 0 ;
      for (auto &a : lib[type])
         longest = std::max(longest, (double)a.toks.size()) ;
      return 22 * longest ;
   }
   // The average is cached on disk, keyed by a hash of the algorithms
   // the plan can use, the type, the beam and the sample count.
   unsigned long long h = 1469598103934665603ULL ;
   auto mix = [&](int v) { h = (h ^ (unsigned)v) * 1099511628211ULL ; } ;
   mix(type) ; mix(beam) ; mix(samples) ;
   if (type < PAIR && external[type]) {
      std::string nm = external[type]->name() ;
      for (char ch : nm)
         mix(ch) ;
   } else if (type == PAIR) {
      mix(pairBeam) ;
      for (auto &p : pairs)
         for (auto &t : p.toks)
            mix(t.f * 64 + t.d * 4 + t.q) ;
      for (int t=0; t<2; t++)
         for (auto &rs : reals[t])
            for (auto &r : rs)
               for (auto &k : r.toks)
                  mix(k.f * 64 + k.d * 4 + k.q) ;
   } else if (beam > 0)
      for (auto &rs : reals[type]) {
         mix((int)rs.size()) ;
         for (auto &r : rs)
            for (auto &t : r.toks)
               mix(t.f * 64 + t.d * 4 + t.q) ;
      }
   else
      for (auto &a : lib[type])
         for (auto &t : a.toks)
            mix(t.f * 64 + t.d * 4 + t.q) ;
   char key[32] ;
   snprintf(key, sizeof key, "%016llx", h) ;
   if (!cacheFile.empty()) {
      std::ifstream in(cacheFile) ;
      std::string k ;
      double v ;
      while (in >> k >> v)
         if (k == key)
            return v ;
   }
   // own generator, so that the global one (scrambles) is untouched
   std::mt19937_64 gen(12345) ;
   xorbit ref ;
   oclear(ref) ;
   double s = 0 ;
   for (int i=0; i<samples; i++) {
      xorbit x ;
      oclear(x) ;
      std::shuffle(x.a, x.a + 24, gen) ;
      if (type < PAIR && external[type]) {
         std::vector<Tok> toks ;
         external[type]->plan(x, ref, toks) ;
         s += (double)toks.size() ;
      } else if (type == PAIR) {
         xorbit y ;
         oclear(y) ;
         std::shuffle(y.a, y.a + 24, gen) ;
         std::vector<Tok> toks ;
         int steps ;
         s += pairPlan(x, y, ref, toks, steps) ;
      } else if (beam > 0)
         s += planMoves(type, x, ref, beam, nullptr) ;
      else
         for (int idx : planCycles(x, ref))
            s += (double)lib[type][idx].toks.size() ;
   }
   double avg = s / samples ;
   if (!cacheFile.empty()) {
      std::ofstream out(cacheFile, std::ios::app) ;
      char line[96] ;
      snprintf(line, sizeof line, "%s %.17g\n", key, avg) ;
      out << line ;
   }
   return avg ;
}

// ---- realisations and the cancellation-aware planner ----

static const int POSF[6] = { 1, 0, 1, 1, 0, 0 } ;

static LayerTurn layerTurn(const LibType &T, const Tok &t) {
   int d = t.d == 1 ? 1 : t.d == 2 ? T.d2 : T.d3 ;
   int a = AXIS[t.f] ;
   int lay = POSF[t.f] ? d : T.n + 1 - d ;
   int q = POSF[t.f] ? t.q : (4 - t.q) & 3 ;
   return LayerTurn{(uchar)a, (uchar)lay, (uchar)q} ;
}

namespace {
// The last few runs of a move sequence, enough to count what the next
// moves merge with (older runs are final).
struct Tail {
   static const int R = 4, L = 12 ;
   struct Run { int axis, cnt ; uchar q[L] ; } ;
   Run r[R] ;
   int nr = 0 ;
   // add one turn; returns the change in merged length
   int add(const LayerTurn &t) {
      if (nr == 0 || r[nr-1].axis != t.axis) {
         if (nr == R) {
            for (int i=1; i<R; i++)
               r[i-1] = r[i] ;
            nr-- ;
         }
         Run &n = r[nr++] ;
         n.axis = t.axis ;
         n.cnt = 0 ;
         std::fill(n.q, n.q + L, 0) ;
      }
      Run &g = r[nr-1] ;
      int d = g.q[t.lay] ? -1 : 0 ;
      g.q[t.lay] = (uchar)((g.q[t.lay] + t.q) & 3) ;
      if (g.q[t.lay])
         d++ ;
      g.cnt += d ;
      if (g.cnt == 0)
         nr-- ;
      return d ;
   }
} ;

int mergedLength(const std::vector<LayerTurn> &v) {
   Tail t ;
   int s = 0 ;
   for (auto &x : v)
      s += t.add(x) ;
   return s ;
}

int cycleCost24(const uchar *orb) {
   int odd = 0 ;
   unsigned seen = 0 ;
   for (int i=0; i<24; i++)
      if (!(seen >> i & 1)) {
         int len = 0 ;
         for (int j=i; !(seen >> j & 1); j=orb[j]) {
            seen |= 1u << j ;
            len++ ;
         }
         odd += len & 1 ;
      }
   return (24 - odd) / 2 ;
}
}

// Realisations of every 3-cycle: the base commutators [P, Y W Y'] and
// [Y W Y', P], then conjugates X C X' by one outer or slice move, in
// order of token length, keeping for each 3-cycle up to KEEP distinct
// ones (KEEP) no more than SLACK tokens longer than its shortest.
void LeftoverSolver::buildReals(int type) {
   const int KEEP = 32, SLACK = 2 ;
   const LibType &T = TYPES[type] ;
   auto &R = reals[type] ;
   R.assign(4048, {}) ;
   std::vector<int> deps = T.diag ? std::vector<int>{2}
                                  : std::vector<int>{2, 3} ;
   std::vector<Tok> slices, outers, conj ;
   for (int f=0; f<6; f++) {
      for (int d : deps)
         for (int q : {1, 3})
            slices.push_back({f, d, q}) ;
      for (int q=1; q<=3; q++)
         outers.push_back({f, 1, q}) ;
   }
   conj = outers ;
   for (int f=0; f<6; f++)
      for (int d : deps)
         for (int q=1; q<=3; q++)
            conj.push_back({f, d, q}) ;
   std::vector<int> minTok(4048, 1 << 30) ;
   auto add = [&](int idx, const std::vector<Tok> &toks) {
      if ((int)toks.size() > minTok[idx] + SLACK ||
          (int)R[idx].size() >= KEEP)
         return false ;
      for (auto &r : R[idx])
         if (r.toks.size() == toks.size() &&
             std::equal(toks.begin(), toks.end(), r.toks.begin(),
                        [](const Tok &a, const Tok &b) {
                           return a.f == b.f && a.d == b.d && a.q == b.q ;
                        }))
            return false ;
      Realisation r ;
      r.toks = toks ;
      for (auto &t : toks)
         r.turns.push_back(layerTurn(T, t)) ;
      r.merged = mergedLength(r.turns) ;
      R[idx].push_back(r) ;
      minTok[idx] = std::min(minTok[idx], (int)toks.size()) ;
      return true ;
   } ;
   xcube cb(T.n, 'U') ;
   const xcube fresh(T.n, 'U') ;
   std::vector<Tok> Y0 ;
   std::vector<std::vector<Tok>> Ys = {Y0} ;
   for (auto &o : outers)
      Ys.push_back({o}) ;
   for (auto &P : slices)
      for (auto &Y : Ys)
         for (auto &W : slices) {
            if (Y.empty() && AXIS[P.f] == AXIS[W.f])
               continue ;
            std::vector<Tok> Q = Y ;
            Q.push_back(W) ;
            auto Yi = invert(Y) ;
            Q.insert(Q.end(), Yi.begin(), Yi.end()) ;
            std::vector<Tok> Pv = {P} ;
            for (int order=0; order<2; order++) {
               const std::vector<Tok> &A = order ? Q : Pv ;
               const std::vector<Tok> &B = order ? Pv : Q ;
               std::vector<Tok> c = A ;
               c.insert(c.end(), B.begin(), B.end()) ;
               auto Ai = invert(A), Bi = invert(B) ;
               c.insert(c.end(), Ai.begin(), Ai.end()) ;
               c.insert(c.end(), Bi.begin(), Bi.end()) ;
               cb = fresh ;
               applyToks(cb, T, c) ;
               if (pure3(cb, T))
                  add(cycleOf(targetPerm(cb, T)), c) ;
            }
         }
   std::vector<P24> conjInv ;
   for (auto &X : conj) {
      cb = fresh ;
      applyToks(cb, T, {X}) ;
      conjInv.push_back(pinv(targetPerm(cb, T))) ;
   }
   for (int len=4; len<=64; len+=2) {
      bool any = false, all = true ;
      for (int idx=0; idx<4048; idx++) {
         if (R[idx].empty())
            all = false ;
         else if (minTok[idx] + SLACK >= len)
            any = true ;
      }
      if (all && !any)
         break ;
      for (int idx=0; idx<4048; idx++) {
         int a, b, c ;
         cycleTriple(idx, a, b, c) ;
         for (size_t k=0; k<R[idx].size(); k++) {
            if ((int)R[idx][k].toks.size() != len)
               continue ;
            for (size_t x=0; x<conj.size(); x++) {
               const Tok &X = conj[x] ;
               const Tok &f = R[idx][k].toks[0] ;
               if (X.f == f.f && X.d == f.d)
                  continue ;
               const P24 &Xi = conjInv[x] ;
               int nidx = cycleIndex(Xi[a], Xi[b], Xi[c]) ;
               if ((int)R[nidx].size() >= KEEP ||
                   len + 2 > minTok[nidx] + SLACK)
                  continue ;
               std::vector<Tok> t = {X} ;
               t.insert(t.end(), R[idx][k].toks.begin(),
                        R[idx][k].toks.end()) ;
               t.push_back({X.f, X.d, (4 - X.q) % 4}) ;
               add(nidx, t) ;
            }
         }
      }
   }
   for (int i=0; i<4048; i++)
      if (R[i].empty())
         error("! leftover realisations do not cover all 3-cycles") ;
}

int LeftoverSolver::planMoves(int type, const xorbit &x,
                              const xorbit &ref, int bw,
                              std::vector<Tok> *out) const {
   std::vector<int> t = planTarget(x, ref) ;
   struct Node {
      std::array<uchar,24> orb ;
      Tail tail ;
      int cost, parent, idx, real ;
   } ;
   std::vector<std::vector<Node>> levels(1) ;
   Node root ;
   for (int i=0; i<24; i++)
      root.orb[i] = (uchar)t[i] ;
   root.cost = 0 ;
   root.parent = root.idx = root.real = -1 ;
   levels[0].push_back(root) ;
   int steps = cycleCost24(root.orb.data()) ;
   const auto &R = reals[type] ;
   auto key = [](const std::array<uchar,24> &o) {
      unsigned long long lo = 0, hi = 0 ;
      for (int i=0; i<12; i++) {
         lo = lo << 5 | o[i] ;
         hi = hi << 5 | o[i+12] ;
      }
      return std::make_pair(lo, hi) ;
   } ;
   struct PH {
      size_t operator()(const std::pair<unsigned long long,unsigned long long> &p) const {
         return (size_t)(p.first * 0x9E3779B97F4A7C15ULL ^ p.second) ;
      }
   } ;
   for (int s=0; s<steps; s++) {
      std::vector<Node> kids ;
      std::unordered_map<std::pair<unsigned long long,unsigned long long>, int, PH> seen ;
      const auto &cur = levels.back() ;
      for (int p=0; p<(int)cur.size(); p++) {
         const Node &nd = cur[p] ;
         // cycles of nd: id, and odd count per id
         int cid[24], clen[24], nc = 0 ;
         std::fill(cid, cid + 24, -1) ;
         for (int i=0; i<24; i++)
            if (cid[i] < 0) {
               int len = 0 ;
               for (int j=i; cid[j]<0; j=nd.orb[j]) {
                  cid[j] = nc ;
                  len++ ;
               }
               clen[nc++] = len ;
            }
         int mv[24], m = 0 ;
         for (int i=0; i<24; i++)
            if (nd.orb[i] != i)
               mv[m++] = i ;
         uchar o2[24] ;
         std::copy(nd.orb.begin(), nd.orb.end(), o2) ;
         for (int i=0; i<m; i++)
            for (int j=i+1; j<m; j++)
               for (int k=j+1; k<m; k++) {
                  int ci = cid[mv[i]], cj = cid[mv[j]], ck = cid[mv[k]] ;
                  // a 3-cycle across three cycles merges them: no gain
                  if (ci != cj && cj != ck && ci != ck)
                     continue ;
                  int c1 = ci, c2 = ci != cj ? cj : ck ;
                  int oddOld = (clen[c1] & 1) + (c1 != c2 ? clen[c2] & 1 : 0) ;
                  for (int o=0; o<2; o++) {
                     int a = mv[i], b = o ? mv[k] : mv[j],
                         c = o ? mv[j] : mv[k] ;
                     // content of a goes to b, b to c, c to a
                     o2[b] = nd.orb[a] ;
                     o2[c] = nd.orb[b] ;
                     o2[a] = nd.orb[c] ;
                     // odd cycles now among the touched cycles' slots
                     unsigned vis = 0 ;
                     int oddNew = 0 ;
                     for (int st : {a, b, c})
                        if (!(vis >> st & 1)) {
                           int len = 0 ;
                           for (int x=st; !(vis >> x & 1); x=o2[x]) {
                              vis |= 1u << x ;
                              len++ ;
                           }
                           oddNew += len & 1 ;
                        }
                     bool useful = oddNew == oddOld + 2 ;
                     o2[a] = nd.orb[a] ;
                     o2[b] = nd.orb[b] ;
                     o2[c] = nd.orb[c] ;
                     if (!useful)
                        continue ;
                     int idx = cycleIndex(a, b, c) ;
                     int bestR = -1, bestC = 1 << 30 ;
                     Tail bestT ;
                     for (int r=0; r<(int)R[idx].size(); r++) {
                        Tail t = nd.tail ;
                        int cst = nd.cost ;
                        for (auto &lt : R[idx][r].turns)
                           cst += t.add(lt) ;
                        if (cst < bestC) {
                           bestC = cst ;
                           bestR = r ;
                           bestT = t ;
                        }
                     }
                     Node g ;
                     g.orb = nd.orb ;
                     g.orb[b] = nd.orb[a] ;
                     g.orb[c] = nd.orb[b] ;
                     g.orb[a] = nd.orb[c] ;
                     g.tail = bestT ;
                     g.cost = bestC ;
                     g.parent = p ;
                     g.idx = idx ;
                     g.real = bestR ;
                     auto kk = key(g.orb) ;
                     auto it = seen.find(kk) ;
                     if (it == seen.end()) {
                        seen.emplace(kk, (int)kids.size()) ;
                        kids.push_back(g) ;
                     } else if (g.cost < kids[it->second].cost)
                        kids[it->second] = g ;
                  }
               }
      }
      if (kids.empty())
         error("! leftover planner found no useful 3-cycle") ;
      if ((int)kids.size() > bw) {
         std::nth_element(kids.begin(), kids.begin() + bw, kids.end(),
                          [](const Node &u, const Node &v) {
                             return u.cost < v.cost ; }) ;
         kids.resize(bw) ;
      }
      levels.push_back(kids) ;
   }
   const auto &last = levels.back() ;
   int bi = 0 ;
   for (int i=1; i<(int)last.size(); i++)
      if (last[i].cost < last[bi].cost)
         bi = i ;
   if (out) {
      std::vector<std::pair<int,int>> path ;
      for (int l=(int)levels.size()-1, i=bi; l>0; l--) {
         const Node &nd = levels[l][i] ;
         path.push_back({nd.idx, nd.real}) ;
         i = nd.parent ;
      }
      out->clear() ;
      for (auto it=path.rbegin(); it!=path.rend(); ++it) {
         const auto &tk = R[it->first][it->second].toks ;
         out->insert(out->end(), tk.begin(), tk.end()) ;
      }
   }
   return last[bi].cost ;
}

// ---- mirror pairs: orbits (r, c) and (c, r) together ----
//
// A commutator of slices at depths r and c acts on both orbits (r, c)
// and (c, r).  The pair library holds commutators that make a 3-cycle
// on each and change nothing else; one of them advances both orbits
// for the price of one.  The planner works on colours: a 3-cycle is
// useful for an orbit if it lowers the fewest 3-cycles its colours
// need (about 18% of all 3-cycles are, against about 1% for one fixed
// target permutation).

namespace {
// Fewest 3-cycles for colour orbit x (relative to ref), memoized on the
// colour graph G[ref colour * 6 + sticker colour] via a Zobrist hash.
struct ColourCost {
   unsigned long long Z[36][25] ;
   std::unordered_map<unsigned long long, int> memo ;
   ColourCost() {
      std::mt19937_64 g(271828) ;
      for (auto &row : Z)
         for (auto &z : row)
            z = g() ;
   }
   // (24 - fixed - most odd cycles) / 2: a decomposition with an odd
   // number of even cycles is fixed at no cost by merging one even
   // cycle into a neighbour (each of its colours has three more
   // stickers, on other cycles or fixed), odd + even being odd.
   static int fromGraph(const std::array<uchar,36> &G) {
      ColGraph g{} ;
      int fixed = 0 ;
      for (int a=0; a<6; a++)
         for (int b=0; b<6; b++)
            if (a == b)
               fixed += G[a*6+b] ;
            else
               g[a*6+b] = G[a*6+b] ;
      return (24 - fixed - maxOdd(g)) / 2 ;
   }
   // Most odd cycles in a decomposition of g into simple cycles:
   // branch on the cycles through its first edge, memoized on g packed
   // into 3 bits an edge.
   struct Cyc { unsigned mask ; int len ; std::array<uchar,6> e ; } ;
   static const std::vector<std::vector<Cyc>> &cyclesByEdge() {
      static std::vector<std::vector<Cyc>> by ;
      if (by.empty()) {
         by.resize(36) ;
         for (auto &c : simpleCycles()) {
            Cyc y ;
            y.mask = 0 ;
            y.len = (int)c.size() ;
            for (int t=0; t<y.len; t++) {
               int e = c[t] * 6 + c[(t + 1) % y.len] ;
               y.e[t] = (uchar)e ;
               y.mask |= 1u << (e - e / 7 - 1 + (e % 7 == 0)) ;
            }
            for (int t=0; t<y.len; t++)
               by[y.e[t]].push_back(y) ;
         }
         // odd cycles first, shortest first, for the bound
         for (auto &v : by)
            std::stable_sort(v.begin(), v.end(),
                             [](const Cyc &a, const Cyc &b) {
                                int ka = (a.len & 1) ? a.len : 10 + a.len ;
                                int kb = (b.len & 1) ? b.len : 10 + b.len ;
                                return ka < kb ; }) ;
      }
      return by ;
   }
   // odd cycles in e edges: at most e / 3, and of the parity of e
   static int oddBound(int e) {
      int k = e / 3 ;
      return ((k ^ e) & 1) ? k - 1 : k ;
   }
   // Is there a decomposition of g (diagonal ignored) with at least T
   // odd cycles?  Memoized bounds on the most per graph.
   struct KH {
      size_t operator()(const std::pair<unsigned long long,
                                        unsigned long long> &k) const {
         return (size_t)(k.first * 0x9E3779B97F4A7C15ULL ^ k.second) ;
      }
   } ;
   typedef std::unordered_map<std::pair<unsigned long long,
                                        unsigned long long>,
                              std::pair<int,int>, KH> BoundMemo ;
   static BoundMemo &boundMemo() {
      static BoundMemo m ;
      if (m.size() > (1u << 22))
         m.clear() ;   // bounded memory
      return m ;
   }
   // packed-key field of off-diagonal edge e: word (0 lo, 1 hi), shift
   static void field(int e, int &word, int &shift) {
      int b = e - e / 7 - 1 ;
      word = b >= 20 ;
      shift = 3 * (b < 20 ? 19 - b : 29 - b) ;
   }
   static bool atLeast(std::array<uchar,36> &g, int T) {
      BoundMemo &memo = boundMemo() ;
      unsigned long long lo = 0, hi = 0 ;
      unsigned support = 0 ;
      int first = -1, bit = 0, edges = 0 ;
      for (int e=0; e<36; e++) {
         if (e % 7 == 0)
            continue ;
         edges += g[e] ;
         if (g[e]) {
            support |= 1u << bit ;
            if (first < 0)
               first = e ;
         }
         if (bit < 20)
            lo = lo << 3 | g[e] ;
         else
            hi = hi << 3 | g[e] ;
         bit++ ;
      }
      if (first < 0)
         return T <= 0 ;
      if (oddBound(edges) < T)
         return false ;
      auto key = std::make_pair(lo, hi) ;
      auto it = memo.find(key) ;
      if (it == memo.end())
         it = memo.emplace(key, std::make_pair(-1, oddBound(edges))).first ;
      if (it->second.first >= T)
         return true ;
      if (it->second.second < T)
         return false ;
      bool ok = false ;
      for (auto &c : cyclesByEdge()[first]) {
         if ((c.mask & support) != c.mask)
            continue ;
         int need = T - (c.len & 1) ;
         if (oddBound(edges - c.len) < need)
            continue ;
         for (int t=0; t<c.len; t++)
            g[c.e[t]]-- ;
         ok = atLeast(g, need) ;
         for (int t=0; t<c.len; t++)
            g[c.e[t]]++ ;
         if (ok)
            break ;
      }
      auto &b = memo[key] ;
      if (ok)
         b.first = std::max(b.first, T) ;
      else
         b.second = std::min(b.second, T - 1) ;
      return ok ;
   }
   static int maxOdd(ColGraph &g) {
      struct KH {
         size_t operator()(const std::pair<unsigned long long,
                                           unsigned long long> &k) const {
            return (size_t)(k.first * 0x9E3779B97F4A7C15ULL ^ k.second) ;
         }
      } ;
      static std::unordered_map<std::pair<unsigned long long,
                                          unsigned long long>, int, KH> memo ;
      unsigned long long lo = 0, hi = 0 ;
      unsigned support = 0 ;
      int first = -1, bit = 0, edges = 0 ;
      for (int e=0; e<36; e++) {
         if (e % 7 == 0)
            continue ;
         edges += g[e] ;
         if (g[e]) {
            support |= 1u << bit ;
            if (first < 0)
               first = e ;
         }
         if (bit < 20)
            lo = lo << 3 | g[e] ;
         else
            hi = hi << 3 | g[e] ;
         bit++ ;
      }
      if (first < 0)
         return 0 ;
      auto key = std::make_pair(lo, hi) ;
      auto it = memo.find(key) ;
      if (it != memo.end())
         return it->second ;
      // a cycle with the rest can give at most oddBound(edges - len)
      // more
      int best = -1 ;
      for (auto &c : cyclesByEdge()[first]) {
         if ((c.mask & support) != c.mask)
            continue ;
         if ((c.len & 1) + oddBound(edges - c.len) <= best)
            continue ;
         for (int t=0; t<c.len; t++)
            g[c.e[t]]-- ;
         int v = maxOdd(g) + (c.len & 1) ;
         for (int t=0; t<c.len; t++)
            g[c.e[t]]++ ;
         best = std::max(best, v) ;
      }
      memo.emplace(key, best) ;
      return best ;
   }
   static int fromGraphSlow(const std::array<uchar,36> &G) {
      xorbit x, ref ;
      oclear(ref) ;
      int k[6] = {0, 0, 0, 0, 0, 0} ;
      for (int a=0; a<6; a++)
         for (int b=0; b<6; b++)
            for (int t=0; t<G[a*6+b]; t++)
               x.a[a*4 + k[a]++] = (uchar)b ;
      return cycleCost(LeftoverSolver::planTarget(x, ref)) ;
   }
   int get(const std::array<uchar,36> &G, unsigned long long h) {
      auto it = memo.find(h) ;
      if (it != memo.end())
         return it->second ;
      int v = fromGraph(G) ;
      memo.emplace(h, v) ;
      return v ;
   }
   // h of x, and use[i] = 1 for each 3-cycle i that lowers it
   // A colour orbit prepared for usefulness tests of 3-cycles.
   struct Ctx {
      xorbit x, ref ;
      std::array<uchar,36> G ;
      int e[24], fixed0, h ;
      unsigned long long key[2] ;
      signed char st[4048] ;   // -1 unknown, else 0 / 1
   } ;
   int prepare(Ctx &c, const xorbit &x, const xorbit &ref) {
      c.x = x ;
      c.ref = ref ;
      c.G.fill(0) ;
      for (int i=0; i<24; i++) {
         c.e[i] = ref.a[i] * 6 + x.a[i] ;
         c.G[c.e[i]]++ ;
      }
      unsigned long long h0 = 0 ;
      for (int i=0; i<36; i++)
         h0 ^= Z[i][c.G[i]] ;
      c.h = get(c.G, h0) ;
      c.key[0] = c.key[1] = 0 ;
      for (int e=0; e<36; e++)
         if (e % 7) {
            int w, sh ;
            field(e, w, sh) ;
            c.key[w] |= (unsigned long long)c.G[e] << sh ;
         }
      c.fixed0 = 0 ;
      for (int k=0; k<36; k+=7)
         c.fixed0 += c.G[k] ;
      std::fill(c.st, c.st + 4048, c.h ? -1 : 0) ;
      return c.h ;
   }
   // does 3-cycle idx lower h (to h - 1)?
   bool test(Ctx &c, int idx) {
      if (c.st[idx] >= 0)
         return c.st[idx] ;
      int a, b, d ;
      cycleTriple(idx, a, b, d) ;
      // content of a goes to b, b to d, d to a
      int rem[3] = {c.e[a], c.e[b], c.e[d]} ;
      int add[3] = {c.ref.a[b] * 6 + c.x.a[a],
                    c.ref.a[d] * 6 + c.x.a[b],
                    c.ref.a[a] * 6 + c.x.a[d]} ;
      unsigned long long k2[2] = {c.key[0], c.key[1]} ;
      int fixed = c.fixed0 ;
      for (int t=0; t<3; t++)
         for (int sgn=0; sgn<2; sgn++) {
            int e = sgn ? add[t] : rem[t] ;
            if (sgn)
               c.G[e]++ ;
            else
               c.G[e]-- ;
            if (e % 7 == 0)
               fixed += sgn ? 1 : -1 ;
            else {
               int w, sh ;
               field(e, w, sh) ;
               if (sgn)
                  k2[w] += 1ULL << sh ;
               else
                  k2[w] -= 1ULL << sh ;
            }
         }
      // useful iff (24 - fixed - most odd) / 2 drops to h - 1
      int T = 24 - fixed - 2 * (c.h - 1) ;
      BoundMemo &memo = boundMemo() ;
      auto it = memo.find(std::make_pair(k2[0], k2[1])) ;
      bool ok ;
      if (it != memo.end() && it->second.first >= T)
         ok = true ;
      else if (it != memo.end() && it->second.second < T)
         ok = false ;
      else
         ok = atLeast(c.G, T) ;
      for (int t=0; t<3; t++) {
         c.G[add[t]]-- ;
         c.G[rem[t]]++ ;
      }
      c.st[idx] = ok ;
      return ok ;
   }
} ;

ColourCost &colourCost() {
   static ColourCost c ;
   return c ;
}

void apply3(xorbit &x, int idx) {
   int a, b, c ;
   cycleTriple(idx, a, b, c) ;
   uchar t = x.a[c] ;
   x.a[c] = x.a[b] ;
   x.a[b] = x.a[a] ;
   x.a[a] = t ;
}
}

int LeftoverSolver::colourCostForTest(const xorbit &x, const xorbit &ref) {
   std::array<uchar,36> G{} ;
   for (int i=0; i<24; i++)
      G[ref.a[i] * 6 + x.a[i]]++ ;
   return ColourCost::fromGraph(G) ;
}

// Effect of tokens on the pair probe: the 3-cycles (or -1: none) on
// orbits (2, 3) and (3, 2); false unless nothing else moved and each
// is a 3-cycle or nothing.
static bool pairEffect(xcube &cb, const xcube &fresh, const LibType &T,
                       const std::vector<Tok> &toks, int &i0, int &i1) {
   cb = fresh ;
   applyToks(cb, T, toks) ;
   for (int f=0; f<6; f++)
      if (cb.ccs[f] != f)
         return false ;
   i0 = i1 = -1 ;
   for (int r=2; r<=cb.My+1; r++)
      for (int c=2; c<=cb.Mx+1; c++) {
         xorbit x = cb.getorbit(r, c) ;
         int moved = 0 ;
         for (int j=0; j<24; j++)
            moved += x.a[j] != j ;
         bool tgt = (r == 2 && c == 3) || (r == 3 && c == 2) ;
         if (!tgt) {
            if (moved)
               return false ;
            continue ;
         }
         if (moved == 0)
            continue ;
         if (moved != 3)
            return false ;
         P24 P ;
         for (int j=0; j<24; j++)
            P[x.a[j]] = (uchar)j ;
         int t1 = -1 ;
         for (int j=0; j<24 && t1<0; j++)
            if (P[j] != j)
               t1 = j ;
         if (P[P[P[t1]]] != t1)
            return false ;
         (r == 2 ? i0 : i1) = cycleIndex(t1, P[t1], P[P[t1]]) ;
      }
   return i0 >= 0 && i1 >= 0 ;
}

// The pair library: for each pair of 3-cycles reachable by a
// commutator [P, Y W Y'] or [Y W Y', P] (Y: up to two outer turns) or
// one conjugate of one, the shortest, if at most PAIRMAX tokens.
void LeftoverSolver::buildPairs() {
   const int PAIRMAX = 14 ;
   const LibType &T = TYPES[0] ;
   std::vector<Tok> slices, outers, conj ;
   for (int f=0; f<6; f++) {
      for (int d : {2, 3})
         for (int q : {1, 3})
            slices.push_back({f, d, q}) ;
      for (int q=1; q<=3; q++)
         outers.push_back({f, 1, q}) ;
   }
   conj = outers ;
   for (int f=0; f<6; f++)
      for (int d : {2, 3})
         for (int q=1; q<=3; q++)
            conj.push_back({f, d, q}) ;
   xcube cb(T.n, 'U') ;
   const xcube fresh(T.n, 'U') ;
   std::unordered_map<int, std::vector<Tok>> best ;
   std::vector<std::vector<Tok>> base ;
   auto rec = [&](const std::vector<Tok> &t, bool keep) {
      int i0, i1 ;
      if ((int)t.size() > PAIRMAX || !pairEffect(cb, fresh, T, t, i0, i1))
         return ;
      int key = i0 * 4048 + i1 ;
      auto it = best.find(key) ;
      if (it == best.end() || it->second.size() > t.size()) {
         best[key] = t ;
         if (keep)
            base.push_back(t) ;
      }
   } ;
   std::vector<std::vector<Tok>> Ys = {{}} ;
   for (auto &o : outers)
      Ys.push_back({o}) ;
   for (auto &a : outers)
      for (auto &b : outers)
         if (AXIS[a.f] != AXIS[b.f])
            Ys.push_back({a, b}) ;
   for (auto &P : slices)
      for (auto &Y : Ys)
         for (auto &W : slices) {
            if (Y.empty() && AXIS[P.f] == AXIS[W.f])
               continue ;
            std::vector<Tok> Q = Y ;
            Q.push_back(W) ;
            auto Yi = invert(Y) ;
            Q.insert(Q.end(), Yi.begin(), Yi.end()) ;
            std::vector<Tok> Pv = {P} ;
            for (int order=0; order<2; order++) {
               const std::vector<Tok> &A = order ? Q : Pv ;
               const std::vector<Tok> &B = order ? Pv : Q ;
               std::vector<Tok> c = A ;
               c.insert(c.end(), B.begin(), B.end()) ;
               auto Ai = invert(A), Bi = invert(B) ;
               c.insert(c.end(), Ai.begin(), Ai.end()) ;
               c.insert(c.end(), Bi.begin(), Bi.end()) ;
               rec(c, true) ;
            }
         }
   for (auto &t : base)
      for (auto &X : conj) {
         if (X.f == t[0].f && X.d == t[0].d)
            continue ;
         std::vector<Tok> u = {X} ;
         u.insert(u.end(), t.begin(), t.end()) ;
         u.push_back({X.f, X.d, (4 - X.q) % 4}) ;
         rec(u, false) ;
      }
   pairs.clear() ;
   for (auto &kv : best) {
      PairAlg p ;
      p.i0 = kv.first / 4048 ;
      p.i1 = kv.first % 4048 ;
      p.toks = kv.second ;
      for (auto &t : p.toks)
         p.turns.push_back(layerTurn(T, t)) ;
      pairs.push_back(p) ;
   }
   std::sort(pairs.begin(), pairs.end(),
             [](const PairAlg &a, const PairAlg &b) {
                return a.toks.size() != b.toks.size()
                       ? a.toks.size() < b.toks.size()
                       : a.i0 * 4048 + a.i1 < b.i0 * 4048 + b.i1 ; }) ;

}

// 3-cycles that lower (24 - odd cycles) / 2 for target orb (slots
// content goes to), via the cycle structure.
static std::vector<int> permUseful(const std::vector<int> &orb) {
   std::vector<int> out ;
   int cid[24], clen[24], nc = 0 ;
   std::fill(cid, cid + 24, -1) ;
   for (int i=0; i<24; i++)
      if (cid[i] < 0) {
         int len = 0 ;
         for (int j=i; cid[j]<0; j=orb[j]) {
            cid[j] = nc ;
            len++ ;
         }
         clen[nc++] = len ;
      }
   int mv[24], m = 0 ;
   for (int i=0; i<24; i++)
      if (orb[i] != i)
         mv[m++] = i ;
   uchar o2[24] ;
   for (int i=0; i<24; i++)
      o2[i] = (uchar)orb[i] ;
   for (int i=0; i<m; i++)
      for (int j=i+1; j<m; j++)
         for (int k=j+1; k<m; k++) {
            int ci = cid[mv[i]], cj = cid[mv[j]], ck = cid[mv[k]] ;
            if (ci != cj && cj != ck && ci != ck)
               continue ;
            int c1 = ci, c2 = ci != cj ? cj : ck ;
            int oddOld = (clen[c1] & 1) + (c1 != c2 ? clen[c2] & 1 : 0) ;
            for (int o=0; o<2; o++) {
               int a = mv[i], b = o ? mv[k] : mv[j], c = o ? mv[j] : mv[k] ;
               o2[b] = (uchar)orb[a] ;
               o2[c] = (uchar)orb[b] ;
               o2[a] = (uchar)orb[c] ;
               unsigned vis = 0 ;
               int oddNew = 0 ;
               for (int st : {a, b, c})
                  if (!(vis >> st & 1)) {
                     int len = 0 ;
                     for (int x=st; !(vis >> x & 1); x=o2[x]) {
                        vis |= 1u << x ;
                        len++ ;
                     }
                     oddNew += len & 1 ;
                  }
               o2[a] = (uchar)orb[a] ;
               o2[b] = (uchar)orb[b] ;
               o2[c] = (uchar)orb[c] ;
               if (oddNew == oddOld + 2)
                  out.push_back(cycleIndex(a, b, c)) ;
            }
         }
   return out ;
}

// Beam over the joint colour state of a mirror pair, in levels of the
// 3-cycles still needed (h0 + h1); a step is a pair commutator (both
// orbits advance) or a single realisation (one does).
int LeftoverSolver::planPair(const xorbit &x0, const xorbit &x1,
                             const xorbit &ref, int bw,
                             std::vector<Tok> *out) const {
   struct Node {
      xorbit x[2] ;
      Tail tail ;
      int cost, ph, parent, kind, a, b ; // kind 0 pair (a), 1/2 single
   } ;
   const int PSLACK = 4 ;
   ColourCost &cc = colourCost() ;
   static ColourCost::Ctx c0, c1 ;
   int H0 = cc.prepare(c0, x0, ref) + cc.prepare(c1, x1, ref) ;
   std::vector<std::vector<Node>> lev(H0 + 1) ;
   Node root ;
   root.x[0] = x0 ;
   root.x[1] = x1 ;
   root.cost = 0 ;
   root.ph = root.parent = root.kind = root.a = root.b = -1 ;
   lev[H0].push_back(root) ;
   auto keyOf = [](const Node &n) {
      return std::string((const char *)n.x[0].a, 24) +
             std::string((const char *)n.x[1].a, 24) ;
   } ;
   for (int H=H0; H>0; H--) {
      auto &L = lev[H] ;
      if (L.empty())
         continue ;
      // dedupe, then keep the bw cheapest
      std::sort(L.begin(), L.end(), [](const Node &p, const Node &q) {
         return p.cost < q.cost ; }) ;
      {
         std::unordered_map<std::string, int> seen ;
         std::vector<Node> K ;
         for (auto &n : L) {
            if ((int)K.size() >= bw)
               break ;
            if (seen.emplace(keyOf(n), 1).second)
               K.push_back(n) ;
         }
         L.swap(K) ;
      }
      for (int p=0; p<(int)L.size(); p++) {
         const Node nd = L[p] ;
         int h0 = cc.prepare(c0, nd.x[0], ref) ;
         int h1 = cc.prepare(c1, nd.x[1], ref) ;
         auto push = [&](int kind, int a, int b, const Tail &t, int cost) {
            Node g ;
            g.x[0] = nd.x[0] ;
            g.x[1] = nd.x[1] ;
            if (kind == 0) {
               apply3(g.x[0], pairs[a].i0) ;
               apply3(g.x[1], pairs[a].i1) ;
            } else
               apply3(g.x[kind-1], a) ;
            g.tail = t ;
            g.cost = cost ;
            g.ph = H ;
            g.parent = p ;
            g.kind = kind ;
            g.a = a ;
            g.b = b ;
            lev[H - (kind == 0 ? 2 : 1)].push_back(g) ;
         } ;
         // pair commutators, shortest first, up to PSLACK tokens past
         // the first that both orbits can use
         int npair = 0, firstLen = -1 ;
         if (h0 && h1)
            for (int k=0; k<(int)pairs.size(); k++) {
               const PairAlg &pa = pairs[k] ;
               int len = (int)pa.toks.size() ;
               if (firstLen >= 0 && len > firstLen + PSLACK)
                  break ;
               if (!cc.test(c0, pa.i0) || !cc.test(c1, pa.i1))
                  continue ;
               if (firstLen < 0)
                  firstLen = len ;
               Tail t = nd.tail ;
               int cost = nd.cost ;
               for (auto &lt : pa.turns)
                  cost += t.add(lt) ;
               push(0, k, 0, t, cost) ;
               npair++ ;
            }
         // single realisations only when no pair commutator applies
         for (int side=0; side<2; side++) {
            if (!(side ? h1 : h0) || npair)
               continue ;
            auto cand = permUseful(planTarget(nd.x[side], ref)) ;
            const auto &R = reals[side] ;
            for (int idx : cand) {
               int bestR = -1, bestC = 1 << 30 ;
               Tail bestT ;
               for (int r=0; r<(int)R[idx].size(); r++) {
                  Tail t = nd.tail ;
                  int cost = nd.cost ;
                  for (auto &lt : R[idx][r].turns)
                     cost += t.add(lt) ;
                  if (cost < bestC) {
                     bestC = cost ;
                     bestR = r ;
                     bestT = t ;
                  }
               }
               push(side + 1, idx, bestR, bestT, bestC) ;
            }
         }
      }
      // the parent level is final now; keep it for the path
      // (children point into L by index)
      if (H >= 2 && (int)lev[H-2].size() > 64 * bw) {
         auto &M = lev[H-2] ;
         std::nth_element(M.begin(), M.begin() + 64 * bw, M.end(),
                          [](const Node &p, const Node &q) {
                             return p.cost < q.cost ; }) ;
         M.resize(64 * bw) ;
      }
      if ((int)lev[H-1].size() > 64 * bw) {
         auto &M = lev[H-1] ;
         std::nth_element(M.begin(), M.begin() + 64 * bw, M.end(),
                          [](const Node &p, const Node &q) {
                             return p.cost < q.cost ; }) ;
         M.resize(64 * bw) ;
      }
   }
   auto &F = lev[0] ;
   if (F.empty())
      error("! pair planner found no plan") ;
   int bi = 0 ;
   for (int i=1; i<(int)F.size(); i++)
      if (F[i].cost < F[bi].cost)
         bi = i ;
   if (out) {
      std::vector<const Node *> path ;
      for (const Node *n = &F[bi]; n->ph >= 0; n = &lev[n->ph][n->parent])
         path.push_back(n) ;
      out->clear() ;
      for (auto it=path.rbegin(); it!=path.rend(); ++it) {
         const Node &n = **it ;
         const auto &tk = n.kind == 0 ? pairs[n.a].toks
                                      : reals[n.kind-1][n.a][n.b].toks ;
         out->insert(out->end(), tk.begin(), tk.end()) ;
      }
   }
   return F[bi].cost ;
}

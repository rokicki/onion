// gullicube's centre solver as the inner-subcube solver (see gulli.h).
// gullicube's sources are compiled here, unmodified, inside namespace
// gulli (one translation unit), so its copy of brobdicube's xcube does
// not clash with ours; the standard headers come first, outside it.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <climits>
#include <cmath>
#include <csignal>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <sys/resource.h>
#include <unistd.h>
#if defined(__APPLE__)
#include <libproc.h>
#include <mach/mach_time.h>
#endif

namespace gulli {
#include "brob/util.cpp"
#include "brob/xcube.cpp"
#include "brob/cornersolver.cpp"
#include "brob/wingsolver.cpp"
#include "brob/facelets.cpp"
// full/brobglue.cpp, with std::chrono spelled out (inside this
// namespace its duration() would hide std::chrono::duration)
int alwaysinmem = 1 ;
ll cancellations = 0 ;
ll runningmovecount = 0 ;
int writemoves = 0 ;
std::vector<mv> curblock ;
ll wingmoves = 0 ;
ll blocks = 0 ;
void sendblock() { curblock.clear() ; }
static double walltime() {
   return std::chrono::duration_cast<std::chrono::duration<double>>(
      std::chrono::steady_clock::now().time_since_epoch()).count() ;
}
double duration() {
   static double last = walltime() ;
   double t = walltime(), r = t - last ;
   last = t ;
   return r ;
}
#include "full/gullicube.cpp"
}   // namespace gulli

#include "gulli.h"
#include <random>

struct GulliInner::Impl {
   gulli::Opts o ;
   gulli::Res R ;
} ;

GulliInner::GulliInner() {}
GulliInner::~GulliInner() {}

bool GulliInner::load(const std::string &dataDir, bool odd_, int width_,
                      std::string &err) {
   odd = odd_ ;
   width = width_ ;
   tStart = gulli::walltime() ;
   impl = std::make_unique<Impl>() ;
   auto &o = impl->o ;
   o.dataDir = dataDir.empty() || dataDir.back() == '/' ? dataDir
                                                       : dataDir + "/" ;
   o.N = odd ? 9 : 8 ;          // only the parity matters to load()
   o.threads = 1 ;
   o.width = width ;
   o.timeBudget = 0 ;
   gulli::gMergeThreads = 1 ;
   if (!impl->R.load(o)) {
      err = "cannot load gullicube data from " + o.dataDir ;
      return false ;
   }
   impl->R.setSeed(12345) ;
   return true ;
}

// Solve the centres of m-cube `cube` (wings, corners solved); returns
// the moves (m-cube depths).
static std::vector<gulli::mv> solveM(GulliInner::Impl &I, gulli::xcube &cube,
                                     int width, long &merged) {
   auto &o = I.o ;
   o.N = cube.Mx + cube.My + 2 ;
   gulli::EdgesOut E ;
   E.cube = cube ;
   E.ok = true ;
   std::vector<gulli::PairSol> pj ;
   long retries = 0, fallback = 0 ;
   if (!gulli::solvePairs(I.R, o, E.cube, width, nullptr, pj, retries,
                          fallback))
      error("! gullicube: pair solve failed") ;
   gulli::Result r = gulli::finishCentres(I.R, o, E, pj, width, nullptr,
                                          true, 0) ;
   if (!r.ok)
      error("! gullicube: centre solve failed") ;
   merged = r.pairs + r.diagmid ;
   return r.moves ;
}

void GulliInner::solve(Centres &cen, MoveSink &sink, int n,
                       const std::vector<int> &rows, const xorbit &ref) {
   // rows lo..hi (contiguous): the inner subcube (hi = n/2) or a band's
   // same-band square.  An even-loaded solver on an odd cube leaves the
   // middle line alone (the onion solved it).
   int lo = rows.front(), H = n / 2, k = (int)rows.size() ;
   if (rows.back() != lo + k - 1)
      error("! gullicube: rows not contiguous") ;
   if (odd && !(n & 1))
      error("! gullicube loaded for the other parity") ;
   bool oddn = odd ;
   int mid = oddn ? H + 1 : 0 ;
   // colour -> face whose reference colour it is
   int face[6] ;
   for (int f=0; f<6; f++)
      face[ref.a[4 * f]] = f ;
   gulli::xcube cube(k + (oddn ? 1 : 0), k, 'C') ;
   auto put = [&](int r, int c) {
      xorbit x = cen.get(r, c) ;
      uint8_t v[24] ;
      for (int i=0; i<24; i++)
         v[i] = (uint8_t)face[x.a[i]] ;
      // gullicube orbit (x, y) is our (y + 1, x + 1), shifted to the
      // m-cube
      gulli::writeOrbit(cube, c == mid ? k + 1 : c - lo + 1, r - lo + 1, v) ;
   } ;
   for (int r : rows) {
      for (int c : rows)
         put(r, c) ;
      if (mid)
         put(r, mid) ;
   }
   long merged = 0 ;
   std::vector<gulli::mv> mv ;
   if (width > 0) {
      mv = solveM(*impl, cube, width, merged) ;
      lastWidth = width ;
   } else {
      // gullicube's time budget: solves at widths 1, 2, 4, ... while
      // they use about 10% of the budget, then one run at the widest
      // width its calibrated time curve (scaled by the last probe)
      // predicts to fit 85% of what is left; the best solve wins.
      // Probe times are divided by PAR, the speedup of gullicube's
      // threads, so the widths are gullicube's (this single-threaded
      // solve then takes about PAR times as long).
      const double PAR = 3 ;
      double target = budget > 0 ? budget : 10.0 + 50.0 * n / 1024.0 ;
      double solveBudget = std::max(0.0, target - (gulli::walltime() -
                                                    tStart)) ;
      int m = 2 * k + (oddn ? 3 : 2) ;
      std::vector<std::pair<int, double>> probes ;
      long best = -1 ;
      auto runAt = [&](int w) {
         gulli::xcube c = cube ;
         double t0 = gulli::walltime() ;
         long mg = 0 ;
         auto v = solveM(*impl, c, w, mg) ;
         probes.push_back({w, (gulli::walltime() - t0) / PAR}) ;
         if (best < 0 || mg < best) {
            best = mg ;
            mv.swap(v) ;
            lastWidth = w ;
         }
      } ;
      auto predict = [&](int w) {
         auto [w1, t1] = probes.back() ;
         return gulli::calTime(m, w) * (t1 / gulli::calTime(m, w1)) ;
      } ;
      double tp0 = gulli::walltime() ;
      int w = 1 ;
      runAt(w) ;
      while (w < (1 << 16) &&
             (gulli::walltime() - tp0) / PAR + predict(2 * w) <=
                0.1 * solveBudget) {
         w *= 2 ;
         runAt(w) ;
      }
      double left = target - (gulli::walltime() - tStart) ;
      int lo2 = w, hi2 = 1 << 16 ;
      while (lo2 < hi2) {
         int md = lo2 + (hi2 - lo2 + 1) / 2 ;
         if (predict(md) <= 0.85 * left)
            lo2 = md ;
         else
            hi2 = md - 1 ;
      }
      if (lo2 > w)
         runAt(lo2) ;
      finalWidth = lo2 > w ? lo2 : w ;
      merged = best ;
      std::cout << "gullicube inner: probes to width " << w
                << ", final width " << finalWidth << ", best width "
                << lastWidth << " (" << best << " moves; budget "
                << target << "s)" << std::endl ;
   }
   // gullicube may count a layer from the far face (depth up to m):
   // normalise on the m-cube first, then shift the slices (the m-cube's
   // middle layer is the cube's)
   const int m = 2 * k + (oddn ? 3 : 2) ;
   for (auto &x : mv) {
      ::mv y = normalize({x.dep, (short)x.face, (short)x.twist}, m) ;
      int d = y.dep == 1 ? 1 : y.dep == k + 2 ? H + 1 : y.dep + lo - 2 ;
      sink.move(y.face, d, y.twist) ;
   }
}

void GulliInner::startClock(bool first) {
   if (!first)
      tStart = gulli::walltime() ;
}

long GulliInner::sample(int k, unsigned long long seed) {
   int width = this->width > 0 ? this->width : 16 ;
   gulli::xcube cube(k + (odd ? 1 : 0), k, 'C') ;
   std::mt19937_64 rng(seed) ;
   for (auto &row : cube.rows)
      for (auto &xo : row)
         std::shuffle(xo.a, xo.a + 24, rng) ;
   long merged = 0 ;
   solveM(*impl, cube, width, merged) ;
   return merged ;
}

// Average moves for k depths: sampled at k = 1, 2, 3, 4, 6, 8, 12, 16,
// 24, ... (a few cubes each, cached), linear in the orbit count between.
double GulliInner::cost(int k, bool oddc, bool worst) {
   if (worst || oddc != odd)
      return 1e30 ;
   // (sampled at width 16 when the width comes from the time budget;
   // to do: costs at the budget's widths)
   const int ew = width > 0 ? width : 16 ;
   if (!costsRead) {
      costsRead = true ;
      std::ifstream in(costFile) ;
      int kk, w ;
      double v ;
      while (in >> kk >> w >> v)
         if (w == ew)
            costs[kk] = v ;
   }
   auto orbits = [&](int kk) { return (double)kk * (kk + (odd ? 1 : 0)) ; } ;
   auto at = [&](int kk) {
      auto it = costs.find(kk) ;
      if (it != costs.end())
         return it->second ;
      int reps = kk <= 8 ? 8 : kk <= 32 ? 3 : 1 ;
      double s = 0 ;
      for (int i=0; i<reps; i++)
         s += (double)sample(kk, 1000 * kk + i) ;
      double v = s / reps ;
      costs[kk] = v ;
      if (!costFile.empty()) {
         std::ofstream out(costFile, std::ios::app) ;
         out << kk << " " << ew << " " << v << "\n" ;
      }
      return v ;
   } ;
   // Beyond k = 128 the cost per orbit is flat (24.1, 24.0, 24.0 at
   // k = 64, 96, 128, width 16), so extrapolate rather than sample
   // cubes of 260+ layers.
   const int KMAX = 128 ;
   if (k > KMAX)
      return orbits(k) * at(KMAX) / orbits(KMAX) ;
   std::vector<int> grid = {1, 2, 3, 4} ;
   for (int g=6; grid.back() < k; ) {
      grid.push_back(g) ;
      g = g % 3 == 0 ? g / 3 * 4 : g / 2 * 3 ;   // 6 8 12 16 24 32 ...
   }
   for (size_t i=0; i<grid.size(); i++)
      if (grid[i] == k)
         return at(k) ;
   size_t j = 1 ;
   while (grid[j] < k)
      j++ ;
   int a = grid[j-1], b = grid[j] ;
   double pa = at(a) / orbits(a), pb = at(b) / orbits(b) ;
   double t = (double)(k - a) / (b - a) ;
   return orbits(k) * (pa + t * (pb - pa)) ;
}

std::string GulliInner::name() const {
   return "gullicube centres, width " +
          (width > 0 ? std::to_string(width) : std::string("auto (time budget)")) ;
}

// ------------------------------------------------ corners and wings
#include "xcube.h"

struct GulliEdges::Impl {
   gulli::Opts o ;
   gulli::Pool wingPool ;
   gulli::WingGens wingGens ;
   gulli::WingFinisher wingFin ;
   gulli::ClassPool wingClasses ;
   gulli::OrbitModel wingModelR ;
   gulli::WingPool minedWings, minedWingsFin ;
   gulli::WingTableBeam wingTable ;
   int threads = 1 ;
   gulli::fw::Driver fwd ;     // frame-free wings, built for fwOdd
   int fwOdd = -1 ;
} ;

GulliEdges::GulliEdges() {}
GulliEdges::~GulliEdges() {}

// The wing parts of gullicube's Res::load (with the default wing pool,
// as gullicube's main sets it).
bool GulliEdges::load(const std::string &dataDir, int threads,
                      std::string &err) {
   impl = std::make_unique<Impl>() ;
   auto &I = *impl ;
   I.o.dataDir = dataDir.empty() || dataDir.back() == '/' ? dataDir
                                                         : dataDir + "/" ;
   I.threads = std::max(1, threads) ;
   {
      gulli::ClassPool cp ;
      std::string f = I.o.data("wing3.cls") ;
      if (!cp.load(f.c_str())) {
         err = "cannot read " + f ;
         return false ;
      }
      static gulli::OrbitModel wm = gulli::wingModel() ;
      gulli::poolFromClasses(I.wingPool, cp, wm) ;
      I.wingPool.sortByCost() ;
   }
   I.wingGens.build() ;
   std::vector<std::vector<std::array<int, 3>>> seqs ;
   for (size_t a=0; a<I.wingPool.size(); a++) {
      std::vector<std::array<int, 3>> q ;
      for (auto &m : gulli::poolMoves(I.wingPool, a))
         q.push_back({m.depth > 1 ? 1 : 0, m.face, m.amt}) ;
      seqs.push_back(q) ;
   }
   I.wingFin.buildFromPool(I.wingPool, seqs) ;
   std::string wp = I.o.data("wing_d6c.cls") ;
   if (!I.wingClasses.load(wp.c_str())) {
      err = "cannot read " + wp ;
      return false ;
   }
   I.wingModelR = gulli::wingModel() ;
   gulli::loadWingPoolFromClasses(I.minedWings, I.wingClasses, I.wingModelR,
                                  I.o.wingBeamCost) ;
   gulli::loadWingPoolFromClasses(I.minedWingsFin, I.wingClasses,
                                  I.wingModelR) ;
   I.wingTable.build(I.minedWings, &I.minedWingsFin) ;
   I.wingTable.threads = 1 ;
   return true ;
}

static gulli::xcube toGulli(const xcube &cube) {
   int n = cube.n ;
   int My = (n - 2) / 2, Mx = n - 2 - My ;
   gulli::xcube gc(Mx, My, 'C') ;
   std::string err ;
   if (!gulli::xcube_from_facelets(gc, cube.tofacelets(), err))
      error(("! gullicube edges: " + err).c_str()) ;
   return gc ;
}

std::vector<mv> GulliEdges::corners(const xcube &cube) {
   gulli::xcube gc = toGulli(cube) ;
   std::vector<gulli::mv> rec ;
   gulli::g_prep_recorder = &rec ;
   std::streambuf *old = std::cout.rdbuf(nullptr) ;
   gulli::solvecorners(gc) ;
   std::cout.rdbuf(old) ;
   gulli::g_prep_recorder = nullptr ;
   std::vector<mv> out ;
   for (auto &m : rec)
      out.push_back(mv{m.dep, m.face, m.twist}) ;
   return out ;
}

std::vector<mv> GulliEdges::wings(const xcube &cube, int width) {
   auto &I = *impl ;
   gulli::xcube gc = toGulli(cube) ;
   int n = cube.n, My = (n - 2) / 2 ;
   std::vector<gulli::Perm24> st(My) ;
   bool solved = true ;
   for (int k=0; k<My; k++)
      for (int j=0; j<24; j++) {
         st[k][j] = gc.wingorbits[k].a[j] ;
         if (st[k][j] != j)
            solved = false ;
      }
   std::vector<mv> out ;
   if (solved || My == 0)
      return out ;
   auto seq = gulli::solveWingsChunked(I.wingGens, I.wingFin, n, My, st, width,
                                       1, I.threads, true, nullptr, 12345,
                                       I.minedWings.size() ? &I.wingTable
                                                           : nullptr) ;
   if (seq.empty())
      error("! gullicube edges: wing solve failed") ;
   for (auto &m : seq)
      out.push_back(mv{m.dep, m.face, m.twist}) ;
   return out ;
}

std::vector<mv> GulliEdges::freeEdges(const xcube &cube,
                                      unsigned long long seed) {
   // gullicube's runFreeEdges (src/full/gullicube.cpp), with a driver
   // of our own, single-threaded
   if (!impl)
      impl = std::make_unique<Impl>() ;
   auto &I = *impl ;
   const int n = cube.n, My = (n - 2) / 2, Mx = n - 2 - My ;
   const bool odd = n & 1 ;
   if (n < 4)
      error("! gullicube free edges: n >= 4") ;
   if (I.fwOdd != (int)odd) {
      std::streambuf *old = std::cout.rdbuf(nullptr) ;
      I.fwd = gulli::fw::Driver() ;
      I.fwd.init(1, 16, 64, odd) ;
      std::cout.rdbuf(old) ;
      I.fwOdd = odd ;
   }
   gulli::xcube gc = toGulli(cube) ;
   std::vector<gulli::mv> seq ;
   auto play = [&](gulli::mv m) {
      gulli::domove(m, gc, true) ;
      seq.push_back(m) ;
   } ;
   if (odd) {
      // the centre centres first (middle-layer turns move the middle
      // edges, the wings' reference)
      auto bad = [&] {
         int w = 0 ;
         for (int f=0; f<6; f++)
            w += gc.ccs[f] != f ;
         return w ;
      } ;
      for (int step=0; step<2 && bad(); step++) {
         int w0 = bad() ;
         bool done = false ;
         for (short f=0; f<3 && !done; f++)
            for (short tw=1; tw<4 && !done; tw++) {
               gulli::domove({Mx + 1, f, tw}, gc, true) ;
               if (bad() < w0) {
                  seq.push_back({Mx + 1, f, tw}) ;
                  done = true ;
               } else
                  gulli::domove({Mx + 1, f, (short)(4 - tw)}, gc, true) ;
            }
      }
      if (bad())
         error("! gullicube free edges: centre centres") ;
      for (int f=0; f<6; f++)
         gc.tc.centercenters[f] = f ;
   }
   std::vector<gulli::fw::P> st(My) ;
   for (int k=0; k<My; k++)
      for (int j=0; j<24; j++)
         st[k][j] = gc.wingorbits[k].a[j] ;
   auto out = I.fwd.solve(st, odd ? gulli::middleEdgePerm(gc.tc)
                                  : gulli::fw::ident(),
                          odd, odd ? 0 : gulli::cornerPermParity(gc.tc),
                          seed) ;
   if (!out.empty() && out[0].first == -2)
      error("! gullicube free edges: wing pairing failed") ;
   for (auto &pr : out)
      play({pr.first < 0 ? 1 : pr.first + 2, (short)(pr.second % 18 / 3),
            (short)(pr.second % 3 + 1)}) ;
   std::vector<gulli::mv> rec ;
   if (!gulli::solveThree(gc, odd, rec))
      error("! gullicube free edges: 3x3 solve failed") ;
   seq.insert(seq.end(), rec.begin(), rec.end()) ;
   for (int k=0; k<My; k++)
      for (int j=0; j<24; j++)
         if (gc.wingorbits[k].a[j] != j)
            error("! gullicube free edges: wings not solved") ;
   std::vector<mv> res ;
   for (auto &m : seq)
      res.push_back(normalize({m.dep, (short)m.face, (short)m.twist}, n)) ;
   return res ;
}

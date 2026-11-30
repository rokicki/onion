#include "solve.h"
#include <iostream>
#include "bands.h"
#include "corners.h"
#include "estimate.h"
#include "fastcentres.h"
#include "stickercube.h"
#include "wings.h"

void solveCube(xcube &cube, MoveSink &sink, Chain &chain,
               LeftoverSolver &left, const OnionOptions &opt,
               OnionStats &ost) {
   std::vector<Band> layout = opt.layout ;
   if (layout.empty())
      for (auto &b : makeBands(cube.n, opt.bands))
         layout.push_back({b.first, b.second, 0}) ;
   if (freeEdgesPlan(cube.n, opt, layout)) {
      // one inner subcube whose solver keeps edges: the edges first,
      // with the centres free (frame-free wings, then a 3x3 solve); the
      // wing phase below then has nothing left to do
      sink.phase("edges (frame free)") ;
      for (auto &m : opt.freeEdges->solve(cube))
         sink.move(m) ;
      ost.freeEdges = true ;
   } else {
      // inner depths whose parity the inner solver changes are fixed
      // after the centres instead
      sink.phase("wing parity") ;
      fixWingParity(cube, sink, innerParityFrom(cube.n, opt,
                                                opt.bands.worst, layout)) ;
   }
   xorbit ref ;
   if (opt.fast) {
      // The centres move into FastCentres; the cube keeps the rest.
      FastCentres fc(cube) ;
      cube.rows.clear() ;
      cube.rows.shrink_to_fit() ;
      cube.centres = false ;
      sink.centres = &fc ;
      ref = solveCentres(cube, sink, fc, chain, left, opt, ost) ;
      sink.centres = nullptr ;
      FastCentres::writeBack(cube, ref) ;
   } else {
      SlowCentres sc(cube) ;
      ref = solveCentres(cube, sink, sc, chain, left, opt, ost) ;
   }
   // Rename colours so that the centres carry the standard colours;
   // corners and wings are then solved to the usual target.  (This is
   // only a change of names: the moves are the same.)
   int sigma[6] ;
   for (int g=0; g<6; g++)
      sigma[ref.a[4*g]] = g ;
   cube.relabel(sigma) ;
   // wings relative to the frame, then the frame (corners and middle
   // edges) as one 3x3x3
   sink.phase("wings") ;
   solveWings(cube, sink, opt.wingCert, opt.bands.worst) ;
   sink.finish() ;
   if (!cube.solved())
      error("! cube is not solved") ;
}

// Every face of a sticker cube one colour?
static bool uniform(const StickerCube &sc, int n) {
   for (int f=0; f<6; f++)
      for (int r=0; r<n; r++)
         for (int c=0; c<n; c++)
            if (sc.facelet(f, r, c) != sc.facelet(f, 0, 0))
               return false ;
   return true ;
}

static std::vector<mv> randomMoves(int n, int len) {
   std::vector<mv> r ;
   for (int i=0; i<len; i++)
      r.push_back(mv{(int)(1 + rng() % n), (short)(rng() % 6),
                     (short)(1 + rng() % 3)}) ;
   return r ;
}

int selfTest(Chain &chain, LeftoverSolver &left, const OnionOptions &opt,
             int maxn) {
   int fails = 0 ;
   // 1. xcube against the sticker simulator on random sequences.
   for (int n=2; n<=std::min(maxn, 13); n++) {
      xcube x(n, 'C') ;
      StickerCube s(n) ;
      for (auto &m : randomMoves(n, 300)) {
         x.move(m) ;
         s.move(m) ;
      }
      if (x.tofacelets() != s.tofacelets()) {
         std::cout << "FAIL: xcube differs from sticker cube, n=" << n
                   << std::endl ;
         fails++ ;
      }
   }
   std::cout << "move semantics checked" << std::endl ;
   // 2. Facelet round trip of random positions.
   for (int n=2; n<=std::min(maxn, 13); n++) {
      xcube x(n, 'R') ;
      xcube y(n, 'C') ;
      y.fromfacelets(x.tofacelets()) ;
      if (y.tofacelets() != x.tofacelets()) {
         std::cout << "FAIL: facelet round trip, n=" << n << std::endl ;
         fails++ ;
      }
   }
   std::cout << "facelet round trip checked" << std::endl ;
   // 3. Solve move scrambles (slow and fast, which must give the same
   // moves) and replay the solution on the sticker simulator.
   for (int n=2; n<=maxn; n++)
      for (int rep=0; rep<2; rep++) {
         std::vector<mv> sc = randomMoves(n, 40 * n) ;
         std::vector<mv> sol, sol2 ;
         MoveSink sink(n, nullptr, nullptr) ;
         for (int fast=0; fast<2; fast++) {
            xcube cube(n, 'C') ;
            for (auto &m : sc)
               cube.move(m) ;
            MoveSink s1(n, &cube, nullptr) ;
            s1.record = fast ? &sol2 : &sol ;
            OnionStats ost ;
            OnionOptions o2 = opt ;
            o2.fast = fast ;
            solveCube(cube, s1, chain, left, o2, ost) ;
            if (!fast)
               sink = s1 ;
         }
         // the proven worst-case bound must hold for this solve
         std::vector<Band> layout ;
         for (auto &b : makeBands(n, opt.bands))
            layout.push_back({b.first, b.second, 0}) ;
         double bound = worstCaseBound(n, layout, chain, left, opt) ;
         // The 3x3x3 step counts as at most 20 (its bound run to the
         // end; the effort-limited search may take a few more).
         ll over20 = 0 ;
         if (n >= 3)
            for (auto &p : sink.stats())
               if (p.name == "corners")
                  over20 += std::max(0LL, p.raw - 20) ;
         if (over20)
            std::cout << "note: 3x3x3 step " << over20
                      << " over 20 (effort limit)" << std::endl ;
         if ((double)(sink.raw() - over20) > bound) {
            std::cout << "FAIL: " << sink.raw() << " moves exceed the"
                      << " proven bound " << bound << ", n=" << n
                      << std::endl ;
            fails++ ;
         }
         if (sol != sol2) {
            std::cout << "FAIL: fast and slow solutions differ, n=" << n
                      << std::endl ;
            fails++ ;
         }
         StickerCube s(n) ;
         for (auto &m : sc)
            s.move(m) ;
         for (auto &m : sol)
            s.move(m) ;
         bool ok = uniform(s, n) ;
         if (!ok)
            fails++ ;
         std::cout << (ok ? "ok  " : "FAIL") << " n=" << n
                   << " moves " << sink.merged() << " (raw " << sink.raw()
                   << ", proven bound " << bound << ")" << std::endl ;
      }
   std::cout << (fails ? "SELFTEST FAILED" : "SELFTEST PASSED")
             << std::endl ;
   return fails ? 1 : 0 ;
}

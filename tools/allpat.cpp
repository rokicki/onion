// The worst-case band bound once every pattern can be present: the exact
// subset maximum (dynamic program) against brute force, and its size.
#include <chrono>
#include <cstdio>
#include "../bandmath.h"
#include "../estimate.h"
#include "../chain.h"
int main(int argc, char **argv) {
   Chain ch(argc > 1 ? argv[1] : "nets/hg5.chain") ;
   int L = ch.totalStages() ;
   printf("chain %s L=%d\n", ch.name.c_str(), L) ;
   for (int w=2; w<=10; w++) {
      double g ;
      int bad = checkAllPatterns(ch, w, w <= 7 ? 40 : 6, &g) ;
      printf("check w %2d: %d violations (brute-force gain above the DP maximum, or walks disagreeing); "
             "largest brute-force gain %+.1f\n", w, bad, g) ;
      fflush(stdout) ;
   }
   long long D = 20000000 ;
   for (int w=2; w<=22; w++) {
      auto t0 = std::chrono::steady_clock::now() ;
      double ap = allPatternsBandMoves(ch, w, D, 0), wb = worstAllBandMoves(ch, w, D, 0) ;
      double tm = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() ;
      double old = (setenv("REFSOLVE_OLDWORST", "1", 1), worstBandMoves(ch, w, D, false)) ;
      unsetenv("REFSOLVE_OLDWORST") ;
      double c = 2.0 * D * L ;
      printf("w %2d: overhead all-present %11.0f  + subset gain %7.0f (%.1f a stage)  = bound %11.0f   old %12.0f  (%.2fs)\n",
             w, ap - c, wb - ap, (wb - ap) / L, wb - c, old - c, tm) ;
      fflush(stdout) ;
   }
}

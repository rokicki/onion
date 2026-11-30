// The class bound on the subset gain against the exact maximum, and the
// closed-form Gray walk counts against the direct walk.
#include <cstdio>
#include <cstdlib>
#include "../bandmath.h"
#include "../chain.h"
int main(int argc, char **argv) {
   Chain ch(argc > 1 ? argv[1] : "nets/hg5.chain") ;
   int wmax = argc > 2 ? atoi(argv[2]) : 18 ;
   long long D = 1LL << 40 ;
   for (int w=2; w<=wmax; w++) {
      double e, c ;
      compareGainBounds(ch, w, e, c) ;
      double a = allPatternsBandMoves(ch, w, D, 0) ;
      printf("w %2d: gain exact %9.0f  class bound %9.0f (+%.0f)  all-present overhead %.0f\n",
             w, e, c, c - e, a - 2.0 * D * ch.totalStages()) ;
      fflush(stdout) ;
   }
}

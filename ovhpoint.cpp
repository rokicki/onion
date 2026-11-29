// ovhpoint chain odd w D: one grid point of the band-overhead cache,
// printed as a cache line (odd w D overhead) for appending to
// chain.ovh; for computing many points in parallel processes.
#include "bandmath.h"
#include <cstdio>
#include <cstdlib>
int main(int argc, char **argv) {
   if (argc != 5) {
      fprintf(stderr, "usage: ovhpoint chain odd w D\n") ;
      return 1 ;
   }
   Chain c(argv[1]) ;
   int odd = atoi(argv[2]), w = atoi(argv[3]) ;
   long long D = atoll(argv[4]) ;
   double x = expectedBandMoves(c, w, D, odd) -
              2.0 * (double)D * (double)c.totalStages() ;
   printf("%d %d %lld %.17g\n", odd, w, D, x) ;
}

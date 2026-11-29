// Check the planner's band formula against the executor:
// bandcheck chain [-oldgroups] -> checkBandMath over a grid of (w, D).
#include <cstdio>
#include <cstring>
#include <string>
#include "../bandmath.h"
#include "../chain.h"
#include "../stage.h"
int main(int argc, char **argv) {
   if (argc < 2) { fprintf(stderr, "usage: bandcheck chain [-oldgroups]\n") ; return 1 ; }
   if (argc > 2 && !strcmp(argv[2], "-oldgroups")) stageToggle = false ;
   Chain ch(argv[1]) ;
   int bad = 0 ;
   for (int w : {2, 4, 7, 10})
      for (long long D : {3LL, 40LL, 600LL}) {
         int b = checkBandMath(ch, w, D, 0, 6) ;
         printf("w %2d D %4lld: %s\n", w, D, b ? "MISMATCH" : "ok") ;
         fflush(stdout) ;
         bad += b ;
      }
   printf("%s\n", bad ? "FAILED" : "all ok") ;
   return bad != 0 ;
}

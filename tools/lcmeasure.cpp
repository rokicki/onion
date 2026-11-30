// Average moves per orbit for every solver that can handle the orbits the
// onion phases leave: leftover beam widths, the certified stages, the wing
// libraries, and gullicube's inner subcube.
// Build: make CERT=1 GULLI=1 tools/lcmeasure
// Usage: tools/lcmeasure [samples [certdir [gullidata]]]
// (defaults 2000, ~/.cache/refsolve/obliques/certificate as fetched by
// refsolve -C get, and the build's gullicube data)
#include <cstdio>
#include <cstdlib>
#include <string>
#include "../leftover.h"
#include "../cert.h"
#include "../wings.h"
#include "../gulli.h"

static const char *tname[5] = {"oblique r<c", "oblique r>c", "x-centre", "mid line",
                               "mirror pair"} ;

int main(int argc, char **argv) {
   int samples = argc > 1 ? atoi(argv[1]) : 2000 ;
   std::string home = getenv("HOME") ;
   std::string cache = home + "/.cache/refsolve" ;
   std::string certDir = argc > 2 ? argv[2] : cache + "/obliques/certificate" ;
#ifdef REFSOLVE_GULLIDATA
   std::string gdata = argc > 3 ? argv[3] : REFSOLVE_GULLIDATA ;
#else
   std::string gdata = argc > 3 ? argv[3] : home + "/brobagain/aba/ext/gullicube/data" ;
#endif
   std::string err ;
   CertDiagonal diag, mid(true) ;
   CertWing wing ;
   if (!diag.load(certDir, cache, err) || !mid.load(certDir, cache, err) ||
       !wing.load(certDir, cache, err)) {
      fprintf(stderr, "cert: %s\n", err.c_str()) ;
      return 1 ;
   }
   printf("leftover orbits, average moves per orbit (%d samples; pair = both orbits)\n",
          samples) ;
   printf("%-14s", "solver") ;
   for (int t=0; t<5; t++)
      printf(" %12s", tname[t]) ;
   printf("\n") ;
   for (int beam : {0, 1, 4, 16, 64}) {
      for (int pb : {0, 1, 4}) {
         if (beam == 0 && pb > 0)
            continue ;
         LeftoverSolver left ;
         left.beam = beam ;
         left.pairBeam = pb ;
         printf("L %2d Lp %d     ", beam, pb) ;
         for (int t=0; t<5; t++) {
            if (t < 4 && pb > 0 && pb != 1) {
               printf(" %12s", "") ;
               continue ;
            }
            printf(" %12.2f", left.sampleMoves(t, t == 4 ? samples / 2 : samples, false)) ;
            fflush(stdout) ;
         }
         printf("\n") ;
      }
   }
   {
      LeftoverSolver left ;
      left.external[2] = &diag ;
      left.external[3] = &mid ;
      printf("%-14s %12s %12s %12.2f %12.2f   (worst %d, %d)\n", "certified", "", "",
             left.sampleMoves(2, samples, false), left.sampleMoves(3, samples, false),
             diag.worst(), mid.worst()) ;
   }
   printf("\nwings, average moves per orbit (batched 3-cycles, best library)\n") ;
   printf("%10s %12s %12s\n", "orbits", "plain", "+cert lines") ;
   for (double o : {1.0, 4.0, 16.0, 64.0, 256.0, 1024.0, 16384.0}) {
      double a = estimateWingMoves(o, samples, false, nullptr) / o ;
      double b = estimateWingMoves(o, samples, false, &wing) / o ;
      printf("%10.0f %12.2f %12.2f\n", o, a, b) ;
      fflush(stdout) ;
   }
   printf("\ngullicube inner subcube (width 16), moves per orbit\n") ;
   for (int odd=0; odd<2; odd++) {
      GulliInner g ;
      if (!g.load(gdata, odd, 16, err)) {
         fprintf(stderr, "gulli: %s\n", err.c_str()) ;
         return 1 ;
      }
      g.costFile = cache + "/inner-gulli" + std::string(odd ? "-odd" : "-even") + ".cost" ;
      for (int k : {1, 2, 4, 8, 16, 32, 64, 128}) {
         double orbits = (double)k * (k + odd) ;
         double c = g.cost(k, odd, false) ;
         printf("  %s k %3d: %10.1f moves, %6.2f per orbit\n", odd ? "odd " : "even", k, c,
                c / orbits) ;
         fflush(stdout) ;
      }
   }
}

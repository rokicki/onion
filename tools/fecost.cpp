// Frame-free edges (gullicube, GulliEdges::freeEdges): average merged
// moves against n, on random cubes.  Build: make CERT=1 GULLI=1 tools/fecost
// Usage: tools/fecost reps n...
#include <cstdio>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include "../gulli.h"
#include "../sink.h"
#include "../util.h"
#include "../xcube.h"
static double walltime() {
   return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count() ;
}
int main(int argc, char **argv) {
   int reps = argc > 1 ? atoi(argv[1]) : 4 ;
   GulliEdges ge ;
   for (int a=2; a<argc; a++) {
      int n = atoi(argv[a]) ;
      double s = 0, s2 = 0 ;
      double t0 = walltime() ;
      for (int r=0; r<reps; r++) {
         rng.seed(1000 * n + r) ;
         xcube cube(n, 'R') ;
         MoveSink sink(n, &cube, nullptr) ;
         for (auto &m : ge.freeEdges(cube, 1 + r))
            sink.move(m) ;
         sink.finish() ;
         double v = (double)sink.merged() ;
         s += v ;
         s2 += v * v ;
      }
      double avg = s / reps, sd = std::sqrt(std::max(0.0, s2 / reps - avg * avg)) ;
      int orbits = (n - 2) / 2 ;
      printf("n %4d: %8.1f moves (sd %5.1f), %6.2f an orbit after 24, %.2fs a solve\n", n, avg, sd,
             orbits ? (avg - 24) / orbits : 0.0, (walltime() - t0) / reps) ;
      fflush(stdout) ;
   }
}

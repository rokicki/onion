#include "util.h"
#include <chrono>
#include <cstdio>
#include <cstdlib>

std::mt19937_64 rng ;

void error(const char *s) {
   fflush(stdout) ;
   fprintf(stderr, "%s\n", s) ;
   exit(10) ;
}

double duration() {
   using clk = std::chrono::steady_clock ;
   static clk::time_point last = clk::now() ;
   clk::time_point now = clk::now() ;
   double r = std::chrono::duration<double>(now - last).count() ;
   last = now ;
   return r ;
}

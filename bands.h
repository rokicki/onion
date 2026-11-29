#pragma once
// Band layout.  Centre depths 2..H (H = n/2, rounded down) are cut into
// bands of consecutive depths, from the centre outwards.  The first
// band is {H}; after that, a band sitting just outside D finished depths
// gets the width that minimises a simple per-orbit cost estimate (the
// rule of cpp/onion.cpp's makeBands).
#include <functional>
#include <utility>
#include <vector>
#include "util.h"

struct BandRule {
   int wfixed = 0 ;    // fixed width (0 = automatic)
   double cg = 7 ;     // setup cost per pattern group
   double kk = 24 ;    // fixed cost per stage
   int wmax = 30 ;     // largest automatic width (was 11: capped the asymptote)
   bool worst = false ;   // -w: plan for the worst case (every row
                          // pattern present), not the average
   // Exact width choice (average case): given n, D and the model's
   // width as a starting guess, the width minimising the exact band
   // cost per depth (set by installExactWidths, estimate.h).  The
   // model alone (cg = 7) picks about one width too narrow at large D.
   std::function<int(ll n, ll D, int guess)> exact ;
} ;

// Width of the band just outside D finished depths.
int bandWidth(ll D, const BandRule &rule, ll n = 0) ;

// One band of a layout: depths lo..hi, solved with chain number `chain`.
struct Band { int lo, hi, chain ; } ;

// All bands of an n-cube as (lo, hi) depth ranges, innermost first.
std::vector<std::pair<int,int>> makeBands(int n, const BandRule &rule) ;

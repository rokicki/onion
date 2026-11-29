#include "bands.h"
#include <algorithm>
#include <cmath>

int bandWidth(ll D, const BandRule &rule, ll n) {
   if (rule.wfixed > 0)
      return rule.wfixed ;
   int best = 1 ;
   double bc = 1e300 ;
   int xmax = (int)std::min<ll>(D, rule.wmax) ;
   for (int x=1; x<=xmax; x++) {
      // G = distinct row patterns among the 2D column turns: expected
      // (bits on with probability 1/2), or worst case (all possible)
      double G = rule.worst
                 ? std::min(pow(2.0, x), 2.0 * D)
                 : pow(2.0, x) * (1 - pow(1 - pow(2.0, -x), 2.0 * D)) ;
      double delta = 1 + std::max(0.0, x - log2(std::max(G, 1.0))) ;
      double c = (2.0 * D + 2 * x + G * (rule.cg - 1 + delta) + rule.kk) /
                 (2.0 * x * D) ;
      if (c < bc) {
         bc = c ;
         best = x ;
      }
   }
   if (rule.exact && !rule.worst && n > 0)
      return rule.exact(n, D, best) ;
   return best ;
}

std::vector<std::pair<int,int>> makeBands(int n, const BandRule &rule) {
   std::vector<std::pair<int,int>> bands ;
   int H = n / 2 ;
   if (H < 2)
      return bands ;
   int hi = H ;
   int w = rule.wfixed > 0 ? rule.wfixed : 1 ;
   while (hi >= 2) {
      int lo = std::max(2, hi - w + 1) ;
      bands.push_back({lo, hi}) ;
      hi = lo - 1 ;
      w = bandWidth(H - hi, rule, n) ;
   }
   return bands ;
}

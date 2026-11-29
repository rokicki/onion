#include "cycles.h"
#include <algorithm>
#include "util.h"

namespace {
struct Table {
   int index[24][24][24] ;
   int triple[4048][3] ;
   Table() {
      int idx = 0 ;
      for (int a=0; a<24; a++)
         for (int b=0; b<24; b++)
            for (int c=0; c<24; c++)
               index[a][b][c] = -1 ;
      for (int a=0; a<24; a++)
         for (int b=0; b<24; b++)
            for (int c=0; c<24; c++) {
               if (a == b || b == c || a == c || a > b || a > c)
                  continue ;
               index[a][b][c] = index[b][c][a] = index[c][a][b] = idx ;
               triple[idx][0] = a ;
               triple[idx][1] = b ;
               triple[idx][2] = c ;
               idx++ ;
            }
      if (idx != 4048)
         error("! cycle table size") ;
   }
} ;
const Table &table() {
   static Table t ;
   return t ;
}
}

int cycleIndex(int a, int b, int c) {
   return table().index[a][b][c] ;
}

void cycleTriple(int idx, int &a, int &b, int &c) {
   a = table().triple[idx][0] ;
   b = table().triple[idx][1] ;
   c = table().triple[idx][2] ;
}

int permParity(const std::vector<int> &p) {
   std::vector<bool> seen(p.size(), false) ;
   int par = 0 ;
   for (size_t i=0; i<p.size(); i++) {
      if (seen[i])
         continue ;
      int len = 0 ;
      for (size_t j=i; !seen[j]; j=p[j]) {
         seen[j] = true ;
         len++ ;
      }
      par ^= (len + 1) & 1 ;
   }
   return par ;
}

std::vector<int> solveWithCycles(std::vector<int> orb) {
   if (permParity(orb))
      error("! odd permutation cannot be solved with 3-cycles") ;
   std::vector<int> algs ;
   for (int i=0; i<24; i++) {
      while (orb[i] != i) {
         int t1 = (int)(std::find(orb.begin(), orb.end(), i) - orb.begin()) ;
         int t2 = i ;
         int t3 = orb[i] ;
         if (t3 == t1) {
            // a 2-cycle: break it with another even-length cycle
            bool seen[24] = {} ;
            int cyclebreak = -1 ;
            for (int s=i+1; s<24 && cyclebreak < 0; s++) {
               if (orb[s] == s || s == t1 || seen[s])
                  continue ;
               int len = 0 ;
               int x = s ;
               do {
                  seen[x] = true ;
                  len++ ;
                  x = orb[x] ;
               } while (x != s) ;
               if ((len % 2) == 0)
                  cyclebreak = s ;
            }
            t3 = cyclebreak ;
         }
         algs.push_back(cycleIndex(t1, t2, t3)) ;
         int tmp = orb[t3] ;
         orb[t3] = orb[t2] ;
         orb[t2] = orb[t1] ;
         orb[t1] = tmp ;
      }
   }
   return algs ;
}

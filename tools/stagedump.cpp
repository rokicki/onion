// stagedump: measure stage lines (stdin, one per line) in sequence, the
// frame advancing as in a chain; print per stage the forced rotation rp
// and the two roles' "on" menus (push perms: content at i goes to P[i]).
#include <iostream>
#include <string>
#include "../stage.h"
#include "../util.h"
#include "../xcube.h"
#include "../moves.h"
#include <cstring>
#include <sstream>

int main() {
   Frame R = idFrame() ;
   std::string line ;
   int k = 0 ;
   auto pr = [](const char *tag, const P24 &p) {
      std::cout << tag ;
      for (int i=0; i<24; i++)
         std::cout << " " << (int)p[i] ;
      std::cout << "\n" ;
   } ;
   while (std::getline(std::cin, line)) {
      if (line.empty())
         continue ;
      if (line[0] == 'W') {   // "W tokens": orbit (2,3) perm of a word
         xcube cb(6, 'U') ;
         std::stringstream ss(line.substr(1)) ;
         std::string t ;
         while (ss >> t) {
            size_t j = 0 ;
            while (j < t.size() && isdigit((unsigned char)t[j]))
               j++ ;
            int d = j ? atoi(t.substr(0, j).c_str()) : 1 ;
            int f = (int)(strchr(faceorder, t[j]) - faceorder) ;
            std::string q = t.substr(j + 1) ;
            cb.move(mv{d, (short)f, (short)(q == "" ? 1 : q == "'" ? 3 : 2)}) ;
         }
         for (int o=0; o<2; o++) {
            xorbit x = o ? cb.getorbit(3, 2) : cb.getorbit(2, 3) ;
            P24 P ;
            for (int i=0; i<24; i++)
               P[x.a[i]] = (uchar)i ;
            pr(o ? "w32" : "w23", P) ;
         }
         continue ;
      }
      Stage st = parseStage(line) ;
      StageData sd = measureStage(st, R) ;
      std::cout << "stage " << k++ << " side " << sd.side[0] << " "
                << sd.side[1] << "\n" ;
      pr("rp", sd.rp) ;
      pr("on0", sd.on[0]) ;
      pr("on1", sd.on[1]) ;
      R = sd.after ;
   }
   return 0 ;
}

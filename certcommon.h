#pragma once
// Helpers shared by the certificate readers (cert.cpp, certobl.cpp):
// the 48 cube symmetries as maps of moves, certificate lines (standard
// notation, depth = layer from the face), and a hash for cache names.
#include <cctype>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>
#include "leftover.h"
#include "moves.h"

namespace certc {

inline const int NORMAL[6][3] = {   // faces U L F R B D
   {0, 1, 0}, {-1, 0, 0}, {0, 0, 1}, {1, 0, 0}, {0, 0, -1}, {0, -1, 0}} ;

// The 48 cube symmetries as maps of moves: face f goes to face[f],
// and a reflection reverses the turn.
struct Sym { int face[6] ; bool flip ; } ;

inline std::vector<Sym> symmetries() {
   std::vector<Sym> v ;
   const int pm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                         {1, 2, 0}, {2, 0, 1}, {2, 1, 0}} ;
   const int par[6] = {1, -1, -1, 1, 1, -1} ;
   for (int p=0; p<6; p++)
      for (int sg=0; sg<8; sg++) {
         Sym y ;
         int det = par[p] ;
         for (int r=0; r<3; r++)
            if (sg >> r & 1)
               det = -det ;
         y.flip = det < 0 ;
         for (int f=0; f<6; f++) {
            int q[3] ;
            for (int r=0; r<3; r++)
               q[r] = NORMAL[f][pm[p][r]] * ((sg >> r & 1) ? -1 : 1) ;
            for (int g=0; g<6; g++)
               if (NORMAL[g][0] == q[0] && NORMAL[g][1] == q[1] &&
                   NORMAL[g][2] == q[2])
                  y.face[f] = g ;
         }
         v.push_back(y) ;
      }
   return v ;
}

// Moves of a line: face, certificate depth (1..3), quarter turns.
typedef std::vector<Tok> Line ;

inline Line symLine(const Sym &y, const Line &l) {
   Line r ;
   for (auto &t : l)
      r.push_back({y.face[t.f], t.d, y.flip ? 4 - t.q : t.q}) ;
   return r ;
}

inline Line invLine(const Line &l) {
   Line r(l.rbegin(), l.rend()) ;
   for (auto &t : r)
      t.q = 4 - t.q ;
   return r ;
}

inline bool parseLine(const std::string &s, Line &out, int maxDepth = 2) {
   out.clear() ;
   std::istringstream in(s) ;
   std::string w ;
   while (in >> w) {
      size_t i = 0 ;
      int d = 1 ;
      if (isdigit((unsigned char)w[0])) {
         d = 0 ;
         while (i < w.size() && isdigit((unsigned char)w[i]))
            d = d * 10 + (w[i++] - '0') ;
      }
      if (i >= w.size())
         return false ;
      const char *p = strchr(faceorder, w[i++]) ;
      if (!p || !*p)
         return false ;
      int q = 1 ;
      if (i < w.size() && w[i] == '2')
         q = 2, i++ ;
      else if (i < w.size() && w[i] == '\'')
         q = 3, i++ ;
      if (i != w.size() || d < 1 || d > maxDepth)
         return false ;
      out.push_back({(int)(p - faceorder), d, q}) ;
   }
   return true ;
}

inline unsigned long long fnv(const void *p, size_t n, unsigned long long h) {
   const unsigned char *c = (const unsigned char *)p ;
   for (size_t i=0; i<n; i++)
      h = (h ^ c[i]) * 1099511628211ULL ;
   return h ;
}

}   // namespace certc

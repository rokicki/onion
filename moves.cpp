#include "moves.h"
#include <cstring>

const char *faceorder = "ULFRBD" ;
const int oppface[6] = { 5, 3, 4, 1, 2, 0 } ;

mv parse_move(const char *&s) {
   mv r ;
   r.dep = 1 ;
   while (*s && *s <= ' ')
      s++ ;
   if ('0' <= *s && *s <= '9') {
      r.dep = 0 ;
      while ('0' <= *s && *s <= '9')
         r.dep = 10 * r.dep + *s++ - '0' ;
   }
   const char *found = *s ? strchr(faceorder, *s) : nullptr ;
   if (found == nullptr)
      error("! could not parse move") ;
   r.face = (short)(found - faceorder) ;
   s++ ;
   r.twist = 1 ;
   if (*s && *s > ' ') {
      if ('1' <= *s && *s <= '3')
         r.twist = (short)(*s - '0') ;
      else if (*s == '\'')
         r.twist = 3 ;
      else
         error("! could not parse move twist") ;
      s++ ;
   }
   while (*s && *s <= ' ')
      s++ ;
   return r ;
}

std::vector<mv> parse_moves(const std::string &alg) {
   std::vector<mv> r ;
   const char *s = alg.c_str() ;
   while (*s) {
      while (*s && *s <= ' ')
         s++ ;
      if (*s == 0)
         break ;
      r.push_back(parse_move(s)) ;
   }
   return r ;
}

std::string movestr(const mv &m) {
   std::string r ;
   if (m.dep > 1)
      r = std::to_string(m.dep) ;
   r += faceorder[m.face] ;
   if (m.twist == 2)
      r += '2' ;
   else if (m.twist == 3)
      r += '\'' ;
   return r ;
}

mv normalize(mv m, int n) {
   if (m.dep > n + 1 - m.dep) {
      m.dep = n + 1 - m.dep ;
      m.face = (short)oppface[m.face] ;
      m.twist = (short)((4 - m.twist) & 3) ;
   }
   return m ;
}

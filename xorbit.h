#pragma once
// One 24-element orbit (brobdicube's xorbit).  a[i] is the content of
// Speffz position i: face i/4 (U L F R B D), quadrant i%4 (clockwise
// from top-left as the face is seen in the usual net).  For centre
// orbits the content is a colour (0..5); for wing and corner orbits it
// is a piece or sticker id.
#include <algorithm>
#include "util.h"

struct xorbit {
   uchar a[24] ;
   // 4-cycle of contents: b <- e <- d <- c <- b.
   void rot4(int b, int c, int d, int e) {
      uchar t = a[b] ;
      a[b] = a[e] ;
      a[e] = a[d] ;
      a[d] = a[c] ;
      a[c] = t ;
   }
   // Two swaps (b d)(c e).
   void rot2(int b, int c, int d, int e) {
      std::swap(a[b], a[d]) ;
      std::swap(a[c], a[e]) ;
   }
   // Shift contents backwards: b <- c <- d <- e <- b (brobdicube's
   // rot4hor and rot4ver use this direction).
   void shift4(int b, int c, int d, int e) {
      uchar t = a[b] ;
      a[b] = a[c] ;
      a[c] = a[d] ;
      a[d] = a[e] ;
      a[e] = t ;
   }
   // Inverse of rot4.
   void rot4i(int b, int c, int d, int e) {
      rot4(e, d, c, b) ;
   }
} ;

// Solved colour orbit: position i holds colour i/4.
inline void oclear(xorbit &x) {
   for (int i=0; i<24; i++)
      x.a[i] = (uchar)(i >> 2) ;
}

// Identity orbit: position i holds id i.
inline void uclear(xorbit &x) {
   for (int i=0; i<24; i++)
      x.a[i] = (uchar)i ;
}

// Random colour orbit (four of each colour).
inline void scramble(xorbit &x) {
   oclear(x) ;
   std::shuffle(x.a, x.a+24, rng) ;
}

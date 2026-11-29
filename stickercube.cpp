#include "stickercube.h"

// Axis of each face (x = 0, y = 1, z = 2) and its sign.
static const int AX[6] = { 1, 0, 2, 0, 2, 1 } ;
static const int SG[6] = { 1, -1, 1, 1, -1, -1 } ;
static const int KFACE[6] = { 0, 3, 2, 5, 1, 4 } ;

// Rotate v by q quarter turns about an axis (sim.py convention).
static std::array<int,3> rot90(std::array<int,3> v, int axis, int q) {
   q = ((q % 4) + 4) % 4 ;
   for (int i=0; i<q; i++) {
      int x = v[0], y = v[1], z = v[2] ;
      if (axis == 0)
         v = {x, -z, y} ;
      else if (axis == 1)
         v = {z, y, -x} ;
      else
         v = {-y, x, z} ;
   }
   return v ;
}

StickerCube::StickerCube(int n_) : n(n_) {
   for (int f=0; f<6; f++)
      st[f].assign((size_t)n * n, f) ;
}

// Facelet (row, col) of face f as a point (Kociemba net orientation).
StickerCube::V3 StickerCube::point(int f, int r, int c) const {
   int e = n ;
   auto t = [&](int i) { return 2 * i - (n - 1) ; } ;
   switch (f) {
case 0: return {t(c), e, t(r)} ;
case 1: return {-e, -t(r), t(c)} ;
case 2: return {t(c), -t(r), e} ;
case 3: return {e, -t(r), -t(c)} ;
case 4: return {-t(c), -t(r), -e} ;
default: return {t(c), -e, -t(r)} ;
   }
}

void StickerCube::rc(int f, const V3 &p, int &r, int &c) const {
   int m = n - 1 ;
   switch (f) {
case 0: c = (p[0] + m) / 2 ; r = (p[2] + m) / 2 ; break ;
case 1: r = (m - p[1]) / 2 ; c = (p[2] + m) / 2 ; break ;
case 2: c = (p[0] + m) / 2 ; r = (m - p[1]) / 2 ; break ;
case 3: r = (m - p[1]) / 2 ; c = (m - p[2]) / 2 ; break ;
case 4: c = (m - p[0]) / 2 ; r = (m - p[1]) / 2 ; break ;
default: c = (p[0] + m) / 2 ; r = (m - p[2]) / 2 ; break ;
   }
}

int StickerCube::faceOf(const V3 &p) const {
   for (int f=0; f<6; f++)
      if (p[AX[f]] == SG[f] * n)
         return f ;
   return -1 ;
}

void StickerCube::move(const mv &m) {
   int a = AX[m.face], sg = SG[m.face] ;
   int rq = ((-m.twist * sg) % 4 + 4) % 4 ;
   // Points in the layer: on side faces with coordinate c along the
   // axis, plus the face itself for k = 1 (or the opposite for k = n).
   int c = sg * (n + 1 - 2 * m.dep) ;
   std::vector<int> nst[6] ;
   for (int f=0; f<6; f++)
      nst[f] = st[f] ;
   for (int f=0; f<6; f++)
      for (int r=0; r<n; r++)
         for (int cc=0; cc<n; cc++) {
            V3 p = point(f, r, cc) ;
            bool in = (AX[f] != a && p[a] == c) ||
                      (m.dep == 1 && p[a] == sg * n) ||
                      (m.dep == n && p[a] == -sg * n) ;
            if (!in)
               continue ;
            V3 q = rot90(p, a, rq) ;
            int g = faceOf(q), r2, c2 ;
            rc(g, q, r2, c2) ;
            nst[g][(size_t)r2 * n + c2] = st[f][(size_t)r * n + cc] ;
         }
   for (int f=0; f<6; f++)
      st[f].swap(nst[f]) ;
}

int StickerCube::facelet(int f, int row, int col) const {
   return st[f][(size_t)row * n + col] ;
}

std::string StickerCube::tofacelets() const {
   std::string s ;
   for (int fi=0; fi<6; fi++)
      for (int r=0; r<n; r++)
         for (int c=0; c<n; c++)
            s += faceorder[facelet(KFACE[fi], r, c)] ;
   return s ;
}

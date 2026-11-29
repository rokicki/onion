#include "xcube.h"
#include <cstring>
#include <iostream>

// Wing id p has colour colors_of_wings[p][0] on its own face and
// colors_of_wings[p][1] on the neighbouring face (brobdicube).
const int xcube::colors_of_wings[24][2] = {
   {0,4}, {0,3}, {0,2}, {0,1}, {1,0}, {1,2}, {1,5}, {1,4},
   {2,0}, {2,3}, {2,5}, {2,1}, {3,0}, {3,4}, {3,5}, {3,2},
   {4,0}, {4,1}, {4,5}, {4,3}, {5,2}, {5,3}, {5,4}, {5,1}
} ;
const int xcube::PARTNER[24] = {
   16, 12, 8, 4,  3, 11, 23, 17,  2, 15, 20, 5,
   1, 19, 21, 9,  0, 7, 22, 13,  10, 14, 18, 6
} ;

// Kociemba facelet order U R F D L B as indices into "ULFRBD".
static const int KFACE[6] = { 0, 3, 2, 5, 1, 4 } ;

xcube::xcube(int n_, int src) : n(n_), tc(src == 'R' ? 'R' : 'C', n_ & 1) {
   if (n < 2)
      error("! cube size must be at least 2") ;
   My = (n - 2) / 2 ;
   Mx = (n - 2) - My ;
   for (int i=0; i<6; i++) {
      facerots[i] = 0 ;
      ccs[i] = (uchar)i ;
   }
   rows.resize(My) ;
   for (int y=0; y<My; y++) {
      rows[y].resize(Mx) ;
      for (auto &xo : rows[y]) {
         if (src == 'U')
            uclear(xo) ;
         else if (src == 'R')
            scramble(xo) ;
         else
            oclear(xo) ;
      }
   }
   for (int k=0; k<My; k++) {
      xorbit xo ;
      uclear(xo) ;
      if (src == 'R')
         std::shuffle(xo.a, xo.a + 24, rng) ;
      wingst.push_back(xo) ;
   }
   uclear(wg) ;
}

void xcube::wings_cycle(int p1, int p2, int p3, int p4, int dep) {
   wingst[dep].rot4(wg.a[p1], wg.a[p2], wg.a[p3], wg.a[p4]) ;
}

void xcube::wings_cycle2(int p1, int p2, int p3, int p4, int dep) {
   wingst[dep].rot2(wg.a[p1], wg.a[p2], wg.a[p3], wg.a[p4]) ;
}

// The horizontal and vertical helpers cycle one sticker in each of
// four faces, at quadrant offsets o1..o4, along row `dep` (hor) or
// column `dep` (ver) of the orbit grid.
void xcube::rot4hor(int f1, int o1, int f2, int o2, int f3, int o3,
                    int f4, int o4, int dep) {
   if (!centres)
      return ;
   for (int i=0; i<Mx; i++) {
      xorbit &x = rows[dep][i] ;
      x.shift4(4*f1+((o1+facerots[f1])&3), 4*f2+((o2+facerots[f2])&3),
             4*f3+((o3+facerots[f3])&3), 4*f4+((o4+facerots[f4])&3)) ;
   }
}

void xcube::rot2hor(int f1, int o1, int f2, int o2, int f3, int o3,
                    int f4, int o4, int dep) {
   if (!centres)
      return ;
   for (int i=0; i<Mx; i++) {
      xorbit &x = rows[dep][i] ;
      x.rot2(4*f1+((o1+facerots[f1])&3), 4*f2+((o2+facerots[f2])&3),
             4*f3+((o3+facerots[f3])&3), 4*f4+((o4+facerots[f4])&3)) ;
   }
}

void xcube::rot4ver(int f1, int o1, int f2, int o2, int f3, int o3,
                    int f4, int o4, int dep) {
   if (!centres)
      return ;
   for (int i=0; i<My; i++) {
      xorbit &x = rows[i][dep] ;
      x.shift4(4*f1+((o1+facerots[f1])&3), 4*f2+((o2+facerots[f2])&3),
             4*f3+((o3+facerots[f3])&3), 4*f4+((o4+facerots[f4])&3)) ;
   }
}

void xcube::rot2ver(int f1, int o1, int f2, int o2, int f3, int o3,
                    int f4, int o4, int dep) {
   if (!centres)
      return ;
   for (int i=0; i<My; i++) {
      xorbit &x = rows[i][dep] ;
      x.rot2(4*f1+((o1+facerots[f1])&3), 4*f2+((o2+facerots[f2])&3),
             4*f3+((o3+facerots[f3])&3), 4*f4+((o4+facerots[f4])&3)) ;
   }
}

// Middle column of an odd cube: both halves of the line and the
// centre-centres.
void xcube::rot4ver2(int f1, int o1, int f2, int o2, int f3, int o3,
                     int f4, int o4, int dep) {
   rot4ver(f1, o1, f2, o2, f3, o3, f4, o4, dep) ;
   rot4ver(f1, o1^2, f2, o2^2, f3, o3^2, f4, o4^2, dep) ;
   uchar t = ccs[f1] ;
   ccs[f1] = ccs[f2] ;
   ccs[f2] = ccs[f3] ;
   ccs[f3] = ccs[f4] ;
   ccs[f4] = t ;
}

void xcube::rot2ver2(int f1, int o1, int f2, int o2, int f3, int o3,
                     int f4, int o4, int dep) {
   rot2ver(f1, o1, f2, o2, f3, o3, f4, o4, dep) ;
   rot2ver(f1, o1^2, f2, o2^2, f3, o3^2, f4, o4^2, dep) ;
   std::swap(ccs[f1], ccs[f3]) ;
   std::swap(ccs[f2], ccs[f4]) ;
}

// Slice tables from brobdicube's domove, indexed by face*3+twist-1:
// half-turn flag, horizontal (face, offset) x4, vertical x4, wings x4.
struct SliceOp { char half, h[8], v[8], w[4] ; } ;
static const SliceOp SLICE[18] = {
   {0, {1,0,2,0,3,0,4,0}, {1,1,2,1,3,1,4,1}, {5,17,13,9}},
   {1, {1,0,2,0,3,0,4,0}, {1,1,2,1,3,1,4,1}, {5,17,13,9}},
   {0, {4,0,3,0,2,0,1,0}, {4,1,3,1,2,1,1,1}, {5,9,13,17}},
   {0, {2,3,0,3,4,1,5,3}, {2,0,0,0,4,2,5,0}, {0,8,20,18}},
   {1, {2,3,5,3,4,1,0,3}, {2,0,5,0,4,2,0,0}, {0,8,20,18}},
   {0, {2,3,5,3,4,1,0,3}, {2,0,5,0,4,2,0,0}, {0,18,20,8}},
   {0, {0,2,1,1,5,0,3,3}, {0,3,1,2,5,1,3,0}, {3,12,21,6}},
   {1, {0,2,3,3,5,0,1,1}, {0,3,3,0,5,1,1,2}, {3,12,21,6}},
   {0, {0,2,3,3,5,0,1,1}, {0,3,3,0,5,1,1,2}, {3,6,21,12}},
   {0, {2,1,5,1,4,3,0,1}, {2,2,5,2,4,0,0,2}, {2,16,22,10}},
   {1, {2,1,5,1,4,3,0,1}, {2,2,5,2,4,0,0,2}, {2,16,22,10}},
   {0, {2,1,0,1,4,3,5,1}, {2,2,0,2,4,0,5,2}, {2,10,22,16}},
   {0, {0,0,3,1,5,2,1,3}, {0,1,3,2,5,3,1,0}, {1,4,23,14}},
   {1, {0,0,3,1,5,2,1,3}, {0,1,3,2,5,3,1,0}, {1,4,23,14}},
   {0, {0,0,1,3,5,2,3,1}, {0,1,1,0,5,3,3,2}, {1,14,23,4}},
   {0, {4,2,3,2,2,2,1,2}, {4,3,3,3,2,3,1,3}, {7,11,15,19}},
   {1, {1,2,2,2,3,2,4,2}, {1,3,2,3,3,3,4,3}, {7,19,15,11}},
   {0, {4,2,1,2,2,2,3,2}, {4,3,1,3,2,3,3,3}, {7,19,15,11}},
} ;

// Outer-face wing cycles (two 4-cycles per quarter turn).
static const int OUTERW[6][8] = {
   {0,1,2,3, 16,12,8,4}, {4,5,6,7, 3,11,23,17},
   {8,9,10,11, 2,15,20,5}, {12,13,14,15, 1,19,21,9},
   {16,17,18,19, 0,7,22,13}, {20,21,22,23, 10,14,18,6}
} ;

void xcube::move(mv m) {
   m = normalize(m, n) ;
   if (m.twist <= 0 || m.twist >= 4 || m.dep < 1)
      error("! bad move") ;
   if (m.dep == 1) {
      tc.domove(m) ;
      facerots[m.face] = (facerots[m.face] + 4 - m.twist) & 3 ;
      const int *w = OUTERW[m.face] ;
      for (int i=0; i<m.twist; i++) {   // all wing orbits at once
         wg.rot4(w[0], w[1], w[2], w[3]) ;
         wg.rot4(w[4], w[5], w[6], w[7]) ;
      }
      return ;
   }
   int dep = m.dep - 2 ;
   const SliceOp &op = SLICE[m.face * 3 + m.twist - 1] ;
   const char *h = op.h, *v = op.v ;
   if (dep >= My) {   // middle slice of an odd cube
      tc.domove({2, m.face, m.twist}) ;
      if (op.half)
         rot2ver2(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], dep) ;
      else
         rot4ver2(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], dep) ;
      return ;
   }
   if (op.half) {
      rot2hor(h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7], dep) ;
      rot2ver(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], dep) ;
      wings_cycle2(op.w[0], op.w[1], op.w[2], op.w[3], dep) ;
   } else {
      rot4hor(h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7], dep) ;
      rot4ver(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], dep) ;
      wings_cycle(op.w[0], op.w[1], op.w[2], op.w[3], dep) ;
   }
}

xorbit xcube::wingorbit(int k) const {
   xorbit x ;
   for (int s=0; s<24; s++)
      x.a[s] = wingst[k].a[wg.a[s]] ;
   return x ;
}

xorbit xcube::getorbit(int r, int c) const {
   const xorbit &s = rows[r-2][c-2] ;
   xorbit x ;
   for (int f=0; f<6; f++)
      for (int q=0; q<4; q++)
         x.a[4*f+q] = s.a[4*f+((q+facerots[f])&3)] ;
   return x ;
}

void xcube::setorbit(int r, int c, const xorbit &x) {
   xorbit &s = rows[r-2][c-2] ;
   for (int f=0; f<6; f++)
      for (int q=0; q<4; q++)
         s.a[4*f+((q+facerots[f])&3)] = x.a[4*f+q] ;
}

void xcube::coordtospeffz(int x, int y, int &ox, int &oy,
                          int &oz) const {
   if (y <= My && x <= Mx) {
      ox = x ; oy = y ; oz = 0 ;
   } else if (y <= Mx && x > Mx) {
      oy = Mx + My + 1 - x ; ox = y ; oz = 1 ;
   } else if (y > Mx && x > My) {
      ox = Mx + My + 1 - x ; oy = Mx + My + 1 - y ; oz = 2 ;
   } else if (y > My && x <= My) {
      ox = Mx + My + 1 - y ; oy = x ; oz = 3 ;
   } else {
      ox = 1 ; oy = 1 ; oz = 4 ;
   }
}

// Edge position j (1..n-2): wing orbit k and whether the facelet is the
// slot's own sticker (first half) or its partner's; k = -1 for the
// middle edge of an odd cube.
void xcube::edgeslot(int j, int &k, bool &first) const {
   int N = n - 2 ;
   if ((N & 1) && j == (N + 1) / 2) {
      k = -1 ; first = true ;
   } else if (j <= N / 2) {
      k = j - 1 ; first = true ;
   } else {
      k = N - j ; first = false ;
   }
}

// Facelet coordinates of edge position j of edge q.
static void edgerc(int n, int q, int j, int &row, int &col) {
   switch (q) {
case 0: row = 0 ; col = j ; break ;
case 1: row = j ; col = n - 1 ; break ;
case 2: row = n - 1 ; col = n - 1 - j ; break ;
default: row = n - 1 - j ; col = 0 ; break ;
   }
}

// Classify a border facelet: corner (j = -1) or edge q with position j.
static void borderpos(int n, int row, int col, int &q, int &j) {
   if (row == 0 && col == 0) { q = 0 ; j = -1 ; }
   else if (row == 0 && col == n-1) { q = 1 ; j = -1 ; }
   else if (row == n-1 && col == n-1) { q = 2 ; j = -1 ; }
   else if (row == n-1 && col == 0) { q = 3 ; j = -1 ; }
   else if (row == 0) { q = 0 ; j = col ; }
   else if (col == n-1) { q = 1 ; j = row ; }
   else if (row == n-1) { q = 2 ; j = n - 1 - col ; }
   else { q = 3 ; j = n - 1 - row ; }
}

int xcube::facelet(int f, int row, int col) const {
   if (row > 0 && row < n-1 && col > 0 && col < n-1) {
      int ox, oy, oz ;
      coordtospeffz(col, row, ox, oy, oz) ;
      if (oz == 4)
         return ccs[f] ;
      return rows[oy-1][ox-1].a[4*f+((oz+facerots[f])&3)] ;
   }
   int q, j ;
   borderpos(n, row, col, q, j) ;
   if (j < 0)
      return tc.corner.a[4*f+q] ;
   int k ;
   bool first ;
   edgeslot(j, k, first) ;
   if (k < 0)
      return tc.edge.a[4*f+q] ;
   if (first)
      return colors_of_wings[wingst[k].a[wg.a[4*f+q]]][0] ;
   return colors_of_wings[wingst[k].a[wg.a[PARTNER[4*f+q]]]][1] ;
}

std::string xcube::tofacelets() const {
   std::string s ;
   s.reserve(6 * (size_t)n * n) ;
   for (int fi=0; fi<6; fi++)
      for (int r=0; r<n; r++)
         for (int c=0; c<n; c++)
            s += faceorder[facelet(KFACE[fi], r, c)] ;
   return s ;
}

void xcube::fromfacelets(const std::string &s0) {
   std::string s ;
   for (char ch : s0)
      if (ch > ' ')
         s += ch ;
   if (s.size() != 6 * (size_t)n * n)
      error("! facelet string has the wrong length") ;
   std::vector<std::vector<int>> F(6, std::vector<int>((size_t)n * n)) ;
   for (int fi=0; fi<6; fi++)
      for (int i=0; i<n*n; i++) {
         const char *p = strchr(faceorder, s[(size_t)fi * n * n + i]) ;
         if (p == nullptr)
            error("! bad facelet letter") ;
         F[KFACE[fi]][i] = (int)(p - faceorder) ;
      }
   auto col = [&](int f, int r, int c) { return F[f][(size_t)r*n+c] ; } ;
   for (int f=0; f<6; f++)
      facerots[f] = 0 ;
   for (int f=0; f<6; f++)
      for (int r=1; r<n-1; r++)
         for (int c=1; c<n-1; c++) {
            int ox, oy, oz ;
            coordtospeffz(c, r, ox, oy, oz) ;
            if (oz == 4) {
               ccs[f] = (uchar)col(f, r, c) ;
               tc.centercenters[f] = ccs[f] ;
            } else
               rows[oy-1][ox-1].a[4*f+oz] = (uchar)col(f, r, c) ;
         }
   int cr[4][2] = {{0,0}, {0,n-1}, {n-1,n-1}, {n-1,0}} ;
   for (int f=0; f<6; f++)
      for (int q=0; q<4; q++)
         tc.corner.a[4*f+q] = (uchar)col(f, cr[q][0], cr[q][1]) ;
   if (n & 1) {
      for (int f=0; f<6; f++)
         for (int q=0; q<4; q++) {
            int r, c ;
            edgerc(n, q, (n - 1) / 2, r, c) ;
            tc.edge.a[4*f+q] = (uchar)col(f, r, c) ;
         }
   }
   int N = n - 2 ;
   for (int k=0; k<My; k++)
      for (int s1=0; s1<24; s1++) {
         int r, c, r2, c2 ;
         edgerc(n, s1 & 3, k + 1, r, c) ;
         int s2 = PARTNER[s1] ;
         edgerc(n, s2 & 3, N - k, r2, c2) ;
         int c0 = col(s1 >> 2, r, c), c1 = col(s2 >> 2, r2, c2) ;
         int id = -1 ;
         for (int p=0; p<24; p++)
            if (colors_of_wings[p][0] == c0 && colors_of_wings[p][1] == c1)
               id = p ;
         if (id < 0)
            error("! impossible wing colours in facelets") ;
         wingst[k].a[wg.a[s1]] = (uchar)id ;
      }
}

int xcube::wingparity(int k) const {
   xorbit o = wingorbit(k) ;
   bool seen[24] = {} ;
   int par = 0 ;
   for (int i=0; i<24; i++) {
      if (seen[i])
         continue ;
      int len = 0 ;
      for (int j=i; !seen[j]; j=o.a[j]) {
         seen[j] = true ;
         len++ ;
      }
      par ^= (len + 1) & 1 ;
   }
   return par ;
}

void xcube::relabel(const int sigma[6]) {
   for (auto &row : rows)
      for (auto &xo : row)
         for (int i=0; i<24; i++)
            xo.a[i] = (uchar)sigma[xo.a[i]] ;
   if (n & 1)
      for (int f=0; f<6; f++) {
         ccs[f] = (uchar)sigma[ccs[f]] ;
         tc.centercenters[f] = (uchar)sigma[tc.centercenters[f]] ;
      }
   for (int i=0; i<24; i++) {
      tc.corner.a[i] = (uchar)sigma[tc.corner.a[i]] ;
      if (n & 1)
         tc.edge.a[i] = (uchar)sigma[tc.edge.a[i]] ;
   }
   int idmap[24] ;
   for (int p=0; p<24; p++) {
      int c0 = sigma[colors_of_wings[p][0]] ;
      int c1 = sigma[colors_of_wings[p][1]] ;
      idmap[p] = -1 ;
      for (int q=0; q<24; q++)
         if (colors_of_wings[q][0] == c0 && colors_of_wings[q][1] == c1)
            idmap[p] = q ;
      if (idmap[p] < 0)
         error("! relabel is not a rotation") ;
   }
   for (auto &w : wingst)
      for (int i=0; i<24; i++)
         w.a[i] = (uchar)idmap[w.a[i]] ;
}

bool xcube::solved() const {
   for (int f=0; f<6; f++) {
      int c0 = facelet(f, 0, 0) ;
      for (int r=0; r<n; r++)
         for (int c=0; c<n; c++)
            if (facelet(f, r, c) != c0)
               return false ;
   }
   return true ;
}

void xcube::show() const {
   auto line = [&](int f, int r) {
      for (int c=0; c<n; c++)
         std::cout << faceorder[facelet(f, r, c)] ;
   } ;
   for (int r=0; r<n; r++) {
      std::cout << std::string(n + 1, ' ') ;
      line(0, r) ;
      std::cout << "\n" ;
   }
   for (int r=0; r<n; r++) {
      for (int f=1; f<=4; f++) {
         line(f, r) ;
         std::cout << " " ;
      }
      std::cout << "\n" ;
   }
   for (int r=0; r<n; r++) {
      std::cout << std::string(n + 1, ' ') ;
      line(5, r) ;
      std::cout << "\n" ;
   }
}

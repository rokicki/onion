#include "fastcentres.h"

static P24 identity() {
   P24 p ;
   for (int i=0; i<24; i++)
      p[i] = (uchar)i ;
   return p ;
}

// q after p.
static P24 pmul(const P24 &q, const P24 &p) {
   P24 r ;
   for (int i=0; i<24; i++)
      r[i] = q[p[i]] ;
   return r ;
}

// Perm of orbit (r, c) of a labelled cube: content at i went to P[i].
static P24 orbitPerm(const xcube &cb, int r, int c) {
   xorbit x = cb.getorbit(r, c) ;
   P24 P ;
   for (int j=0; j<24; j++)
      P[x.a[j]] = (uchar)j ;
   return P ;
}

// Probe cases for a turn of layer k on orbit (r, c), on a 9-cube
// (depths 2, 3 and the middle, 5): orbit (pr, pc), turn depth pk.
//   0: (a, k), k turned   1: (k, a), k turned    (a < k)
//   2: (k, b), k turned   3: (b, k), k turned    (k < b)
//   4: (k, k)   5: (a, mid), mid turned   6: (a, mid), a turned
static const int PROBE[7][3] = {
   {2, 3, 3}, {3, 2, 3}, {2, 3, 2}, {3, 2, 2}, {2, 2, 2},
   {2, 5, 5}, {2, 5, 2},
} ;

FastCentres::FastCentres(const xcube &cube) {
   n = cube.n ;
   H = n / 2 ;
   mid = (n & 1) ? (n + 1) / 2 : 0 ;
   cmax = cube.Mx + 1 ;
   if (H >= 2)
      st.resize((size_t)(H - 1) * (size_t)(cmax - 1)) ;
   for (int r=2; r<=H; r++)
      for (int c=2; c<=cmax; c++)
         st[idx(r, c)] = cube.getorbit(r, c) ;
   P24 id = identity() ;
   lam.assign(cmax + 1, {id, id, id}) ;
   const xcube fresh(9, 'U') ;
   for (int f=0; f<6; f++)
      for (int q=1; q<4; q++) {
         xcube cb = fresh ;
         cb.move(mv{1, (short)f, (short)q}) ;
         outer[f][q] = orbitPerm(cb, 2, 3) ;
         outerInv[f][q] = pinv(outer[f][q]) ;
         for (int t=0; t<7; t++) {
            cb = fresh ;
            cb.move(mv{PROBE[t][2], (short)f, (short)q}) ;
            slice[t][f][q] = orbitPerm(cb, PROBE[t][0], PROBE[t][1]) ;
         }
      }
}

int FastCentres::sliceType(int r, int c, int k) const {
   if (r == c)
      return 4 ;
   if (c == mid)
      return k == mid ? 5 : 6 ;
   if (k == std::max(r, c))
      return r < c ? 0 : 1 ;
   return r < c ? 2 : 3 ;
}

void FastCentres::beginBand(const std::vector<int> &rows,
                            const std::vector<int> &deep) {
   P24 id = identity() ;
   kind.assign(cmax + 1, 0) ;
   for (int r : rows)
      kind[r] = 1 ;
   for (int c : deep)
      kind[c] = 2 ;
   if (mid)
      kind[mid] = 3 ;
   pout = poutInv = id ;
   acc.assign(cmax + 1, {id, id}) ;
   snap.assign(cmax + 1, id) ;
   touched.assign(cmax + 1, 0) ;
   ex.clear() ;
   exByLayer.assign(cmax + 1, {}) ;
   auto add = [&](int r, int c) {
      ex.push_back({r, c, get(r, c), id}) ;
      int i = (int)ex.size() - 1 ;
      exByLayer[r].push_back({i, sliceType(r, c, r)}) ;
      if (c != r)
         exByLayer[c].push_back({i, sliceType(r, c, c)}) ;
   } ;
   for (int r : rows) {
      for (int c : rows)
         add(r, c) ;
      if (mid)
         add(r, mid) ;
   }
}

xorbit FastCentres::get(int r, int c) const {
   for (auto &e : ex)
      if (e.r == r && e.c == c)
         return papply(pmul(pout, e.snap), e.x) ;
   for (int i=0; i<24; i++)
      if (pout[i] != i || (!touched.empty() && touched[r]))
         error("! fast centres: orbit asked for after the band began") ;
   int x = std::max(r, c), role = r == c ? 2 : r < c ? 0 : 1 ;
   return papply(lam[x][role], st[idx(r, c)]) ;
}

void FastCentres::turn(const mv &m0) {
   mv m = normalize(m0, n) ;
   int f = m.face, q = m.twist, k = m.dep ;
   if (k == 1) {
      pout = pmul(outer[f][q], pout) ;
      poutInv = pmul(poutInv, outerInv[f][q]) ;
      return ;
   }
   if (k > cmax || kind[k] == 0)
      error("! fast centres: a layer outside the band was turned") ;
   // the layer's class perms: catch up the outer turns, then the turn
   P24 catchup = pmul(pout, snap[k]) ;
   acc[k][0] = pmul(slice[k == mid ? 5 : 0][f][q],
                    pmul(catchup, acc[k][0])) ;
   if (k != mid)
      acc[k][1] = pmul(slice[1][f][q], pmul(catchup, acc[k][1])) ;
   snap[k] = poutInv ;
   touched[k] = 1 ;
   for (auto &it : exByLayer[k]) {
      Explicit &e = ex[it.first] ;
      e.x = papply(slice[it.second][f][q],
                   papply(pmul(pout, e.snap), e.x)) ;
      e.snap = poutInv ;
   }
}

void FastCentres::endBand() {
   for (int x=2; x<=cmax; x++) {
      for (int role=0; role<2; role++) {
         P24 B = touched[x] ? pmul(pmul(pout, snap[x]), acc[x][role])
                            : pout ;
         lam[x][role] = pmul(B, lam[x][role]) ;
      }
      lam[x][2] = pmul(pout, lam[x][2]) ;
   }
   P24 id = identity() ;
   pout = poutInv = id ;
   touched.assign(cmax + 1, 0) ;
   ex.clear() ;
}

void FastCentres::writeBack(xcube &cube, const xorbit &ref) {
   cube.centres = true ;
   cube.rows.assign(cube.My, std::vector<xorbit>(cube.Mx)) ;
   for (int r=2; r<=cube.My+1; r++)
      for (int c=2; c<=cube.Mx+1; c++)
         cube.setorbit(r, c, ref) ;
}

#pragma once
// O(1)-per-move centre tracking for the onion solver (see FAST.md).
//
// Invariant, for an unsolved orbit (a, b), with x = max(a, b):
//     colours(a, b) = lam[x][role] applied to stored(a, b)
// with role 0 for a < x, role 1 for b < x, and role 2 for a = b.  It
// holds because a layer is turned only during its own band (and the
// bands go outwards), so every orbit (a, x) with a smaller than the
// band has received the same perms: the class perm of layer x.
//
// During a band:
//   * pout is the product of the depth-1 turns so far (an outer turn
//     acts on every centre orbit with the same 24-perm);
//   * each turned layer x has, per role, the perm acc[x] that its
//     orbits (a, x) received, kept up to date only when x is turned:
//     the outer turns since then are caught up from a snapshot of
//     pout^-1 (snap);
//   * the same-band orbits (r, r') and middle-line orbits (r, mid) are
//     held explicitly, with the same snapshot trick;
//   * the hook orbits are not tracked here: the planner knows them.
// At the end of the band each layer's class perm is folded into lam.
#include <array>
#include "centres.h"
#include "stage.h"

class FastCentres : public Centres {
public:
   // Take the centres of cube (which must still be exact).
   explicit FastCentres(const xcube &cube) ;
   void beginBand(const std::vector<int> &rows,
                  const std::vector<int> &deep) override ;
   void endBand() override ;
   xorbit get(int r, int c) const override ;
   void turn(const mv &m) override ;
   // Set every centre orbit of cube to colours ref (they are all
   // solved), and switch the cube's centres back on.
   static void writeBack(xcube &cube, const xorbit &ref) ;
private:
   struct Explicit { int r, c ; xorbit x ; P24 snap ; } ;
   int n, H, mid, cmax ;
   std::vector<xorbit> st ;
   std::vector<std::array<P24, 3>> lam ;
   // band state
   P24 pout, poutInv ;
   std::vector<char> kind ;             // 0 other, 1 row, 2 deep, 3 mid
   std::vector<std::array<P24, 2>> acc ;
   std::vector<P24> snap ;
   std::vector<char> touched ;
   std::vector<Explicit> ex ;
   std::vector<std::vector<std::pair<int,int>>> exByLayer ;
   // perms
   P24 outer[6][4], outerInv[6][4] ;
   P24 slice[7][6][4] ;
   size_t idx(int r, int c) const {
      return (size_t)(r - 2) * (size_t)(cmax - 1) + (size_t)(c - 2) ;
   }
   int sliceType(int r, int c, int k) const ;
} ;

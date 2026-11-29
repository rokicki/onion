#pragma once
// The full n x n x n cube, in brobdicube's representation (xcube),
// trimmed to what the reference solver needs.
//
// * Centres: an My x Mx grid of 24-sticker orbits.  rows[y][x] is the
//   orbit whose stickers sit at row depth y+2 and column depth x+2 of
//   each face (depth 1 is the outer layer).  My = (n-2)/2 and
//   Mx = n-2-My, so for odd n the last column is the middle line and
//   the grid holds every 24-sticker centre orbit exactly once.
//   A face turn is recorded lazily in facerots[f] (the face's stickers
//   are read through a rotation), so outer turns cost O(1) on centres.
// * Centre-centres (odd n): ccs[f] is the colour of face f's centre.
// * Wings: wingorbit(k) (k = 0..My-1) holds the 24 wings at depth
//   k+2; a[s] is the id of the wing piece in slot s.
// * Corners and middle edges: tc (a threecube).
//
// Every move costs O(n): this is the slow, simple simulation.
#include <string>
#include <vector>
#include "xorbit.h"
#include "moves.h"
#include "threecube.h"

struct xcube {
   // Create an n-cube.  src: 'C' solved, 'R' random (random centre
   // orbits, random wing orbits, random legal corners and middle
   // edges), 'U' centres numbered 0..23 in each orbit (for measuring
   // permutations).
   xcube(int n_, int src) ;

   int n, Mx, My ;
   std::vector<std::vector<xorbit>> rows ;
   // Wings are stored lazily: true slot s of orbit k is stored slot
   // wg.a[s] of wingst[k], so an outer turn only updates wg (O(1)).
   // Read an orbit with wingorbit(k).
   std::vector<xorbit> wingst ;
   xorbit wg ;
   // When false, the centre grid is not updated by moves (the fast
   // solver keeps the centres itself).
   bool centres = true ;
   threecube tc ;
   int facerots[6] ;
   uchar ccs[6] ;

   // Apply one move (any depth 1..n from any face).
   void move(mv m) ;
   // Wing orbit k (k = 0..My-1): a[s] = id of the wing in slot s.
   xorbit wingorbit(int k) const ;

   // Centre orbit with row depth r and column depth c (2 <= r <= My+1,
   // 2 <= c <= Mx+1), read and written in canonical Speffz order (the
   // lazy face rotations are taken into account).
   xorbit getorbit(int r, int c) const ;
   void setorbit(int r, int c, const xorbit &x) ;

   // Colour (0..5, index into "ULFRBD") of facelet (row, col) of face f
   // in the usual net orientation; rows and columns run 0..n-1.
   int facelet(int f, int row, int col) const ;

   // Facelet string in Kociemba order: faces U R F D L B, each n*n
   // letters row by row, letters naming the colour by its home face.
   std::string tofacelets() const ;
   // Set the whole cube from such a string.
   void fromfacelets(const std::string &s) ;

   // Parity (0 even, 1 odd) of the wing permutation at depth k+2.
   int wingparity(int k) const ;

   // Rename colours: colour c becomes sigma[c] everywhere (centres,
   // centre-centres, corners, middle edges, wing ids).
   void relabel(const int sigma[6]) ;

   // True when every face is one colour (the cube is solved).
   bool solved() const ;

   // Print the cube as a net (small n only).
   void show() const ;

   // Wing helpers (brobdicube conventions): colours of wing id p, and
   // the slot holding the other sticker of the same physical wing.
   static const int colors_of_wings[24][2] ;
   static const int PARTNER[24] ;

private:
   void wings_cycle(int p1, int p2, int p3, int p4, int dep) ;
   void wings_cycle2(int p1, int p2, int p3, int p4, int dep) ;
   void rot4hor(int f1, int o1, int f2, int o2, int f3, int o3,
                int f4, int o4, int dep) ;
   void rot2hor(int f1, int o1, int f2, int o2, int f3, int o3,
                int f4, int o4, int dep) ;
   void rot4ver(int f1, int o1, int f2, int o2, int f3, int o3,
                int f4, int o4, int dep) ;
   void rot2ver(int f1, int o1, int f2, int o2, int f3, int o3,
                int f4, int o4, int dep) ;
   void rot4ver2(int f1, int o1, int f2, int o2, int f3, int o3,
                 int f4, int o4, int dep) ;
   void rot2ver2(int f1, int o1, int f2, int o2, int f3, int o3,
                 int f4, int o4, int dep) ;
   // Map centre-region coordinates (x = column, y = row, both 1..n-2)
   // to orbit grid coordinates (ox, oy) and quadrant oz (4 = the
   // centre-centre of an odd cube).
   void coordtospeffz(int x, int y, int &ox, int &oy, int &oz) const ;
   // Edge facelet at position j (1..n-2, clockwise) of edge q of face
   // f: its slot and orbit, or k = -1 for an odd cube's middle edge.
   void edgeslot(int j, int &k, bool &first) const ;
} ;

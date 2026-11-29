#pragma once
// An independent, obviously-correct sticker simulator for testing.
// Stickers are points in 3D (odd coordinates, faces at +-n); a turn of
// layer k of face f rotates the points in that layer by a quarter turn
// about f's axis.  The move semantics are those of cpp/onion.cpp's
// simulator (checked against twsearch).  O(n^2) per move; tests only.
#include <array>
#include <string>
#include <vector>
#include "moves.h"

class StickerCube {
public:
   explicit StickerCube(int n) ;
   void move(const mv &m) ;
   // Colour of facelet (row, col) of face f ("ULFRBD" index) in the
   // usual net orientation.
   int facelet(int f, int row, int col) const ;
   std::string tofacelets() const ;   // Kociemba order U R F D L B
private:
   typedef std::array<int, 3> V3 ;
   int n ;
   std::vector<int> st[6] ;
   V3 point(int f, int row, int col) const ;
   void rc(int f, const V3 &p, int &row, int &col) const ;
   int faceOf(const V3 &p) const ;
} ;

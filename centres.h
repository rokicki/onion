#pragma once
// Where the centre solver reads centre orbits from.  Two versions:
//   SlowCentres: the full cube, updated by every move (O(n) a move).
//   FastCentres: lazy per-layer perms (fastcentres.h), O(1) a move.
// The solver itself is the same for both; only these calls differ.
#include <vector>
#include "xcube.h"

class Centres {
public:
   virtual ~Centres() {}
   // A band (rows lo..hi, deep layers hi+1..H) is about to start.
   virtual void beginBand(const std::vector<int> &, const std::vector<int> &) {}
   // The band, and its same-band leftovers, are done.
   virtual void endBand() {}
   // Current colours of centre orbit (r, c).  The fast version can only
   // answer for the band's hook orbits before its first move, and for
   // its same-band and middle-line orbits at any time.
   virtual xorbit get(int r, int c) const = 0 ;
   // Every move of the centre phase is reported here.
   virtual void turn(const mv &) {}
   // Can get() answer for any orbit at any time?
   virtual bool exact() const { return false ; }
} ;

class SlowCentres : public Centres {
public:
   explicit SlowCentres(const xcube &cube_) : cube(cube_) {}
   xorbit get(int r, int c) const override {
      return cube.getorbit(r, c) ;
   }
   bool exact() const override { return true ; }
private:
   const xcube &cube ;
} ;

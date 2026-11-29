#pragma once
// Optional (make CERT=1, run with -C dir): the oblique orbits of the
// inner subcube by the certified pair stages of
// https://github.com/rokicki/obliques (certificate/oblique, the P = 80
// small form, about 60 MB as a git download; -C get fetches it).
//
// A chiral pair (p, q) / (q, p), p < q, is solved in four stages, each
// a table line written on the pair (2,3)/(3,2) with depths 1..3
// (depth 2 -> p, 3 -> q): 1ud (U and D colours home), 2ud, then, once
// every pair is through those, 3ax and 4op (every colour home).  The
// stage lines keep the other oblique orbits as the stage requires
// (U, ring and D sets in 1ud/2ud; faces in 3ax/4op); they may move the
// x-centres, middle lines and wings, and change wing parity (wings are
// then solved by the certified wing stages, which take odd orbits).
//
// The tables are rebuilt from the small certificate as certsolve does:
// every symmetric image of every kept line seeds its position, then a
// search by levels over the stage moves (single turns that keep the
// other obliques) gives every position its length; a position's moves
// are stage moves down the lengths, then the kept line it reaches.
// Lengths and kept-line indices are cached on disk (about 1.6 GB; the
// first build is single-threaded and long).
//
// Bound (certsolve's boundary choice): at the boundaries 1ud/2ud and
// 3ax/4op the first stage's line may be replaced by a symmetric copy, an
// action (a face turn or a pool algorithm, pools/*.cls) then the line,
// or two actions then the line, so that 1ud + 2ud <= 33 and 3ax + 4op
// <= 38: 71 per pair.  69 per pair is proved, though not yet that this
// search finds it; worst-case plans use 69 tentatively.  The plain table lines are tried first; the
// search runs only when they exceed the budget (rare), and its actions
// are built on first use.
#include <memory>
#include <string>
#include "inner.h"

class CertOblique : public InnerSolver {
public:
   CertOblique() ;
   ~CertOblique() override ;
   // certDir: the certificate/ directory (pools/ beside it).
   bool load(const std::string &certDir, const std::string &cacheDir,
             std::string &err) ;
   void solve(Centres &cen, MoveSink &sink, int n,
              const std::vector<int> &rows, const xorbit &ref) override ;
   double cost(int k, bool odd, bool worst) override ;
   std::string name() const override ;
   bool obliquesOnly() const override { return true ; }
   bool keepsWingParity() const override { return false ; }
   int pairBound() const ;
   // Fetch the repository's certificate/ and pools/ into dir (git
   // sparse clone) unless already there; returns the certificate dir.
   static std::string fetch(const std::string &dir, std::string &err) ;
   struct Impl ;
private:
   std::unique_ptr<Impl> impl ;
} ;

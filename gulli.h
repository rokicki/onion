#pragma once
// Optional (make GULLI=1, run with -G datadir): gullicube's centre
// solver (https://github.com/rokicki/gullicube; pair beams, diagonal
// and mid beams with finish tables, one merge) as the inner-subcube
// solver.  Only its centre part is used.  The inner subcube of depths
// lo..n/2 is copied into an m-cube (m = 2k + 2, or 2k + 3 for odd n,
// k = n/2 - lo + 1), solved there, and the moves are mapped back: face
// turns stay face turns, slice depth d becomes d + lo - 2 (the m-cube's
// middle layer is the cube's).  In average mode the same solver does
// each band's same-band square, depths lo..hi (k = hi - lo + 1), when
// cheaper than the 3-cycle leftovers (an even m-cube when the onion
// solved the band's middle line).  Its
// centre algorithms keep everything but their target orbits on the
// reference cubes, so wings, corners and outer centres are untouched
// (and checked by the slow solves).  Single-threaded here.
//
// No proven bound: worst-case plans ignore it.
#include <map>
#include <memory>
#include <vector>
#include <string>
#include "inner.h"

class GulliInner : public InnerSolver {
public:
   GulliInner() ;
   ~GulliInner() override ;
   // Load the data (*.cls) from dataDir for cubes of parity odd; beam
   // width (gullicube -b; 0 = gullicube's time budget: probes, then the
   // widest width predicted to fit).  False and a message on failure.
   bool load(const std::string &dataDir, bool odd, int width,
             std::string &err) ;
   void solve(Centres &cen, MoveSink &sink, int n,
              const std::vector<int> &rows, const xorbit &ref) override ;
   double cost(int k, bool odd, bool worst) override ;
   std::string name() const override ;
   // Merged centre moves for a random inner subcube of k depths.
   long sample(int k, unsigned long long seed) ;
   std::string costFile ;   // cache of sampled costs
   // Start the budget's clock (each solve; load() starts it too, so
   // the first solve's budget includes loading, as in gullicube).
   void startClock(bool first) ;
   double budget = 0 ;      // seconds from start (0: 10 + 50 n/1024)
   int lastWidth = 0, finalWidth = 0 ;   // best solve's width, last tried
   struct Impl ;
private:
   std::unique_ptr<Impl> impl ;
   int width = 0 ;
   bool odd = false ;
   double tStart = 0 ;
   std::map<int, double> costs ;   // k -> average moves
   bool costsRead = false ;
} ;

// gullicube's corner and wing phases (corners: brobdicube's solver;
// wings: one beam per depth over mined wing algorithms with the centres
// free, a finish table and a 3-cycle fallback).  Only the wing data is
// loaded (wing3.cls, wing_d6c.cls).  The moves leave the corners and
// wings solved and scramble the centres; for solvers that do the
// centres afterwards (quad).  Even n only.
struct mv ;
struct xcube ;
class GulliEdges {
public:
   GulliEdges() ;
   ~GulliEdges() ;
   bool load(const std::string &dataDir, int threads, std::string &err) ;
   // Moves solving the corners of cube (cube unchanged).
   std::vector<mv> corners(const xcube &cube) ;
   // Moves solving the wings of cube (corners solved; cube unchanged).
   std::vector<mv> wings(const xcube &cube, int width) ;
   struct Impl ;
private:
   std::unique_ptr<Impl> impl ;
} ;

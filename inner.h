#pragma once
// The inner subcube: the innermost band runs no onion (it has no deep
// layers), so every centre orbit (r, c) with lo <= r, c <= n/2, and for
// odd n its middle-line orbits (r, mid), is solved directly before any
// band.  By default the 3-cycle leftover solvers do it (onion.cpp); an
// InnerSolver (optional, e.g. gullicube's centre solver, GULLI=1) can
// take over.  Its moves may disturb anything outside the subcube
// (still unsolved then).  One that solves only the oblique orbits
// (obliquesOnly) leaves the x-centres and middle lines to the leftover
// solvers; one that may change wing parity (!keepsWingParity) needs
// the certified wing solver, which solves odd orbits too.
#include <string>
#include <vector>
#include "centres.h"
#include "sink.h"
#include "xorbit.h"
#include "moves.h"

struct xcube ;

class InnerSolver {
public:
   virtual ~InnerSolver() {}
   // Solve the inner subcube rows[0]..n/2 (ascending depths) to the
   // reference colours ref; moves go to sink.
   virtual void solve(Centres &cen, MoveSink &sink, int n,
                      const std::vector<int> &rows, const xorbit &ref) = 0 ;
   // Moves for an inner subcube of k depths (n odd: with its middle
   // line): average, or a proven bound when worst.
   virtual double cost(int k, bool odd, bool worst) = 0 ;
   virtual std::string name() const = 0 ;
   virtual bool obliquesOnly() const { return false ; }
   virtual bool keepsWingParity() const { return true ; }
   // Leaves wings, corners and middle edges alone (so the edges may be
   // solved first: FreeEdgeSolver)?
   virtual bool keepsEdges() const { return false ; }
} ;

// Wings, corners (and on odd n the middle edges) with the centres free:
// for plans whose whole centre solve is one inner subcube (by a solver
// that keeps wings and corners), the edges go first by this and the
// centres after.  Average case only (no proven bound).
class FreeEdgeSolver {
public:
   virtual ~FreeEdgeSolver() {}
   // Moves solving the edges and corners of cube (cube unchanged).
   virtual std::vector<mv> solve(const xcube &cube) = 0 ;
   virtual std::string name() const = 0 ;
} ;

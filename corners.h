#pragma once
// Corners (and, for odd n, the middle edges), after brobdicube's
// cornersolver: iterative deepening with hashed pruning tables, using
// outer face turns only, so solved centres stay solved (a face turn
// keeps a one-colour face one colour) and wings stay paired.
//   even n: corners only (optimal, at most 11 moves)
//   odd n:  two phases like Kociemba's: reach <U,D,F2,B2,L2,R2>, then
//           solve within it, trying more phase-1 solutions until the
//           total is at most 20 (bounded effort; 20 if run to the end).
//           The centre-centres must already be home.  (Also the final
//           frame solve of the wings, on a 7x7x7 stand-in.)
#include "sink.h"
#include "xcube.h"

// Solve the 3x3x3 part.  Returns the number of moves.
ll solveCorners(xcube &cube, MoveSink &sink) ;

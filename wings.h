#pragma once
// Wing solving, after brobdicube's wingsolver: every wing orbit is
// solved with 3-cycles from a base set of 87 algorithms (all 24
// rotations and inverses give all 4048 3-cycles).  A 3-cycle needed by
// several orbits is done once, with its slice moves repeated at every
// depth that needs it (batching).  The algorithms only touch wings of
// the slice depth, and keep every centre on its face, so solved
// centres, corners and middle edges stay solved.
//
// Wing parity: 3-cycles are even, so an odd wing orbit is first fixed
// with one slice quarter turn (fixWingParity, before the centres).  An
// orbit made odd later (certified pair lines) is fixed after the
// centres by S D2 S D2 S D2 S D2 S, S = a quarter turn of the slice of
// every such orbit: 4 + 5 per odd orbit, keeping every centre colour,
// the corners, middle edges and the other orbits (fixWingParityAfter).
//
// 3-cycle count: the solver (cycles.cpp) places two pieces with each
// 3-cycle, or merges a 2-cycle into another even cycle; either lowers
// need = (24 - odd cycles) / 2 by one, so an orbit takes need <= 12
// 3-cycles (the fewest possible).
//
// Library: for each 3-cycle, the line with the least slice moves +
// w x outer moves, from brobdicube's algorithms and (with -C) the
// certificate's wing algorithms and 3-cycle lines (wing/cycles.txt,
// longest 12, so at most 144 moves an orbit); the solve keeps the w
// that merges shortest.  (The certificate's staged wing method, 162,
// or 155 on even orbits, is dominated and not used.)

#include "sink.h"
#include "stage.h"
#include "xcube.h"

// More wing algorithms from outside (cert.cpp, optional): lines of
// tokens (depth 1 outer, 2 the orbit's slice), each keeping every
// centre colour, the corners, middle edges and other wing orbits; the
// 3-cycles among them join the library.
struct WingPlanner {
   virtual ~WingPlanner() {}
   virtual std::vector<std::vector<Tok>> lines() const = 0 ;
   // Pair lines (depth 2 one orbit, depth 3 another), all images.
   virtual std::vector<std::vector<Tok>> pairLines() const { return {} ; }
} ;

// Make every wing orbit's permutation even (one slice turn each).
// Returns the number of moves.
// Depths skipFrom and deeper are skipped (an inner solver that changes
// wing parity solves them; they get the fix after the centres).
ll fixWingParity(xcube &cube, MoveSink &sink, int skipFrom = 1 << 30) ;

// The same after the centres, keeping them (see above).
ll fixWingParityAfter(xcube &cube, MoveSink &sink) ;

// Solve all wings (orbits left odd get the parity fix first).  Returns
// the number of moves.
// The library is chosen for the number of orbits and the mode (worst:
// lowest proven bound, else lowest expected moves; chooseWingLib).
ll solveWings(xcube &cube, MoveSink &sink,
              const WingPlanner *cert = nullptr, bool worst = false) ;
int chooseWingLib(double orbits, bool worst, const WingPlanner *cert) ;

// Expected moves of solveWings for `orbits` random (even) wing orbits.
// Slice moves are paid per orbit; the outer moves of an algorithm are
// paid once per round in which some orbit needs it, so the expected
// number of distinct 3-cycles per round is estimated from sampled
// per-round frequencies.
// The library is the one chooseWingLib picks (as the solve does).
double estimateWingMoves(double orbits, int samples, bool worst,
                         const WingPlanner *cert = nullptr) ;
// The same for library wi alone (-1 past the last).
double estimateWingLib(int wi, double orbits, int samples, bool worst,
                       const WingPlanner *cert = nullptr) ;

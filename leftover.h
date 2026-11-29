#pragma once
// Leftover centre orbits: those the onion does not handle (both depths
// in one band, including the x-centres (d,d), and for odd n every
// orbit on the middle line).  Each is solved on its own with pure
// 3-cycles: commutators [P, Y W Y'] of two slices P and W and an outer
// setup Y, which move exactly three centre stickers of one orbit and
// nothing else on the centres.  The library is completed to all 4048
// 3-cycles by conjugating with outer and slice moves.
//
// Four libraries, measured on a probe cube with depths 2 and 3 (or the
// middle): orbit (row 2, col 3), (row 3, col 2), x-centre (2,2), and
// middle line (row 2, col middle).  Tokens use depth 1 = outer,
// 2 = the smaller orbit depth, 3 = the larger (or the middle).
//
// Planning.  The colours fix a target permutation needing the fewest
// 3-cycles, (24 - odd cycles) / 2 <= 12 (planTarget).  Every 3-cycle
// has up to 32 realisations (commutators and their conjugates, at most
// 2 tokens over its shortest), and a beam over the order of the useful
// 3-cycles (those that lower the count) and their realisations keeps
// the plans with the fewest merged moves, so that setups of
// consecutive 3-cycles cancel.  Random orbit, beam 4: 63.4 merged
// moves (the fixed plan: 77.3 raw); proven worst 12 x the longest
// realisation (168).
//
// Mirror pairs.  Orbits (r, c) and (c, r) are solved together: a
// commutator of slices at r and c can make a 3-cycle on each, so one
// step advances both (the pair library: about 84,000 such pairs of
// 3-cycles in at most 14 tokens).  The pair planner works on colours,
// where about 18% of all 3-cycles lower the count (against about 1%
// for one target permutation): the count is (24 - fixed - most odd
// cycles in the colour graph) / 2, any parity being free.  The pair
// plan or the two single plans is used, whichever is shorter: random
// pair about 104 moves against 128.
#include <string>
#include <vector>
#include "sink.h"
#include "stage.h"
#include "centres.h"

struct CycleAlg {
   std::vector<Tok> toks ;   // empty if not available
} ;

// One realisation of a 3-cycle as layer turns of the probe: axis,
// layer counted from the positive side, quarter turns that way.
struct LayerTurn { uchar axis, lay, q ; } ;
struct PairAlg {
   int i0, i1 ;              // 3-cycles on orbits (r, c) and (c, r)
   std::vector<Tok> toks ;
   std::vector<LayerTurn> turns ;
} ;
struct Realisation {
   std::vector<Tok> toks ;
   std::vector<LayerTurn> turns ;
   int merged ;              // merged length on its own
} ;

// A planner from outside for one orbit type (cert.cpp, optional): the
// tokens (depth 1 outer, 2 the orbit depth, 3 the middle layer) that
// bring colour orbit x to ref, with a proven bound on their number.
struct OrbitPlanner {
   virtual ~OrbitPlanner() {}
   virtual void plan(const xorbit &x, const xorbit &ref,
                     std::vector<Tok> &out) const = 0 ;
   virtual int worst() const = 0 ;
   virtual std::string name() const = 0 ;
} ;

class LeftoverSolver {
public:
   LeftoverSolver() ;
   // Solve centre orbit (r, c) of cube to colours ref, emitting moves.
   // Returns the number of 3-cycles used.
   int solve(Centres &cen, MoveSink &sink, int n, int r, int c,
             const xorbit &ref) ;
   // Solve the mirror orbits (r, c) and (c, r), r < c, neither on the
   // middle line: the pair plan or the two single plans, whichever is
   // shorter.  Returns the number of 3-cycle steps.
   int solvePair(Centres &cen, MoveSink &sink, int n, int r, int c,
                 const xorbit &ref) ;
   // Average length (moves) of the library 3-cycles of each type.
   double avgLength(int type) const ;
   // Moves to solve an orbit of a type (4: a mirror pair, both orbits):
   // the sampled average, or (worst) a proven upper bound.
   double sampleMoves(int type, int samples, bool worst) const ;
   // Type of orbit (r, c) of an n-cube (0..3, see TYPES).
   static const int PAIR = 4 ;
   static int orbitType(int n, int r, int c) ;
   // The 3-cycles that bring orbit x to ref (cycle indices).
   static std::vector<int> planCycles(const xorbit &x, const xorbit &ref) ;
   // A target permutation for x needing the fewest 3-cycles (orb[i] =
   // the slot the sticker now at i must go to; even).
   static std::vector<int> planTarget(const xorbit &x, const xorbit &ref) ;
   // Moves for orbit x of a type: a beam of width `beam` over the
   // order of the useful 3-cycles and their realisations, scored by
   // merged length; returns the merged length, tokens in *out.
   int planMoves(int type, const xorbit &x, const xorbit &ref, int beam,
                 std::vector<Tok> *out) const ;
   // Moves for the mirror orbits (r, c) and (c, r), r < c (x0, x1;
   // tokens 2 = r, 3 = c): a beam over their joint colour state using
   // pair commutators and single realisations; merged length returned.
   int planPair(const xorbit &x0, const xorbit &x1, const xorbit &ref,
                int beam, std::vector<Tok> *out) const ;
   // Fewest 3-cycles that solve colour orbit x (to ref).
   static int colourCostForTest(const xorbit &x, const xorbit &ref) ;
   int beam = 4 ;            // 0: the old fixed plan
   int pairBeam = 1 ;        // 0: no pair plans
   // optional planners for types 2 (x-centres) and 3 (middle line)
   const OrbitPlanner *external[4] = {nullptr, nullptr, nullptr, nullptr} ;
   std::string cacheFile ;   // where sampled averages are kept
private:
   std::vector<CycleAlg> lib[4] ;
   std::vector<std::vector<Realisation>> reals[4] ;
   void build(int type) ;
   void buildReals(int type) ;
   std::vector<PairAlg> pairs ;
   void buildPairs() ;
   int pairPlan(const xorbit &x0, const xorbit &x1, const xorbit &ref,
                std::vector<Tok> &toks, int &steps) const ;
} ;

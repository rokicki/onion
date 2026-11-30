#pragma once
// Move-count estimates for any n (up to about 2^31) without solving.
//
// Centres (onion): a stage costs a fixed part, plus two turns per deep
// column (each on its own layer, so each adds exactly one merged
// move), plus per row-pattern group a setup / pre / post overhead that
// merges with its Gray-code neighbours.  The overhead depends only on
// which (pattern, side) groups occur, so it is measured by running the
// real stage executor into a move counter, with one representative
// column per group:
//   * D <= 256 deep layers: real hook orbits (random states, planned
//     exactly as in the solver);
//   * larger D: groups drawn with their probability of occurring,
//     1 - (1 - P(pattern))^D, from per-stage bit probabilities that
//     are sampled once per chain; cached per (width, D bucket).
// In worst-case mode (-w) every pattern occurs (as many as there are
// columns).  Leftovers, wings, wing parity and corners use sampled
// per-orbit costs (worst case: the largest seen or a bound).
#include <map>
#include <ostream>
#include "onion.h"

// Print the estimated move count for size n (opt.bands.worst selects
// worst case instead of average; opt.planner the band layout).
void printEstimate(ll n, Chain &chain, LeftoverSolver &left,
                   const OnionOptions &opt, std::ostream &out) ;

// A band layout and its estimated costs.  For very large n (over 2e6
// depths) the layout itself is not kept, only the width histogram.
struct BandPlan {
   double onion = 0, leftover = 0 ;   // band-dependent costs
   ll bands = 0 ;                     // bands with an onion part
   std::map<int, double> widthHist ;  // width -> number of bands
   std::vector<Band> layout ;         // innermost first
   // the layout as runs (width, chain, count), innermost first
   struct Run { int w, chain ; double count ; } ;
   std::vector<Run> runs ;
   void addRun(int w, int chain, double count) {
      if (!runs.empty() && runs.back().w == w && runs.back().chain == chain)
         runs.back().count += count ;
      else
         runs.push_back({w, chain, count}) ;
   }
   // e.g. "1x1 2x3 3x5 4x6* ..." (* = second chain)
   std::string runString() const ;
   bool exact = true ;
} ;

// Optimal layout by dynamic programming over the number of finished
// depths D: f(D + w) = min f(D) + cost(w, D), with the measured band
// cost (onion and same-band leftovers) and a choice of chain per band.
// Widths are tried up to a little past the best cost per depth (which
// is convex in w), never past opt.dpWmax.  Exact up to 2e6 depths;
// beyond that, 1% segments of D each use their best width.
BandPlan dpBands(ll n, std::vector<Chain *> chains, LeftoverSolver &left,
                 const OnionOptions &opt) ;

// The greedy layout (makeBands rule), costed the same way.
BandPlan greedyBands(ll n, std::vector<Chain *> chains,
                     LeftoverSolver &left, const OnionOptions &opt) ;

// Band cost minus its 2 D L column turns: simulated for w <= 12,
// from a fitted model above.
double bandOverhead(Chain &chain, int w, ll D, int odd, bool worst) ;

// Print the overhead model, its check against simulations at w = 13
// and 14, and the cost per depth as a function of w for several D.
void modelReport(Chain &chain, bool odd, bool worst, LeftoverSolver &left,
                 std::ostream &out) ;

// Proven upper bound on the moves (raw, hence also merged) of a whole
// solve of an n-cube with this band layout, for any position.
double worstCaseBound(ll n, const std::vector<Band> &layout,
                      Chain &chain, LeftoverSolver &left,
                      const OnionOptions &opt) ;

// Proven upper bound on the raw moves of one onion band.
double worstBandMoves(Chain &chain, int w, ll D, bool odd) ;

// Estimated merged moves of one onion band of the chain: w rows, D
// deep layers, odd = whether the cube has a middle layer.
double estimateBand(Chain &chain, int w, ll D, int odd, bool worst) ;
// Make the greedy layout choose widths by exact band costs (average
// case); -cgw: back to the cg model alone.
void installExactWidths(OnionOptions &opt, LeftoverSolver &left) ;

// The inner-subcube solver a plan uses (worst: only one with a proven
// bound); null for the leftover solvers.
InnerSolver *innerFor(const OnionOptions &opt, bool worst) ;
// Average mode: is a band's same-band square solved by opt.square (its
// expected cost below the leftover solvers')?
bool squareBand(const OnionOptions &opt, LeftoverSolver &left, ll n, int w,
                ll D) ;
// First depth of the inner subcube if its solver changes wing parity
// (those depths skip the early wing parity fix), else 1 << 30.
// Does this layout solve the edges first, frame free (one inner subcube
// covering every depth, average mode, a FreeEdgeSolver and an inner
// solver that keeps edges)?  Then the estimate charges freeEdgeCost in
// place of wing parity, wings and the frame.
bool freeEdgesPlan(ll n, const OnionOptions &opt,
                   const std::vector<Band> &layout) ;
double freeEdgeCost(ll n) ;

int innerParityFrom(ll n, const OnionOptions &opt, bool worst,
                    const std::vector<Band> &layout) ;

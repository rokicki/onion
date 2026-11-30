#pragma once
// Expected merged moves of one onion band, by formula (average case).
//
// A band runs every stage of the chain in turn.  A stage is
//     head  (C on the rows)
//     one block per row-pattern group that occurs, in Gray order
//         (setup A on the group's rows, pre, its column turns, post,
//          A undone)
//     tail  (pre, the rows turned, post, C undone with its fixes).
// Merged moves = sum over runs of same-axis moves of the number of
// layers with a nonzero net turn.
//
// Units.  The joints J (first head; tail + next head; last tail) and
// the blocks.  A block is "opaque" if it has moves on two axes, else
// "transparent": then all its moves are on the column axis and (this
// is checked) their net is zero except its column turn, so alone it
// merges to 1 move and inside a run it only adds its column turn.  The
// column turns are on distinct deep layers and never cancel, so runs
// interact only between consecutive opaque units X, Y, and only
// through what lies between them: nothing, or one or more transparent
// blocks (which act alike).  Hence, exactly,
//     merged = sum of merged(unit) over all units
//            + sum over consecutive opaque units X, Y of
//                  I(X, Y, t)   (t = some transparent block between)
//            + the column turns beyond one per group,
// with I(X, Y, t) = merged(X [t] Y) - merged(X) - merged(Y) [- 1].
// Rows are interchangeable, so a block depends only on how many rows
// it selects, and I(block g, block h) on |g & h|, |g - h|, |h - g|.
// Everything is measured by running the real stage executor into a
// merge counter; checkBandMath confirms the split on concrete bands.
//
// Probabilities.  Each hook bit is on independently with its exact
// per-stage probability (Planner::bitProbabilities), so a column's
// near pattern is p with probability qn(p) = pn^|p| (1 - pn)^(w - |p|),
// likewise its far pattern (pf), and the columns are independent.
// With a(S) = P(no group in S occurs) = ((1 - Qn(S)) (1 - Qf(S)))^D:
//     P(x, y occur, S does not) = a(S) - a(S+x) - a(S+y) + a(S+x+y).
// For consecutive opaque g, h with B the groups strictly between and
// B_O its opaque ones: nothing between = the formula with S = B; some
// transparent block between = (S = B_O) - (S = B).  First and last
// opaque groups likewise.  (odd: 0 even n; 1 a middle layer turned in
// group 0, which then always occurs; 2 a middle layer turned with the
// row pattern of the middle-line orbits' bits, one more column with
// a(S) gaining the factor 1 - Qm(S).)  The 1 - Q factors are sums of q outside
// S (prefix and suffix sums of positive terms, no cancellation), the
// differences use log1p and expm1, and the sum over h stops once
// a(B_O) < 1e-16, which bounds the total of the remaining terms for
// that g (times the largest I).
#include <array>
#include "chain.h"

// P(a hook bit is on) for each phase, stage and role 0/1, and (index
// 2) P(a middle-line bit is on): exact counts over all start states of
// each phase planner (Planner::bitProbabilities); each phase starts
// uniform over its class states.
const std::vector<std::vector<std::array<double,3>>> &bitProbs(Chain &chain) ;

// Expected merged moves of a band of width w with D deep layers (the
// 2 D L column turns included).  errBound gets a bound on the one
// effect the split leaves out: units interacting across a joint that
// merges to a single run (it needs a stage whose groups after its last
// opaque one all reduce to their columns, so it is rare once D w is
// more than a few).
double expectedBandMoves(Chain &chain, int w, ll D, int odd,
                         double *errBound = nullptr) ;

// A cheap lower bound on expectedBandMoves (every interface replaced by
// the smallest one into a group of that size; O(w^3) a stage), for
// pruning.
double lowerBandMoves(Chain &chain, int w, ll D, int odd) ;

// Check the split against the stage executor on `trials` random
// concrete bands, and the probability identities; returns the number
// of failures (0 expected).
int checkBandMath(Chain &chain, int w, ll D, int odd, int trials) ;

// expectedBandMoves as the planner uses it: exact for D <= 64, above
// that a cubic in log D through grid points 2^(1/8) apart (error well
// under a move); grid values are computed when needed and kept for the run.
double plannedBandMoves(Chain &chain, int w, ll D, int odd) ;

// Merged moves of a band with every row pattern present (the worst
// case once 2D + [odd] >= 2^w; -1 below that or past w = 30): the
// fixed Gray walk, exactly, 2 D L column turns included (its step
// counts in closed form when only the empty pattern is transparent;
// REFSOLVE_WALKDIRECT=1 walks the 2^w patterns instead, for checking).
double allPatternsBandMoves(Chain &chain, int w, ll D, int odd) ;

// Proven worst case of a band once 2D + [odd] >= 2^w (-1 otherwise, or
// past w = 30): allPatternsBandMoves plus, per stage, the most that
// leaving groups out can add: up to w = 22 an exact maximum over the
// sets of groups present (a dynamic program along the Gray order),
// beyond that an upper bound on it by classes of patterns.
// compareGainBounds: both, summed over the stages (the bound must be at
// least the exact value; checked).
double worstAllBandMoves(Chain &chain, int w, ll D, int odd) ;
void compareGainBounds(Chain &chain, int w, double &exact, double &bound) ;

// Check, on the band tables, that leaving groups out never costs more
// than every group present (same number of columns): all subsets for
// w <= 4, else `trials` random removal orders per stage (every prefix).
// Returns the number of violations; worstGain gets the largest
// (cost with fewer groups - cost with all), which should be <= 0.
int checkAllPatterns(Chain &chain, int w, int trials,
                     double *worstGain = nullptr) ;

void bandJointInfo(Chain &chain, int w) ;   // diagnostics

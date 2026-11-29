#pragma once
// Backward reachable sets for one phase (one key, one stage sequence).
//
// A phase key such as "001111" or "xx0011" gives each colour a class
// ('x' = inactive, already solved).  The state of an orbit is the
// class string over the active positions, ranked with multinomial
// coefficients.  W[s] is the set of states at stage s from which the
// remaining stages s..L-1, each applied "off" (rp) or "on", can reach
// the target.  A plan picks off/on per stage while staying inside W.
#include <string>
#include <vector>
#include "stage.h"

class Planner {
public:
   // off[s], on[s]: menus of stage s; target: colours of the solved
   // orbit after the last stage; key: the phase key.
   void build(const std::vector<P24> &off, const std::vector<P24> &on,
              const xorbit &target, const std::string &key) ;
   int stages() const { return L ; }
   // Rank of colour state x at stage s (its active positions).
   uint64_t encode(int s, const xorbit &x) const ;
   // Is colour state x, at stage s, inside W[s]?
   bool canReach(int s, const xorbit &x) const ;
   // The greedy plan (bit s set: stage s on) of colour state x at stage
   // 0: a stage is on only when off would leave W.  Results are kept
   // per state, so each start state is planned once.
   uint64_t greedyPlan(const xorbit &x) const ;
   uint64_t greedyPlanRank(uint64_t r) const ;   // same, by rank
   // Exact probability that each stage is on, for a uniformly random
   // start state (every rank equally likely).
   std::vector<double> bitProbabilities() const ;
   // Number of states (size of the ranked space).
   uint64_t states() const { return N ; }
private:
   int L = 0, K = 0, C = 0 ;
   std::string key ;
   std::vector<int> colClass ;               // colour -> class or -1
   std::vector<std::vector<int>> actS, posS ; // active positions
   std::vector<int> cnt0 ;                   // class counts
   std::vector<uint64_t> MT ;                // multinomial table
   uint64_t N = 0 ;
   std::vector<std::vector<uint64_t>> W ;    // bitsets
   std::vector<std::vector<int>> pOff, pOn ;  // compact stage perms
   mutable std::vector<uint64_t> plan0 ;      // greedy plans (memo)
   int midx(const int *c) const ;
   uint64_t rankC(const uchar *x) const ;
   void unrankC(uint64_t r, uchar *x) const ;
   bool get(int s, uint64_t i) const { return W[s][i >> 6] >> (i & 63) & 1 ; }
   bool set(int s, uint64_t i) ;
} ;

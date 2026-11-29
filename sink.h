#pragma once
// Where solution moves go.  Every move the solver makes passes through
// MoveSink::move, which
//   * applies it to the cube (when one is attached),
//   * counts it raw and merged, and
//   * writes it (when output is on, brobdicube style: lines that start
//     with a space).
//
// Merged counting is the metric used throughout the onion work:
// consecutive turns on one axis combine, and a layer whose quarter
// turns sum to 0 mod 4 disappears; a run that becomes empty lets the
// previous run on the stack continue merging.  The run stack is capped
// (old runs are final), which keeps memory bounded.
#include <deque>
#include <ostream>
#include <string>
#include <unordered_map>
#include <vector>
#include "moves.h"

struct xcube ;
class Centres ;

class MergeCounter {
public:
   explicit MergeCounter(int n_ = 0) : n(n_) {}
   void reset(int n_) { n = n_ ; runs.clear() ; total = 0 ; }
   // Account for one more move.
   void add(const mv &m) ;
   // Merged length of everything added so far.
   ll count() const { return total ; }
private:
   struct Run { int axis ; std::unordered_map<int,int> q ; } ;
   int n ;
   std::deque<Run> runs ;
   ll total = 0 ;
} ;

class MoveSink {
public:
   MoveSink(int n, xcube *cube_, std::ostream *out_) ;
   // Emit one move.
   void move(const mv &m) ;
   void move(int face, int dep, int twist) {
      move(mv{dep, (short)face, (short)twist}) ;
   }
   // Start a named phase; per-phase raw and merged counts are kept
   // (a name may recur; its counts are summed).
   void phase(const std::string &name) ;
   // Finish output (flush the last line).
   void finish() ;
   ll raw() const { return nraw ; }
   ll merged() const { return mc.count() ; }
   struct PhaseStat { std::string name ; ll raw, merged ; double secs ; } ;
   // Per-phase counts (merged counts are differences of the running
   // merged total, so a few cancellations at phase seams are credited
   // to the later phase) and wall seconds (to the next mark, the last
   // phase to finish()).
   std::vector<PhaseStat> stats() const ;
   xcube *cube ;
   Centres *centres = nullptr ;          // if set, told of every move
   std::vector<mv> *record = nullptr ;   // if set, moves are appended
private:
   std::ostream *out ;
   std::string line ;
   ll nraw = 0 ;
   MergeCounter mc ;
   struct Mark { std::string name ; ll raw, merged ; double t ; } ;
   std::vector<Mark> marks ;
   double endT = -1 ;   // set by finish()
} ;

#pragma once
// The onion centre solver (slow reference version: every move is
// simulated on the full cube).
//
// Bands go from the centre outwards.  For a band with rows R and deep
// depths D (deeper than R, not the middle), the hook orbits (r, c) and
// (c, r), r in R, c in D, are solved phase by phase: each orbit is
// planned (one on/off bit per stage), then the stages are executed with
// every deep column turned once, grouped by row pattern.  The forced
// part of each stage is a rotation kept in the frame; at the end every
// centre orbit equals `ref`, the solved colours seen through the frame.
// The remaining orbits are solved by LeftoverSolver.
#include "bands.h"
#include "centres.h"
#include "chain.h"
#include "leftover.h"
#include "sink.h"
#include "wings.h"
#include "inner.h"
#include "xcube.h"

struct OnionOptions {
   BandRule bands ;
   bool groupplan = false ;   // -g: group-aware planning
   // All chains (decompositions) available; chains[0] is the primary
   // one, and Band::chain indexes this list.  The DP picks per band.
   std::vector<Chain *> chains ;
   int D2 = 1 << 30 ;         // greedy: chains[1] from D2 deep layers
   bool verbose = false ;
   bool fast = true ;         // false (-S): simulate the full cube
   int planner = 1 ;          // band layout: 0 greedy, 1 DP (default), 2 both
   int dpWmax = 0 ;           // widest DP band (0: 30; was 16 average)
   std::vector<Band> layout ; // if set, the bands to use (from -B dp)
   const WingPlanner *wingCert = nullptr ;  // -C: certified wings
   bool midOnion = true ;     // middle line in the onion (-Lm 0: leftovers)
   InnerSolver *inner = nullptr ;
   // for worst-case plans (a proven bound), if not inner
   InnerSolver *innerWorst = nullptr ;   // the inner subcube (default: leftovers)
   // average mode: each band's same-band square (its mirror pairs and
   // x-centres, and the middle line when the onion leaves it) solved as
   // a (2w+2)-cube by this solver when its expected cost is lower than
   // the leftover solvers' (gullicube; -Iq 0: never)
   InnerSolver *square = nullptr ;
   // average mode: when the plan is one inner subcube (no onion band)
   // and the inner solver keeps edges, the edges first by this, centres
   // free (gullicube's frame-free wings + 3x3; -Fe 0: never)
   FreeEdgeSolver *freeEdges = nullptr ;
} ;

// One hook orbit: row index ri (bit ri of a pattern), deep column index
// ci, role (0: orbit (row, col), 1: (col, row)), and its state in the
// identity frame.
struct Hook { int ri, ci, role ; xorbit x ; } ;

// Plan one phase for all hooks of a band (w rows, D deep columns):
// bits[h] gets one bit per stage (greedy: on only when off cannot
// reach the target; groupplan: choose shared column patterns).  The
// states are in the identity frame and are advanced.
void planPhase(std::vector<Hook> &hooks, int w, int D,
               const std::vector<const StageData *> &sdI,
               const Planner *pl[2], bool groupplan,
               std::vector<uint64_t> &bits) ;

struct OnionStats {
   ll hookOrbits = 0, leftoverOrbits = 0, leftoverCycles = 0 ;
   int bands = 0, squares = 0 ;
   // squares: bands whose square opt.square solved
   bool freeEdges = false ;   // edges solved first, frame free
} ;

// Solve every centre orbit (moves go to sink; orbits are read through
// cen, which the sink must keep informed).  Returns the final colours of a solved orbit (all centre
// orbits equal it, and for odd n so do the centre-centres).
xorbit solveCentres(xcube &cube, MoveSink &sink, Centres &cen,
                    Chain &chain, LeftoverSolver &left,
                    const OnionOptions &opt, OnionStats &st) ;

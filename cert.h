#pragma once
// Optional (make CERT=1, run with -C dir): certified stage solvers for
// the diagonal (x-centre) orbits and the wings, from the concise
// certificates of https://github.com/rokicki/obliques (certificate/
// diagonal, certificate/mid, certificate/wing).
//
// A diagonal stage <solved>..<target> keeps the solved colour groups
// home and brings the target groups home (a group = the four pieces of
// one face colour): none..D, D..U, UD..LFRB (worsts 10 + 16 + 18 =
// 44).  Lines are written on a 6x6x6 (depths 1, 2) and work at every
// depth by renaming the slice; they keep every other centre in place.
//
// Each stage is rebuilt by the certificate's rule: its actions are the
// 18 face turns and every kept line of at most 6 moves under the 48
// cube symmetries and inverted (those that keep the solved groups
// home), each costing its move count; a search by levels from the goal
// and from every symmetric image of every kept line (at that line's
// length) gives each stage position its length.  A position's moves
// are the actions down the lengths, then the kept line it reaches.
// The lines are simulated on our own probe cube, so no slot map to the
// certificate's numbering is needed; the rebuilt worst is checked
// against the longest kept line.  Lengths are cached on disk: the
// first run builds them (single-threaded, long), later runs load them.
#include <memory>
#include <string>
#include <vector>
#include "leftover.h"

struct Probe ;

class CertDiagonal : public OrbitPlanner {
public:
   // mid: the middle-line (T-centre) orbits of odd n instead, from
   // certificate/mid: none..UD, UD..LFRB (worsts 18 + 21 = 39; lines
   // on a 5x5x5, depth 3 = the middle layer).
   explicit CertDiagonal(bool mid = false) ;
   ~CertDiagonal() override ;
   // Read the certificate (certDir = the certificate/ directory), and
   // rebuild or read the stage lengths (cacheDir).  False and a message
   // in err on failure.
   bool load(const std::string &certDir,
             const std::string &cacheDir, std::string &err) ;
   void plan(const xorbit &x, const xorbit &ref,
             std::vector<Tok> &out) const override ;
   int worst() const override ;
   std::string name() const override ;
   struct Stage ;
private:
   bool mid ;
   std::unique_ptr<Probe> probe ;
   std::vector<std::unique_ptr<Stage>> stages ;
} ;

// Wing algorithms (certificate/wing/actions.txt: 5,332, one per wing
// permutation, depth 1 outer, 2 the orbit's slice; and, when present,
// wing/cycles.txt: the shortest known line for each 3-cycle, longest
// 12), each keeping every centre colour home and the corners, middle
// edges and other wing orbits in place.  Their 3-cycles join the
// 3-cycle wing solver's library (wings.h): at most 12 x 12 moves an
// orbit.  (The certificate's staged wing method is not used: 162, or
// 155 on even orbits, against 144.)  wing/relpairs.txt (768 classes,
// expanded under the 48 symmetries and inversion): pair lines doing a
// 9-move relative 3-cycle on each of two orbits in at most 17.
#include "wings.h"

class CertWing : public WingPlanner {
public:
   CertWing() ;
   ~CertWing() override ;
   bool load(const std::string &certDir, const std::string &cacheDir,
             std::string &err) ;
   std::vector<std::vector<Tok>> lines() const override ;
   std::vector<std::vector<Tok>> pairLines() const override ;
   std::string name() const ;
} ;

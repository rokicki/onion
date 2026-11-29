#pragma once
// Chains of phases.  A chain file has one line per phase,
//    KEY  netfile
// e.g. "001111 hg5_001111.txt"; a net file has one stage per line.
// Net paths are relative to the chain file's directory.
//
// The chain caches what depends only on (phase, frame): measured stage
// data and planners.  Planners are built once per phase, in the
// identity frame: a stage run in frame R is the identity-frame stage
// conjugated by the rotation rho(R), so an orbit state x in frame R is
// planned as rho^-1 x in the identity frame.  (This is checked.)
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "planner.h"
#include "stage.h"

struct Phase {
   std::string key ;
   std::vector<Stage> net ;
} ;

class Chain {
public:
   explicit Chain(const std::string &file) ;
   std::string name ;
   std::vector<Phase> phases ;
   int totalStages() const ;
   // Stage data of stage s of phase ph executed in frame R.
   const StageData &stageData(int ph, int s, const Frame &R) ;
   // Stage data of a whole phase started in frame R (frames advance).
   std::vector<const StageData *> phaseData(int ph, const Frame &R) ;
   // Planner for phase ph in the identity frame, for a solved orbit
   // whose colours (in the identity frame) are refI, for role 0 or 1.
   const Planner &planner(int ph, const xorbit &refI, int role) ;
   // Middle-line orbits (odd n): the menus of phase ph's stages in the
   // identity frame (middle layer's row bit off, on), and the planner
   // for a solved orbit with colours refI.
   struct MidMenus { std::vector<P24> off, on ; } ;
   const MidMenus &midMenus(int ph) ;
   const Planner &midPlanner(int ph, const xorbit &refI) ;
   // Colours of a solved orbit after phase ph started in frame R.
   xorbit refAfter(int ph, const Frame &R, const xorbit &ref) ;
private:
   std::map<std::string, StageData> sdCache ;
   std::map<std::string, std::unique_ptr<Planner>> plCache ;
   std::map<std::string, bool> checked ;
   std::map<int, MidMenus> midCache ;
   void checkConjugate(int ph, const Frame &R) ;
} ;

// Colours of a solved orbit after a stage's rotation rp.
xorbit rotateRef(const P24 &rp, const xorbit &ref) ;

#pragma once
// Onion stages: parsing, execution, and measurement.
//
// A stage (see ../HOWITWORKS.md section 3) is written "C#A#Vs#..." or
// "C;W;R;Vs;...":  C is a conjugator, A the row setup (depth-2 tokens
// act on band rows), Vs = pre V post with V the single depth-3 token
// (the column move).  Executing a stage for one band turns every deep
// column layer exactly once, grouped by row pattern, then the band rows
// themselves, so the forced part is a whole-cube rotation that is kept
// as a relabelling frame instead of being undone.
#include <array>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include "xorbit.h"

typedef std::array<uchar, 24> P24 ;   // perm: content at i goes to P[i]

P24 pid24() ;
P24 pinv(const P24 &p) ;
// Apply perm p to an orbit's contents: y.a[p[i]] = x.a[i].
xorbit papply(const P24 &p, const xorbit &x) ;

// A stage token: depth 1 outer, 2 band row, 3 column.
struct Tok { int f, d, q ; } ;

struct Stage {
   std::vector<Tok> C, A, pre, post ;
   Tok V ;
   std::string text ;
} ;

// Parse one stage line (either format).
Stage parseStage(const std::string &text) ;

// Frame: R[f] = face where original face f's contents now are.  Stage
// tokens are relabelled through the frame before execution.
typedef std::array<int, 6> Frame ;
Frame idFrame() ;

// Outer turns that make a stage's forced part an exact rotation:
// fix (after C' ) and fixes[j] (just before undoing row token C[j]).
struct StageFix {
   std::vector<std::pair<int,int>> fix ;
   std::map<int, std::vector<std::pair<int,int>>> fixes ;
} ;

// Receives the moves of an executed stage: (face, depth, quarter turns).
typedef std::function<void(int, int, int)> TurnFn ;

// Execute stage st (relabelled by frame R) for one band.
//   rows   band row depths, ascending (bit i of a pattern = rows[i])
//   deep   deep column depths; nearp[i]/farp[i] are the row patterns of
//          column deep[i] on the near and far side
//   mid    middle layer of an odd cube (turned once, with row pattern
//          midp), or 0
// cstart drops the first cstart tokens of C (used while measuring).
void execStage(const TurnFn &turn, const Stage &st, const Frame &R,
               const std::vector<int> &rows, const std::vector<int> &deep,
               const std::vector<int> &nearp, const std::vector<int> &farp,
               int mid, const StageFix &fx, int cstart = 0,
               int midp = 0) ;

// What one stage does to a hook orbit, measured once per frame.
//   rp      forced part (a rotation) = the "off" menu
//   on[r]   "on" menu for role r (0: orbit (row, col), 1: (col, row))
//   side[r] 0 if role r's choice is made by near columns, 1 by far
struct StageData {
   Frame R ;
   StageFix fx ;
   P24 rp ;
   P24 on[2] ;
   int side[2] ;
   Frame after ;   // frame after the stage
} ;

// The parts of execStage before and after the groups: the C word on
// the rows; then pre, the rows turned, post, C undone with its fixes.
void execHead(const TurnFn &turn, const Stage &st, const Frame &R,
              const std::vector<int> &rows, int cstart = 0) ;
void execTail(const TurnFn &turn, const Stage &st, const Frame &R,
              const std::vector<int> &rows, const StageFix &fx,
              int cstart = 0) ;

// One group of a stage on its own, as execStage does it: rows `sel`
// selected, and a single near column turn at depth coldep.  (Used to
// tabulate group costs for the estimator.)
void execGroup(const TurnFn &turn, const Stage &st, const Frame &R,
               const std::vector<int> &sel, int coldep) ;
// Several groups in a row (rows selected, one near column turn at the
// given depth each), with the transitions execStage uses.
void execGroups(const TurnFn &turn, const Stage &st, const Frame &R,
                const std::vector<std::pair<std::vector<int>, int>> &gs) ;
// Row-by-row setup transitions between groups (see stage.cpp); on by
// default, -oldgroups turns them off.
extern bool stageToggle ;

// Dry-run a stage on a small probe cube (n = 6, row 2, column 3).
StageData measureStage(const Stage &st, const Frame &R) ;

// What one stage does to a middle-line orbit (r, mid) of an odd cube:
// its perm with the middle layer's row bit off and on (measured on a
// 7x7x7, row 2, middle layer 4).
std::pair<P24,P24> measureMid(const Stage &st, const Frame &R,
                              const StageFix &fx) ;
// The rotation whose face map is R, as a perm of a middle-line orbit.
P24 midRotationOf(const Frame &R) ;

// The 24 whole-cube rotations as perms of a centre orbit.
const std::vector<P24> &rotations() ;
// The rotation whose face map is R (R[f] = rot[4f]/4).
P24 rotationOf(const Frame &R) ;

#pragma once
// Moves and move notation, as in brobdicube.
//
// A move turns layer `dep` (1 = outer face) counted from face `face`
// (index into "ULFRBD") by `twist` quarter turns clockwise (1, 2, 3).
// Text form is SiGN-like: "U", "2R'", "17F2".
#include <string>
#include <vector>
#include "util.h"

struct mv {
   int dep ;
   short face, twist ;
} ;
inline bool operator==(const mv &a, const mv &b) {
   return a.dep == b.dep && a.face == b.face && a.twist == b.twist ;
}
inline bool operator!=(const mv &a, const mv &b) { return !(a == b) ; }

extern const char *faceorder ;   // "ULFRBD"
extern const int oppface[6] ;    // opposite face of each face

// Parse one move starting at s (leading blanks skipped); advances s.
mv parse_move(const char *&s) ;

// Parse a whitespace-separated move sequence.
std::vector<mv> parse_moves(const std::string &alg) ;

// Text form of a move.
std::string movestr(const mv &m) ;

// The same physical move written from the nearer face, so that
// dep <= n + 1 - dep.
mv normalize(mv m, int n) ;

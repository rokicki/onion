#pragma once
// Solving a 24-element permutation with 3-cycles (brobdicube's
// solve_wings, shared by the wing solver and the leftover centre
// solver).
//
// A 3-cycle is named by an index 0..4047 of a cyclic triple (t1 t2 t3):
// the content of slot t1 moves to t2, t2 to t3, and t3 to t1.
#include <vector>

// Index of the cyclic triple (a b c), or -1 if not distinct.
int cycleIndex(int a, int b, int c) ;
// The triple of an index.
void cycleTriple(int idx, int &a, int &b, int &c) ;

// orb[i] = piece in slot i (piece p belongs in slot p); the
// permutation must be even.  Returns cycle indices that, applied in
// order, solve it.
std::vector<int> solveWithCycles(std::vector<int> orb) ;

// Parity (0 even, 1 odd) of a permutation of 0..23.
int permParity(const std::vector<int> &p) ;

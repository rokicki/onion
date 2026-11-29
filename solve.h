#pragma once
// The whole-cube solve: wing parity, centres, corners, wings.
#include "onion.h"

// Solve cube completely; every move goes through sink.  Fails (exits)
// if the cube does not end up solved.
void solveCube(xcube &cube, MoveSink &sink, Chain &chain,
               LeftoverSolver &left, const OnionOptions &opt,
               OnionStats &ost) ;

// Self-test: compare xcube with the sticker simulator, round-trip
// facelets, and solve scrambles of many sizes, replaying the emitted
// solutions on the sticker simulator.  Returns 0 on success.
int selfTest(Chain &chain, LeftoverSolver &left, const OnionOptions &opt,
             int maxn) ;

#pragma once
// Small shared utilities: the global random generator, fatal errors,
// and a wall-clock timer.  Names follow brobdicube's util.h.
#include <random>
#include <cstdint>

using ll = long long ;
using uchar = unsigned char ;

// The one random generator used everywhere (seeded by -s).
extern std::mt19937_64 rng ;

// Print a message to stderr and exit with status 10.
[[noreturn]] void error(const char *s) ;

// Seconds elapsed since the previous call (the first call returns the
// time since program start).
double duration() ;

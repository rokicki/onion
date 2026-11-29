#include "corners.h"
#include <cstring>

// Phase-2 move restriction: U and D any twist, other faces half turns.
template<int> static int goodmove(int, int) { return 1 ; }
template<> int goodmove<1>(int f, int tw) {
   return f == 0 || f == 5 || tw == 2 ;
}

// A hashed pruning table over threecube states (brobdicube's
// prunetable): prune[h] is a lower bound on the distance to `solved`
// for every state hashing to h, filled by brute force to depth dep.
template<int dep, int size, int maxdepth, int limitmoves=0>
struct prunetable {
   std::vector<uchar> prune ;
   threecube solved{'C', 0} ;
   std::vector<mv> mvs ;
   void filltable(threecube &cc, int togo, int prevf, int d) {
      if (togo == 0) {
         size_t h = cc.hash() % size ;
         if (prune[h] == dep)
            prune[h] = (uchar)d ;
         return ;
      }
      for (int f=0; f<6; f++)
         if (f != prevf) {
            for (int tw=1; tw<4; tw++) {
               cc.domove({1, (short)f, 1}) ;
               if (goodmove<limitmoves>(f, tw) &&
                   (d != togo || cc != solved))
                  filltable(cc, togo-1, f, d) ;
            }
            cc.domove({1, (short)f, 1}) ;
         }
   }
   // Fill the table from target state cc.
   void fillit(threecube cc) {
      prune.assign(size, (uchar)dep) ;
      solved = cc ;
      for (int d=0; d<dep; d++)
         filltable(cc, d, -1, d) ;
   }
   int lookup(const threecube &cc) const {
      return prune[cc.hash() % size] ;
   }
   bool search(threecube &cc, int togo, int prevf) {
      if (togo == 0)
         return cc == solved ;
      if (lookup(cc) > togo)
         return false ;
      for (int f=0; f<6; f++)
         if (f != prevf) {
            for (int tw=1; tw<4; tw++) {
               mvs.push_back({1, (short)f, (short)tw}) ;
               cc.domove({1, (short)f, 1}) ;
               if (goodmove<limitmoves>(f, tw) && search(cc, togo-1, f))
                  return true ;
               mvs.pop_back() ;
            }
            cc.domove({1, (short)f, 1}) ;
         }
      return false ;
   }
   // Solve cc; the moves are left in mvs.  Returns the length or -1.
   int solve(threecube cc, int maxd = maxdepth) {
      mvs.clear() ;
      for (int d=lookup(cc); d<=maxd; d++)
         if (search(cc, d, -1))
            return d ;
      return -1 ;
   }
   // Every sequence of exactly togo moves reaching `solved` (pruned),
   // calling fn() at each with the moves in mvs; stops when fn() says
   // so.
   template<class F>
   bool each(threecube &cc, int togo, int prevf, F &fn) {
      if (togo == 0)
         return cc == solved && fn() ;
      if (lookup(cc) > togo)
         return false ;
      for (int f=0; f<6; f++)
         if (f != prevf) {
            for (int tw=1; tw<4; tw++) {
               mvs.push_back({1, (short)f, (short)tw}) ;
               cc.domove({1, (short)f, 1}) ;
               if (goodmove<limitmoves>(f, tw) && each(cc, togo-1, f, fn))
                  return true ;
               mvs.pop_back() ;
            }
            cc.domove({1, (short)f, 1}) ;
         }
      return false ;
   }
} ;

ll solveCorners(xcube &cube, MoveSink &sink) {
   ll before = sink.raw() ;
   if (cube.n & 1) {
      if (cube.tc.countbadcenters())
         error("! centre-centres must be solved before the corners") ;
      static prunetable<7, 10000019, 12> p1 ;
      static prunetable<8, 50000017, 18, 1> p2 ;
      if (p1.prune.empty()) {
         p1.fillit(threecube('1', 1)) ;
         p2.fillit(threecube('C', 1)) ;
      }
      // Two-phase: phase-1 solutions in order of length, each with an
      // optimal phase 2 shorter than the best so far, until the total
      // is at most 20 or the effort runs out (a few hundred phase-1
      // solutions; the shortest found is kept).  Run to completion
      // this always reaches 20 (every position has a solution of at
      // most 20, which phase 1 alone enumerates by depth 20), so 20 is
      // the bound used for worst cases; with the effort limit a rare
      // position may take a few more moves.  A phase-1 solution
      // ending in a phase-2 move is skipped (a shorter one covers it).
      const int TRIES = 300 ;
      std::vector<mv> best ;
      int tries = 0, d0 = p1.lookup(cube.tc.tophase1()) ;
      for (int d1=d0; d1<=20 && tries<TRIES; d1++) {
         if (!best.empty() && (int)best.size() <= 20)
            break ;
         if (!best.empty() && d1 >= (int)best.size())
            break ;
         threecube c1 = cube.tc.tophase1() ;
         p1.mvs.clear() ;
         auto fn = [&]() {
            if (d1 > 0) {
               const mv &l = p1.mvs.back() ;
               if (goodmove<1>(l.face, l.twist))
                  return false ;
            }
            tries++ ;
            int lim = best.empty() ? 18 : (int)best.size() - 1 - d1 ;
            lim = std::min(lim, 18) ;
            threecube c2 = cube.tc ;
            for (auto &m : p1.mvs)
               for (int t=0; t<m.twist; t++)
                  c2.domove({1, m.face, 1}) ;
            if (lim >= 0 && p2.solve(c2, lim) >= 0) {
               best = p1.mvs ;
               best.insert(best.end(), p2.mvs.begin(), p2.mvs.end()) ;
            }
            return (!best.empty() && (int)best.size() <= 20) ||
                   tries >= TRIES ;
         } ;
         p1.each(c1, d1, -1, fn) ;
      }
      if (best.empty())
         error("! 3x3x3 two-phase found no solution") ;
      for (auto &m : best)
         sink.move(m) ;
   } else {
      static prunetable<6, 2000003, 11> cp ;
      if (cp.prune.empty())
         cp.fillit(threecube('C', 0)) ;
      if (cp.solve(cube.tc) < 0)
         error("! failed to solve corners") ;
      for (auto &m : cp.mvs)
         sink.move(m) ;
   }
   return sink.raw() - before ;
}

#include "onion.h"
#include <iostream>
#include "estimate.h"

// Starting frame and reference colours.  Even n: identity.  Odd n: the
// centre-centres fix the colour of each face, so the frame is the
// rotation that carries the solved colours onto them.
static void initialFrame(const xcube &cube, Frame &R, xorbit &ref) {
   R = idFrame() ;
   if (cube.n & 1)
      for (int f=0; f<6; f++)
         for (int g=0; g<6; g++)
            if (cube.ccs[g] == f)
               R[f] = g ;
   xorbit solved ;
   oclear(solved) ;
   ref = papply(rotationOf(R), solved) ;
   if (cube.n & 1)
      for (int g=0; g<6; g++)
         if (ref.a[4*g] != cube.ccs[g])
            error("! centre-centres are not a rotation") ;
}

void planPhase(std::vector<Hook> &hooks, int w, int D,
                      const std::vector<const StageData *> &sdI,
                      const Planner *pl[2], bool groupplan,
                      std::vector<uint64_t> &bits) {
   int L = (int)sdI.size() ;
   bits.assign(hooks.size(), 0) ;
   if (!groupplan) {
      // greedy: each orbit on its own, from the plan table
      for (size_t h=0; h<hooks.size(); h++) {
         Hook &k = hooks[h] ;
         bits[h] = pl[k.role]->greedyPlan(k.x) ;
         for (int s=0; s<L; s++)
            k.x = papply(bits[h] >> s & 1 ? sdI[s]->on[k.role]
                                          : sdI[s]->rp, k.x) ;
      }
      return ;
   }
   for (size_t h=0; h<hooks.size(); h++)
      if (!pl[hooks[h].role]->canReach(0, hooks[h].x))
         error("! hook orbit has no plan") ;
   for (int s=0; s<L; s++) {
      std::vector<xorbit> offs(hooks.size()), ons(hooks.size()) ;
      std::vector<char> canOff(hooks.size()), canOn(hooks.size()) ;
      for (size_t h=0; h<hooks.size(); h++) {
         const Hook &k = hooks[h] ;
         offs[h] = papply(sdI[s]->rp, k.x) ;
         ons[h] = papply(sdI[s]->on[k.role], k.x) ;
         canOff[h] = pl[k.role]->canReach(s + 1, offs[h]) ;
         // "on" is needed only to know which columns may stay off
         canOn[h] = (groupplan && canOff[h])
                    ? pl[k.role]->canReach(s + 1, ons[h]) : 1 ;
      }
      std::vector<char> on(hooks.size(), 0) ;
      if (!groupplan) {
         for (size_t h=0; h<hooks.size(); h++)
            on[h] = !canOff[h] ;
      } else {
         // Columns (side, col) share one row pattern: pick patterns
         // that satisfy as many columns' forced bits as possible.
         std::vector<int> mustOn(2 * D, 0), mustOff(2 * D, 0) ;
         for (size_t h=0; h<hooks.size(); h++) {
            const Hook &k = hooks[h] ;
            int col = sdI[s]->side[k.role] * D + k.ci ;
            if (!canOff[h])
               mustOn[col] |= 1 << k.ri ;
            if (!canOn[h])
               mustOff[col] |= 1 << k.ri ;
         }
         std::vector<int> choice(2 * D, -1) ;
         int left = 2 * D ;
         while (left > 0) {
            int bestP = 0, bestC = -1 ;
            for (int P=0; P<(1<<w); P++) {
               int c = 0 ;
               for (int i=0; i<2*D; i++)
                  if (choice[i] < 0 && (P & mustOn[i]) == mustOn[i] &&
                      !(P & mustOff[i]))
                     c++ ;
               if (c > bestC || (c == bestC &&
                   __builtin_popcount(P) < __builtin_popcount(bestP))) {
                  bestC = c ;
                  bestP = P ;
               }
            }
            for (int i=0; i<2*D; i++)
               if (choice[i] < 0 && (bestP & mustOn[i]) == mustOn[i] &&
                   !(bestP & mustOff[i])) {
                  choice[i] = bestP ;
                  left-- ;
               }
         }
         for (size_t h=0; h<hooks.size(); h++) {
            const Hook &k = hooks[h] ;
            int col = sdI[s]->side[k.role] * D + k.ci ;
            on[h] = choice[col] >> k.ri & 1 ;
         }
      }
      for (size_t h=0; h<hooks.size(); h++) {
         hooks[h].x = on[h] ? ons[h] : offs[h] ;
         if (on[h])
            bits[h] |= 1ULL << s ;
      }
   }
}

// Run all phases of the chain on one band (rows, deep columns), solving
// its hook orbits; R and ref are advanced.  The hooks are read once, at
// the start; after that their states are the planner's predictions
// (checked against the cube when the cube is exact).
static bool sameOrbit(const xorbit &a, const xorbit &b) {
   for (int i=0; i<24; i++)
      if (a.a[i] != b.a[i])
         return false ;
   return true ;
}

static void onionBand(Centres &cen, MoveSink &sink, Chain &chain,
                      const std::vector<int> &rows,
                      const std::vector<int> &deep, int mid,
                      bool groupplan, bool midOnion, Frame &R,
                      xorbit &ref) {
   int w = (int)rows.size(), D = (int)deep.size() ;
   TurnFn turn = [&](int f, int k, int q) { sink.move(f, k, q) ; } ;
   std::vector<Hook> hooks ;
   for (int ri=0; ri<w; ri++)
      for (int ci=0; ci<D; ci++)
         for (int role=0; role<2; role++)
            hooks.push_back({ri, ci, role, xorbit()}) ;
   std::vector<xorbit> xa(hooks.size()) ;   // actual states
   auto read = [&](const Hook &k) {
      int r = rows[k.ri], c = deep[k.ci] ;
      return k.role ? cen.get(c, r) : cen.get(r, c) ;
   } ;
   for (size_t h=0; h<hooks.size(); h++)
      xa[h] = read(hooks[h]) ;
   // Middle-line orbits (r, mid) of the band rows (odd n): the middle
   // layer, turned once per stage, is turned in the group of the rows
   // whose middle-line orbit takes that stage on.
   std::vector<xorbit> xm ;
   if (mid && midOnion)
      for (int ri=0; ri<w; ri++)
         xm.push_back(cen.get(rows[ri], mid)) ;
   auto faceColours = [](const xorbit &x) {
      xorbit y ;
      for (int i=0; i<24; i++)
         y.a[i] = x.a[4 * (i / 4)] ;
      return y ;
   } ;
   for (int ph=0; ph<(int)chain.phases.size(); ph++) {
      auto sds = chain.phaseData(ph, R) ;
      auto sdI = chain.phaseData(ph, idFrame()) ;
      P24 rho = rotationOf(R), rhoi = pinv(rho) ;
      xorbit refI = papply(rhoi, ref) ;
      const Planner *pl[2] = {&chain.planner(ph, refI, 0),
                              &chain.planner(ph, refI, 1)} ;
      for (size_t h=0; h<hooks.size(); h++) {
         if (cen.exact() && !sameOrbit(xa[h], read(hooks[h])))
            error("! hook prediction differs from the cube") ;
         hooks[h].x = papply(rhoi, xa[h]) ;
      }
      std::vector<uint64_t> bits ;
      planPhase(hooks, w, D, sdI, pl, groupplan, bits) ;
      for (size_t h=0; h<hooks.size(); h++)
         xa[h] = papply(rho, hooks[h].x) ;
      std::vector<int> midp(sds.size(), 0) ;
      if (!xm.empty()) {
         P24 rhoM = midRotationOf(R), rhoMi = pinv(rhoM) ;
         const Planner &pm = chain.midPlanner(ph, faceColours(refI)) ;
         const Chain::MidMenus &mm = chain.midMenus(ph) ;
         for (int ri=0; ri<w; ri++) {
            if (cen.exact() && !sameOrbit(xm[ri], cen.get(rows[ri], mid)))
               error("! middle-line prediction differs from the cube") ;
            xorbit x = papply(rhoMi, xm[ri]) ;
            if (!pm.canReach(0, x))
               error("! middle-line orbit cannot reach its target") ;
            uint64_t b = pm.greedyPlan(x) ;
            for (size_t s=0; s<sds.size(); s++) {
               bool on = b >> s & 1 ;
               x = papply(on ? mm.on[s] : mm.off[s], x) ;
               if (on)
                  midp[s] |= 1 << ri ;
            }
            xm[ri] = papply(rhoM, x) ;
         }
      }
      for (size_t s=0; s<sds.size(); s++) {
         std::vector<int> nearp(D, 0), farp(D, 0) ;
         for (size_t h=0; h<hooks.size(); h++)
            if (bits[h] >> s & 1) {
               const Hook &k = hooks[h] ;
               auto &v = sds[s]->side[k.role] == 0 ? nearp : farp ;
               v[k.ci] |= 1 << k.ri ;
            }
         execStage(turn, chain.phases[ph].net[s], sds[s]->R, rows,
                   deep, nearp, farp, mid, sds[s]->fx, 0, midp[s]) ;
      }
      ref = chain.refAfter(ph, R, ref) ;
      R = sds.back()->after ;
   }
   for (int ri=0; ri<(int)xm.size(); ri++)
      if (!sameOrbit(xm[ri], faceColours(ref)) ||
          (cen.exact() && !sameOrbit(cen.get(rows[ri], mid),
                                     faceColours(ref))))
         error("! middle-line orbit not solved after its band") ;
   for (size_t h=0; h<hooks.size(); h++)
      if (!sameOrbit(xa[h], ref) ||
          (cen.exact() && !sameOrbit(read(hooks[h]), ref)))
         error("! hook orbit not solved after its band") ;
}

xorbit solveCentres(xcube &cube, MoveSink &sink, Centres &cen,
                    Chain &chain1, LeftoverSolver &left,
                    const OnionOptions &opt, OnionStats &st) {
   int n = cube.n, H = n / 2 ;
   int mid = (n & 1) ? (n + 1) / 2 : 0 ;
   Frame R ;
   xorbit ref ;
   initialFrame(cube, R, ref) ;
   std::vector<std::vector<char>> done(H + 2,
                                       std::vector<char>(n + 2, 0)) ;
   auto leftover = [&](int r, int c) {
      st.leftoverOrbits++ ;
      st.leftoverCycles += left.solve(cen, sink, n, r, c, ref) ;
      done[r][c] = 1 ;
   } ;
   // Bands from the centre outwards.  After each band every centre
   // orbit with both depths >= lo is solved: the hooks by the onion,
   // then the same-band orbits (and the middle line) by 3-cycles.
   std::vector<Band> layout = opt.layout ;
   if (layout.empty())
      for (auto &b : makeBands(n, opt.bands))
         layout.push_back({b.first, b.second,
                           opt.chains.size() > 1 && H - b.second >= opt.D2}) ;
   InnerSolver *inner = innerFor(opt, opt.bands.worst) ;
   for (auto &band : layout) {
      int lo = band.lo, hi = band.hi ;
      std::vector<int> rows, deep ;
      for (int r=lo; r<=hi; r++)
         rows.push_back(r) ;
      for (int c=hi+1; c<=H; c++)
         deep.push_back(c) ;
      cen.beginBand(rows, deep) ;
      if (!deep.empty()) {
         sink.phase("centres: onion") ;
         Chain &chain = opt.chains.empty() ? chain1
                                           : *opt.chains[band.chain] ;
         onionBand(cen, sink, chain, rows, deep, mid, opt.groupplan,
                   opt.midOnion,
                   R, ref) ;
         st.bands++ ;
         st.hookOrbits += 2 * (ll)rows.size() * (ll)deep.size() ;
         if (mid && opt.midOnion)
            for (int r : rows) {
               done[r][mid] = 1 ;
               st.hookOrbits++ ;
            }
         for (int r : rows)
            for (int c : deep)
               done[r][c] = done[c][r] = 1 ;
      }
      if (deep.empty() && inner) {
         sink.phase("centres: inner") ;
         inner->solve(cen, sink, n, rows, ref) ;
         for (int r : rows) {
            for (int c : rows)
               if (c != r || !inner->obliquesOnly())
                  done[r][c] = 1 ;
            if (mid && !inner->obliquesOnly())
               done[r][mid] = 1 ;
         }
         if (!inner->obliquesOnly()) {
            cen.endBand() ;
            continue ;
         }
      }
      if (!deep.empty() && opt.square &&
          squareBand(opt, left, n, (int)rows.size(), (ll)deep.size())) {
         // the same-band square as a (2w+2)-cube (with the middle line
         // when the onion left it)
         sink.phase("centres: band square") ;
         opt.square->solve(cen, sink, n, rows, ref) ;
         st.squares++ ;
         for (int r : rows) {
            for (int c : rows)
               done[r][c] = 1 ;
            if (mid)
               done[r][mid] = 1 ;
         }
         cen.endBand() ;
         if (opt.verbose)
            std::cerr << "band " << lo << ".." << hi << " deep "
                      << deep.size() << " (square) moves so far "
                      << sink.raw() << "\n" ;
         continue ;
      }
      sink.phase("centres: leftovers") ;
      for (int r : rows) {
         for (int c : rows)
            if (c == r)
               leftover(r, c) ;
            else if (c > r && !done[r][c]) {
               st.leftoverOrbits += 2 ;
               st.leftoverCycles += left.solvePair(cen, sink, n, r, c,
                                                   ref) ;
               done[r][c] = done[c][r] = 1 ;
            }
         if (mid && !done[r][mid])
            leftover(r, mid) ;
      }
      cen.endBand() ;
      if (opt.verbose)
         std::cerr << "band " << lo << ".." << hi << " deep "
                   << deep.size() << " moves so far " << sink.raw()
                   << "\n" ;
   }
   // Final check of all centres (only the slow version can look).
   int unsolved = 0 ;
   for (int r=2; r<=cube.My+1; r++)
      for (int c=2; c<=cube.Mx+1; c++) {
         if (!done[r][c])
            error("! centre orbit was never solved") ;
         if (cen.exact() && !sameOrbit(cen.get(r, c), ref)) {
            if (unsolved++ < 8)
               std::cerr << "unsolved centre orbit (" << r << ", " << c
                         << ")\n" ;
         }
      }
   if (unsolved)
      error(("! " + std::to_string(unsolved) +
             " centre orbit(s) not solved").c_str()) ;
   if (n & 1)
      for (int g=0; g<6; g++)
         if (cube.ccs[g] != ref.a[4*g])
            error("! centre-centres disagree with the frame") ;
   return ref ;
}

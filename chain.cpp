#include "chain.h"
#include <fstream>
#include <iostream>

static std::string frameKey(const Frame &R) {
   std::string s ;
   for (int f=0; f<6; f++)
      s += (char)('0' + R[f]) ;
   return s ;
}

static std::string orbitKey(const xorbit &x) {
   return std::string((const char *)x.a, 24) ;
}

xorbit rotateRef(const P24 &rp, const xorbit &ref) {
   return papply(rp, ref) ;
}

Chain::Chain(const std::string &file) : name(file) {
   std::ifstream cf(file) ;
   if (!cf)
      error(("! cannot open chain " + file).c_str()) ;
   std::string dir ;
   size_t sl = file.find_last_of('/') ;
   if (sl != std::string::npos)
      dir = file.substr(0, sl + 1) ;
   std::string key, nf ;
   while (cf >> key >> nf) {
      std::string path = nf ;
      if (nf[0] != '/' && !std::ifstream(nf).good())
         path = dir + nf ;
      std::ifstream f(path) ;
      if (!f)
         error(("! cannot open net " + path).c_str()) ;
      Phase ph ;
      ph.key = key ;
      if (key.size() != 6)
         error("! phase keys have six characters") ;
      std::string line ;
      while (getline(f, line)) {
         if (line.find_first_not_of(" \t\r") == std::string::npos)
            continue ;
         ph.net.push_back(parseStage(line)) ;
      }
      if (ph.net.empty())
         error(("! empty net " + path).c_str()) ;
      phases.push_back(ph) ;
   }
   if (phases.empty())
      error(("! empty chain " + file).c_str()) ;
}

int Chain::totalStages() const {
   int L = 0 ;
   for (auto &p : phases)
      L += (int)p.net.size() ;
   return L ;
}

const StageData &Chain::stageData(int ph, int s, const Frame &R) {
   std::string k = std::to_string(ph) + "/" + std::to_string(s) + "/" +
                   frameKey(R) ;
   auto it = sdCache.find(k) ;
   if (it == sdCache.end())
      it = sdCache.insert({k, measureStage(phases[ph].net[s], R)}).first ;
   return it->second ;
}

std::vector<const StageData *> Chain::phaseData(int ph, const Frame &R) {
   std::vector<const StageData *> r ;
   Frame F = R ;
   for (size_t s=0; s<phases[ph].net.size(); s++) {
      const StageData &sd = stageData(ph, (int)s, F) ;
      r.push_back(&sd) ;
      F = sd.after ;
   }
   checkConjugate(ph, R) ;
   return r ;
}

xorbit Chain::refAfter(int ph, const Frame &R, const xorbit &ref) {
   xorbit x = ref ;
   for (auto *sd : phaseData(ph, R))
      x = rotateRef(sd->rp, x) ;
   return x ;
}

// Check that the phase run from frame R is the identity-frame run
// conjugated by rho(R): menus, sides and frames.
void Chain::checkConjugate(int ph, const Frame &R) {
   std::string k = std::to_string(ph) + "/" + frameKey(R) ;
   if (checked.count(k))
      return ;
   checked[k] = true ;
   P24 rho = rotationOf(R), rhoi = pinv(rho) ;
   auto conj = [&](const P24 &p) {   // rho o p o rho^-1
      P24 r ;
      for (int i=0; i<24; i++)
         r[i] = rho[p[rhoi[i]]] ;
      return r ;
   } ;
   Frame F = R, G = idFrame() ;
   for (size_t s=0; s<phases[ph].net.size(); s++) {
      const StageData &a = stageData(ph, (int)s, F) ;
      const StageData &b = stageData(ph, (int)s, G) ;
      bool ok = a.rp == conj(b.rp) ;
      for (int role=0; role<2; role++)
         ok = ok && a.on[role] == conj(b.on[role]) &&
              a.side[role] == b.side[role] ;
      if (!ok)
         error("! stage data is not conjugate across frames") ;
      F = a.after ;
      G = b.after ;
   }
}

const Planner &Chain::planner(int ph, const xorbit &refI, int role) {
   std::string k = std::to_string(ph) + "/" + std::to_string(role) +
                   "/" + orbitKey(refI) ;
   auto it = plCache.find(k) ;
   if (it != plCache.end())
      return *it->second ;
   auto sds = phaseData(ph, idFrame()) ;
   std::vector<P24> off, on ;
   xorbit target = refI ;
   for (auto *sd : sds) {
      off.push_back(sd->rp) ;
      on.push_back(sd->on[role]) ;
      target = rotateRef(sd->rp, target) ;
   }
   auto pl = std::make_unique<Planner>() ;
   pl->build(off, on, target, phases[ph].key) ;
   const Planner &r = *pl ;
   plCache[k] = std::move(pl) ;
   return r ;
}

const Chain::MidMenus &Chain::midMenus(int ph) {
   auto it = midCache.find(ph) ;
   if (it != midCache.end())
      return it->second ;
   MidMenus m ;
   auto sds = phaseData(ph, idFrame()) ;
   for (size_t s=0; s<sds.size(); s++) {
      auto p = measureMid(phases[ph].net[s], sds[s]->R, sds[s]->fx) ;
      m.off.push_back(p.first) ;
      m.on.push_back(p.second) ;
   }
   return midCache[ph] = m ;
}

const Planner &Chain::midPlanner(int ph, const xorbit &refI) {
   std::string k = std::to_string(ph) + "/mid/" + orbitKey(refI) ;
   auto it = plCache.find(k) ;
   if (it != plCache.end())
      return *it->second ;
   const MidMenus &m = midMenus(ph) ;
   xorbit target = refI ;
   for (auto &p : m.off)
      target = papply(p, target) ;
   auto pl = std::make_unique<Planner>() ;
   pl->build(m.off, m.on, target, phases[ph].key) ;
   const Planner &r = *pl ;
   plCache[k] = std::move(pl) ;
   return r ;
}

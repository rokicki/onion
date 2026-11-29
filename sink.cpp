#include <chrono>
#include <cstdlib>
#include <iostream>
#include "sink.h"
#include "xcube.h"
#include "centres.h"

// Axis of each face (U/D vertical, L/R, F/B) and whether the face looks
// along the positive direction; layers are numbered from that side.
static double now() {
   return std::chrono::duration<double>(
      std::chrono::steady_clock::now().time_since_epoch()).count() ;
}

static const int AXIS[6] = { 1, 0, 2, 0, 2, 1 } ;
static const int POS[6] = { 1, 0, 1, 1, 0, 0 } ;

void MergeCounter::add(const mv &m) {
   int a = AXIS[m.face] ;
   int lay = POS[m.face] ? m.dep : n + 1 - m.dep ;
   int q = POS[m.face] ? m.twist : (4 - m.twist) & 3 ;
   if (runs.empty() || runs.back().axis != a) {
      runs.push_back(Run{a, {}}) ;
      if (runs.size() > 64)
         runs.pop_front() ;   // final; its layers stay counted
   }
   auto &g = runs.back().q ;
   total -= (ll)g.size() ;
   int v = (g[lay] + q) & 3 ;
   if (v)
      g[lay] = v ;
   else
      g.erase(lay) ;
   total += (ll)g.size() ;
   if (g.empty())
      runs.pop_back() ;
}

MoveSink::MoveSink(int n, xcube *cube_, std::ostream *out_)
   : cube(cube_), out(out_), mc(n) {
   marks.push_back({"start", 0, 0, now()}) ;
}

void MoveSink::move(const mv &m) {
   if (m.twist == 0)
      return ;
   if (cube)
      cube->move(m) ;
   if (centres)
      centres->turn(m) ;
   nraw++ ;
   mc.add(m) ;
   if (record)
      record->push_back(m) ;
   if (out) {
      std::string t = movestr(m) ;
      if (line.size() + t.size() + 1 > 76) {
         *out << line << "\n" ;
         line.clear() ;
      }
      line += ' ' ;
      line += t ;
   }
}

void MoveSink::phase(const std::string &name) {
   marks.push_back({name, nraw, mc.count(), now()}) ;
}

void MoveSink::finish() {
   endT = now() ;
   if (out && !line.empty()) {
      *out << line << "\n" ;
      line.clear() ;
   }
   if (out)
      out->flush() ;
}

std::vector<MoveSink::PhaseStat> MoveSink::stats() const {
   std::vector<PhaseStat> r ;
   for (size_t i=1; i<marks.size(); i++) {
      ll er = i + 1 < marks.size() ? marks[i+1].raw : nraw ;
      ll em = i + 1 < marks.size() ? marks[i+1].merged : mc.count() ;
      double et = i + 1 < marks.size() ? marks[i+1].t
                                       : endT >= 0 ? endT : now() ;
      // a phase that occurs several times is reported once, summed
      size_t j = 0 ;
      while (j < r.size() && r[j].name != marks[i].name)
         j++ ;
      if (j == r.size())
         r.push_back({marks[i].name, 0, 0, 0}) ;
      r[j].raw += er - marks[i].raw ;
      r[j].merged += em - marks[i].merged ;
      r[j].secs += et - marks[i].t ;
   }
   return r ;
}

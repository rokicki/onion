// Certified oblique pair stages as the inner-subcube solver (see
// certobl.h).  The stage logic follows certsolve (rokicki/obliques,
// solver/certsolve.cpp); the move maps come from our own cube.
#include "certobl.h"
#include <dirent.h>
#include <sys/stat.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <unordered_map>
#include "certcommon.h"
#include "util.h"
#include "xcube.h"

using namespace certc ;

namespace {

typedef unsigned long long u64 ;
typedef signed char s8 ;

double walltime() {
   return std::chrono::duration<double>(
      std::chrono::steady_clock::now().time_since_epoch()).count() ;
}

// ---- pair geometry.  Position k = face * 8 + orbit * 4 + i: orbit 0 is
// (row q, column p), orbit 1 is (p, q); i is the sticker's index on its
// face (our xorbit order).  A group = orbit * 6 + colour (face).
const int axisOf[6] = {0, 1, 2, 1, 2, 0} ;
inline int faceOfK(int k) { return k / 8 ; }
inline int orbitOfK(int k) { return (k % 8) / 4 ; }
inline int groupOf(int k) { return orbitOfK(k) * 6 + faceOfK(k) ; }
inline bool side(int f) { return axisOf[f] != 0 ; }
inline int kOf(int o, int j) { return (j / 4) * 8 + o * 4 + j % 4 ; }

int mp[6][4][4][48] ;    // the piece at k goes to mp[f][d][q][k]
int oth[6][4][4][96] ;   // the same on the other obliques' stickers
u64 binom[49][49] ;
short rk16[65536], rk8[256] ;
unsigned short ur16[12870] ;
unsigned char ur8[70] ;
int slotOf[48] ;
std::vector<Sym> syms ;

// The probe is an 8x8x8: the pair (3,2)/(2,3) and, as representatives
// of every other oblique orbit a line can move, (2,4), (4,2), (3,4),
// (4,3) (depth 4 is never turned by a line).
void initGeometry() {
   static bool done = false ;
   if (done)
      return ;
   done = true ;
   const int OR[4][2] = {{2, 4}, {4, 2}, {3, 4}, {4, 3}} ;
   for (int f=0; f<6; f++)
      for (int d=1; d<=3; d++)
         for (int q=1; q<=3; q++) {
            xcube cb(8, 'U') ;
            cb.move(mv{d, (short)f, (short)q}) ;
            for (int o=0; o<2; o++) {
               xorbit x = o ? cb.getorbit(2, 3) : cb.getorbit(3, 2) ;
               for (int j=0; j<24; j++)
                  mp[f][d][q][kOf(o, x.a[j])] = kOf(o, j) ;
            }
            for (int t=0; t<4; t++) {
               xorbit x = cb.getorbit(OR[t][0], OR[t][1]) ;
               for (int j=0; j<24; j++)
                  oth[f][d][q][t * 24 + x.a[j]] = t * 24 + j ;
            }
         }
   for (int a=0; a<=48; a++)
      for (int b=0; b<=48; b++)
         binom[a][b] = b == 0 ? 1 : a == 0 || b > a ? 0
                     : binom[a-1][b-1] + binom[a-1][b] ;
   int n = 0, n16 = 0, n8 = 0 ;
   for (int k=0; k<48; k++)
      slotOf[k] = side(faceOfK(k)) ? n++ : -1 ;
   for (int v=0; v<65536; v++) {
      rk16[v] = -1 ;
      if (__builtin_popcount(v) == 8)
         ur16[n16] = (unsigned short)v, rk16[v] = (short)n16++ ;
   }
   for (int v=0; v<256; v++) {
      rk8[v] = -1 ;
      if (__builtin_popcount(v) == 4)
         ur8[n8] = (unsigned char)v, rk8[v] = (short)n8++ ;
   }
   syms = symmetries() ;
}

// Do the other obliques keep their U, ring and D sets (ud) or their
// faces (!ud) under l?
bool keepOthers(bool ud, const Line &l) {
   for (int i=0; i<96; i++) {
      int x = i ;
      for (auto &t : l)
         x = oth[t.f][t.d][t.q][x] ;
      int f0 = (i % 24) / 4, f1 = (x % 24) / 4 ;
      if (ud ? ((f0 == 0) != (f1 == 0) || (f0 == 5) != (f1 == 5))
             : f0 != f1)
         return false ;
   }
   return true ;
}

void mapOf(const Line &l, s8 *D) {
   for (int k=0; k<48; k++) {
      int x = k ;
      for (auto &t : l)
         x = mp[t.f][t.d][t.q][x] ;
      D[k] = (s8)x ;
   }
}

void applyLine(const Line &l, s8 *g) {
   s8 b[48] ;
   for (auto &t : l) {
      for (int k=0; k<48; k++)
         b[mp[t.f][t.d][t.q][k]] = g[k] ;
      std::copy(b, b + 48, g) ;
   }
}

// The position a line solves: the goal with the line run backwards.
void positionOf(const Line &l, s8 *g) {
   s8 b[48] ;
   for (int k=0; k<48; k++)
      g[k] = (s8)groupOf(k) ;
   for (auto it=l.rbegin(); it!=l.rend(); ++it) {
      for (int k=0; k<48; k++)
         b[mp[it->f][it->d][4 - it->q][k]] = g[k] ;
      std::copy(b, b + 48, g) ;
   }
}

// One layer's turns merged across turns that commute with them on
// every oblique orbit (same axis; or both of one depth).
void simplify(Line &v) {
   Line o ;
   for (auto m : v) {
      bool merged = false ;
      for (int i=(int)o.size()-1; i>=0; i--) {
         if (o[i].f == m.f && o[i].d == m.d) {
            int a = (o[i].q + m.q) % 4 ;
            if (a)
               o[i].q = a ;
            else
               o.erase(o.begin() + i) ;
            merged = true ;
            break ;
         }
         if (!(axisOf[o[i].f] == axisOf[m.f] || o[i].d == m.d))
            break ;
      }
      if (!merged)
         o.push_back(m) ;
   }
   v.swap(o) ;
}

// ---- 3ax / 4op keys: one bit per side sticker
int bitOf(int st, int g, int k) {
   if (g / 6 != orbitOfK(k))
      return -1 ;
   int f = g % 6, fk = faceOfK(k) ;
   if (!side(f))
      return -1 ;
   if (st == 0)
      return axisOf[f] == 2 ;
   if (axisOf[f] != axisOf[fk])
      return -1 ;
   return f == 2 || f == 1 ;
}
uint32_t keyOf(int st, const s8 *g) {
   uint32_t x = 0 ;
   for (int k=0; k<48; k++) {
      if (!side(faceOfK(k))) {
         if (g[k] != groupOf(k))
            return 0xFFFFFFFFu ;
         continue ;
      }
      int b = bitOf(st, g[k], k) ;
      if (b < 0)
         return 0xFFFFFFFFu ;
      x |= (uint32_t)b << slotOf[k] ;
   }
   return x ;
}
void colOf(int st, uint32_t x, s8 *g) {
   for (int k=0; k<48; k++) {
      if (!side(faceOfK(k))) {
         g[k] = (s8)groupOf(k) ;
         continue ;
      }
      int b = x >> slotOf[k] & 1, o = orbitOfK(k) ;
      int ax = axisOf[faceOfK(k)] ;
      if (st == 0)
         g[k] = (s8)(o * 6 + (b ? 2 : 1)) ;
      else
         g[k] = (s8)(o * 6 + (ax == 2 ? (b ? 2 : 4) : (b ? 1 : 3))) ;
   }
}
uint32_t orbBits(uint32_t x, int o) {
   uint32_t r = 0 ;
   for (int fi=0; fi<4; fi++)
      r |= (x >> (fi * 8 + o * 4) & 15) << (fi * 4) ;
   return r ;
}
uint32_t axBits(uint32_t x, int o, int ax) {
   int f1 = ax == 2 ? 1 : 0, f2 = ax == 2 ? 3 : 2 ;
   return (x >> (f1 * 8 + o * 4) & 15) | (x >> (f2 * 8 + o * 4) & 15) << 4 ;
}

inline unsigned char tokByte(const Tok &t) {
   return (unsigned char)(t.f << 4 | t.d << 2 | t.q) ;
}
inline Tok byteTok(unsigned char b) {
   return Tok{b >> 4, b >> 2 & 3, b & 3} ;
}

struct Act { s8 D[48] ; Line l ; } ;

// ---- one stage: a dense table over every position
struct OStage {
   int kind = 0 ;   // 0 1ud, 1 2ud, 2 3ax, 3 4op
   std::string name ;
   u64 total = 0 ;
   std::vector<unsigned char> dist ;
   std::vector<uint32_t> src ;   // kept line (low 26 bits), symmetry
   std::vector<uint32_t> off ;
   std::vector<unsigned char> bytes ;
   std::vector<int> ss ;         // stage symmetries
   std::vector<Act> acts ;       // stage moves
   int W = 0 ;
   int S = 0, TG = 0, tg[4], ntg = 0, cidx[12], rel[2][24], nrel[2] ;
   bool isS[48] ;
   u64 Mo[2] = {1, 1} ;
   bool ud() const { return kind < 2 ; }

   void init(int k) {
      kind = k ;
      const char *nm[4] = {"1ud", "2ud", "3ax", "4op"} ;
      name = nm[k] ;
      if (ud()) {
         S = kind == 0 ? 0 : (1 << 0 | 1 << 6) ;
         TG = kind == 0 ? (1 << 0 | 1 << 6) : (1 << 5 | 1 << 11) ;
         ntg = 0 ;
         for (int g=0; g<12; g++) {
            cidx[g] = 0 ;
            if (TG >> g & 1)
               tg[ntg] = g, cidx[g] = ++ntg ;
         }
         nrel[0] = nrel[1] = 0 ;
         for (int q=0; q<48; q++) {
            isS[q] = S >> groupOf(q) & 1 ;
            if (!isS[q])
               rel[orbitOfK(q)][nrel[orbitOfK(q)]++] = q ;
         }
         for (int o=0; o<2; o++)
            Mo[o] = binom[nrel[o]][4] ;
         total = Mo[0] * Mo[1] ;
      } else
         total = kind == 2 ? 12870ull * 12870 : 70ull * 70 * 70 * 70 ;
      // stage symmetries: those fixing U (1ud, 2ud) or the U-D axis
      for (size_t s=0; s<syms.size(); s++)
         if (ud() ? syms[s].face[0] == 0 : !side(syms[s].face[0]))
            ss.push_back((int)s) ;
      // stage moves, one per distinct effect on the pair
      std::unordered_map<std::string, int> seen ;
      for (int f=0; f<6; f++)
         for (int d=1; d<=3; d++)
            for (int q=1; q<=3; q++) {
               Line l = {Tok{f, d, q}} ;
               if (!keepOthers(ud(), l))
                  continue ;
               Act a ;
               mapOf(l, a.D) ;
               a.l = l ;
               if (seen.emplace(std::string((char *)a.D, 48), 1).second)
                  acts.push_back(a) ;
            }
   }
   // full groups -> rank; false if not a start of this stage
   bool rankG(const s8 *g, u64 &r) const {
      if (ud()) {
         r = 0 ;
         for (int o=0; o<2; o++) {
            u64 ro = 0 ;
            int j = 0 ;
            for (int i=0; i<nrel[o]; i++) {
               int c = cidx[(int)g[rel[o][i]]] ;
               if (c) {
                  if (c != o + 1)
                     return false ;
                  j++ ;
                  ro += binom[i][j] ;
               }
            }
            if (j != 4)
               return false ;
            r = r * Mo[o] + ro ;
         }
         for (int q=0; q<48; q++)
            if (isS[q] && g[q] != groupOf(q))
               return false ;
         return true ;
      }
      uint32_t x = keyOf(kind - 2, g) ;
      if (x == 0xFFFFFFFFu)
         return false ;
      if (kind == 2) {
         int a = rk16[orbBits(x, 0)], b = rk16[orbBits(x, 1)] ;
         if (a < 0 || b < 0)
            return false ;
         r = (u64)a * 12870 + b ;
      } else {
         r = 0 ;
         for (int o=0; o<2; o++)
            for (int ax : {2, 1}) {
               int v = rk8[axBits(x, o, ax)] ;
               if (v < 0)
                  return false ;
               r = r * 70 + v ;
            }
      }
      return true ;
   }
   // a representative colouring of rank r
   void unrankG(u64 r, s8 *g) const {
      if (ud()) {
         u64 ro[2] = {r / Mo[1], r % Mo[1]} ;
         for (int q=0; q<48; q++)
            g[q] = (s8)(isS[q] ? groupOf(q) : orbitOfK(q) * 6 + 2) ;
         for (int o=0; o<2; o++) {
            u64 rest = ro[o] ;
            int p = nrel[o] ;
            for (int t=4; t>=1; t--) {
               p-- ;
               while (binom[p][t] > rest)
                  p-- ;
               rest -= binom[p][t] ;
               g[rel[o][p]] = (s8)tg[o] ;
            }
         }
         return ;
      }
      uint32_t x = 0 ;
      if (kind == 2) {
         uint32_t A = ur16[r / 12870], B = ur16[r % 12870] ;
         for (int o=0; o<2; o++) {
            uint32_t v = o ? B : A ;
            for (int fi=0; fi<4; fi++)
               x |= (v >> (fi * 4) & 15) << (fi * 8 + o * 4) ;
         }
      } else {
         int v[4] ;
         for (int i=3; i>=0; i--)
            v[i] = (int)(r % 70), r /= 70 ;
         int i = 0 ;
         for (int o=0; o<2; o++)
            for (int ax : {2, 1}) {
               uint32_t b = ur8[v[i++]] ;
               int f1 = ax == 2 ? 1 : 0, f2 = ax == 2 ? 3 : 2 ;
               x |= (b & 15) << (f1 * 8 + o * 4) |
                    (b >> 4 & 15) << (f2 * 8 + o * 4) ;
            }
      }
      colOf(kind - 2, x, g) ;
   }
   Line lineAt(size_t i) const {
      Line l ;
      for (uint32_t j=off[i]; j<off[i+1]; j++)
         l.push_back(byteTok(bytes[j])) ;
      return l ;
   }
   // the line of rank r: a kept line, or a stage move to a position
   // one closer, repeatedly
   Line lineOf(u64 r) const {
      Line out ;
      s8 g[48], h[48] ;
      unrankG(r, g) ;
      for (;;) {
         int d = dist[r] ;
         if (d == 0)
            return out ;
         uint32_t s = src[r] ;
         if (s != 0xFFFFFFFFu) {
            size_t i = s & 0x3FFFFFF ;
            if ((int)(off[i+1] - off[i]) == d) {
               Line l = symLine(syms[s >> 26], lineAt(i)) ;
               out.insert(out.end(), l.begin(), l.end()) ;
               return out ;
            }
         }
         bool found = false ;
         for (auto &a : acts) {
            for (int k=0; k<48; k++)
               h[a.D[k]] = g[k] ;
            u64 r2 ;
            if (rankG(h, r2) && dist[r2] == d - 1) {
               out.push_back(a.l[0]) ;
               std::copy(h, h + 48, g) ;
               r = r2 ;
               found = true ;
               break ;
            }
         }
         if (!found)
            error("! certified pair stage: no move to a closer position") ;
      }
   }
   bool load(const std::string &dir, const std::string &cache,
             std::string &err) ;
} ;

bool readLines(const std::string &dir, std::vector<uint32_t> &off,
               std::vector<unsigned char> &bytes, std::string &err) {
   std::vector<std::string> fs ;
   if (DIR *dd = opendir(dir.c_str())) {
      while (dirent *e = readdir(dd)) {
         std::string n = e->d_name ;
         if (n.size() > 4 && n.compare(n.size() - 4, 4, ".txt") == 0)
            fs.push_back(dir + "/" + n) ;
      }
      closedir(dd) ;
   }
   if (fs.empty()) {
      err = "no line files in " + dir ;
      return false ;
   }
   std::sort(fs.begin(), fs.end()) ;
   Line l ;
   for (auto &f : fs) {
      std::ifstream in(f) ;
      std::string s ;
      while (std::getline(in, s)) {
         while (!s.empty() && (s.back() == '\r' || s.back() == ' '))
            s.pop_back() ;
         if (!parseLine(s, l, 3)) {
            err = "bad line in " + f + ": " + s ;
            return false ;
         }
         off.push_back((uint32_t)bytes.size()) ;
         for (auto &t : l)
            bytes.push_back(tokByte(t)) ;
      }
   }
   off.push_back((uint32_t)bytes.size()) ;
   return true ;
}

bool OStage::load(const std::string &dir, const std::string &cache,
                  std::string &err) {
   double t0 = walltime() ;
   if (!readLines(dir, off, bytes, err))
      return false ;
   size_t NL = off.size() - 1 ;
   if (NL >= (1u << 26)) {
      err = name + ": too many lines" ;
      return false ;
   }
   int maxLine = 0 ;
   for (size_t i=0; i<NL; i++)
      maxLine = std::max(maxLine, (int)(off[i+1] - off[i])) ;
   u64 fp = fnv(bytes.data(), bytes.size(),
                fnv(off.data(), off.size() * 4, fnv(&total, 8, 14695981039346656037ULL))) ;
   const int version = 1 ;
   fp = fnv(&version, sizeof version, fp) ;
   char hx[24] ;
   snprintf(hx, sizeof hx, "%016llx", fp) ;
   std::string path = cache + "/obl-" + name + "-" + hx + ".tab" ;
   dist.assign(total, 0xFF) ;
   src.assign(total, 0xFFFFFFFFu) ;
   bool cached = false ;
   {
      std::ifstream in(path, std::ios::binary) ;
      if (in) {
         in.read((char *)dist.data(), (std::streamsize)total) ;
         in.read((char *)src.data(), (std::streamsize)(total * 4)) ;
         cached = (bool)in ;
      }
   }
   if (!cached) {
      std::cerr << "certified pair stage " << name << ": building "
                << total << " positions from " << NL
                << " kept lines (single-threaded, cached after)"
                << std::endl ;
      s8 g[48], h[48] ;
      long clash = 0 ;
      for (size_t i=0; i<NL; i++) {
         Line l = lineAt(i) ;
         for (int s : ss) {
            positionOf(symLine(syms[s], l), g) ;
            u64 r ;
            if (!rankG(g, r)) {
               err = name + ": a kept line's image is not a stage start" ;
               return false ;
            }
            uint32_t v = (uint32_t)(i | (size_t)s << 26) ;
            if (src[r] != 0xFFFFFFFFu && (src[r] & 0x3FFFFFF) != i)
               clash++ ;
            src[r] = v ;
            dist[r] = (unsigned char)l.size() ;
         }
      }
      if (clash) {
         err = name + ": positions with two kept lines" ;
         return false ;
      }
      std::cerr << "  seeds placed (" << (int)(walltime() - t0) << "s)"
                << std::endl ;
      for (int d=0; ; d++) {
         long n = 0 ;
         for (u64 r=0; r<total; r++) {
            if (dist[r] != d)
               continue ;
            n++ ;
            unrankG(r, g) ;
            for (auto &a : acts) {
               for (int k=0; k<48; k++)
                  h[k] = g[a.D[k]] ;   // the position a takes to g
               u64 r2 ;
               if (rankG(h, r2) && dist[r2] > d + 1)
                  dist[r2] = (unsigned char)(d + 1) ;
            }
         }
         std::cerr << "  level " << d << ": " << n << " ("
                   << (int)(walltime() - t0) << "s)" << std::endl ;
         if (d >= maxLine) {
            bool more = false ;
            for (u64 r=0; r<total && !more; r++)
               more = dist[r] != 0xFF && dist[r] > d ;
            if (!more)
               break ;
         }
      }
      std::ofstream out(path, std::ios::binary) ;
      out.write((char *)dist.data(), (std::streamsize)total) ;
      out.write((char *)src.data(), (std::streamsize)(total * 4)) ;
      if (!out)
         std::cerr << "  (could not write the cache " << path << ")"
                   << std::endl ;
   }
   long un = 0 ;
   for (u64 r=0; r<total; r++) {
      if (dist[r] == 0xFF)
         un++ ;
      else
         W = std::max(W, (int)dist[r]) ;
   }
   if (un) {
      err = name + ": " + std::to_string(un) + " positions not reached" ;
      return false ;
   }
   // self-check: sampled lines solve their positions at their lengths
   std::mt19937_64 rr(12345) ;
   for (int i=0; i<2000; i++) {
      u64 r = rr() % total, r2 ;
      s8 g[48] ;
      unrankG(r, g) ;
      Line l = lineOf(r) ;
      applyLine(l, g) ;
      if ((int)l.size() != dist[r] || !rankG(g, r2) || dist[r2] != 0) {
         err = name + ": a rebuilt line does not solve its position" ;
         return false ;
      }
   }
   std::cerr << "certified pair stage " << name << ": worst " << W
             << (cached ? " (cached)" : "") << std::endl ;
   return true ;
}

// ---- the boundary choice (certsolve's choose)
bool poolLine(std::string l, Line &out) {
   while (!l.empty() && (l.back() == '\n' || l.back() == '\r' ||
                         l.back() == ' '))
      l.pop_back() ;
   if (l.empty() || l[0] == '#')
      return false ;
   if (l.size() >= 3 && l[l.size()-3] == ' ' && l[l.size()-2] == 'D')
      l.resize(l.size() - 3) ;
   size_t a = 0 ;
   while (a < l.size() && l[a] == ' ')
      a++ ;
   size_t e = a ;
   while (e < l.size() && isdigit((unsigned char)l[e]))
      e++ ;
   if (e > a && (e == l.size() || l[e] == ' '))
      a = e ;
   if (l.find('\t') != std::string::npos)
      a = l.find('\t') + 1 ;
   return parseLine(l.substr(a), out, 3) && !out.empty() ;
}

// Search actions, compact: the effect D and the moves packed in bytes.
struct SAct { s8 D[48] ; uint32_t off ; unsigned char len ; } ;
struct SActs {
   std::vector<SAct> v ;
   std::vector<unsigned char> bytes ;
   Line line(const SAct &a) const {
      Line l ;
      for (uint32_t j=a.off; j<a.off+a.len; j++)
         l.push_back(byteTok(bytes[j])) ;
      return l ;
   }
} ;

bool buildActs(const std::string &poolDir, int C, bool keepUD,
               SActs &acts, std::string &err) {
   // open addressing over action indices, keyed by the effect
   std::vector<uint32_t> table(1u << 20, 0xFFFFFFFFu) ;
   size_t used = 0 ;
   auto hashD = [](const s8 *D) {
      return fnv(D, 48, 14695981039346656037ULL) ;
   } ;
   auto add = [&](Line l) {
      simplify(l) ;
      if (l.empty() || (int)l.size() > C)
         return ;
      SAct a ;
      mapOf(l, a.D) ;
      bool id = true ;
      for (int k=0; k<48; k++)
         id &= a.D[k] == k ;
      if (id)
         return ;
      if (keepUD)
         for (int k=0; k<48; k++)
            if (!side(faceOfK(k)) && groupOf(a.D[k]) != groupOf(k))
               return ;
      size_t mask = table.size() - 1, h = hashD(a.D) & mask ;
      for (; table[h] != 0xFFFFFFFFu; h = (h + 1) & mask) {
         SAct &b = acts.v[table[h]] ;
         if (std::equal(a.D, a.D + 48, b.D)) {
            if (b.len > l.size()) {
               b.off = (uint32_t)acts.bytes.size() ;
               b.len = (unsigned char)l.size() ;
               for (auto &t : l)
                  acts.bytes.push_back(tokByte(t)) ;
            }
            return ;
         }
      }
      a.off = (uint32_t)acts.bytes.size() ;
      a.len = (unsigned char)l.size() ;
      for (auto &t : l)
         acts.bytes.push_back(tokByte(t)) ;
      table[h] = (uint32_t)acts.v.size() ;
      acts.v.push_back(a) ;
      if (++used * 2 > table.size()) {   // grow
         std::vector<uint32_t> t2(table.size() * 2, 0xFFFFFFFFu) ;
         size_t m2 = t2.size() - 1 ;
         for (uint32_t i=0; i<acts.v.size(); i++) {
            size_t g = hashD(acts.v[i].D) & m2 ;
            while (t2[g] != 0xFFFFFFFFu)
               g = (g + 1) & m2 ;
            t2[g] = i ;
         }
         table.swap(t2) ;
      }
   } ;
   for (int f=0; f<6; f++)
      for (int q=1; q<=3; q++)
         add({Tok{f, 1, q}}) ;
   const char *pools[5] = {"pair3.cls", "p8s10.cls", "p9.cls", "eg8.cls",
                           "c12x.cls"} ;
   for (auto p : pools) {
      std::ifstream in(poolDir + "/" + p) ;
      if (!in) {
         err = "cannot read pool " + poolDir + "/" + p ;
         return false ;
      }
      std::string s ;
      Line l ;
      while (std::getline(in, s)) {
         if (!poolLine(s, l) || (int)l.size() > C)
            continue ;
         Line inv = invLine(l) ;
         for (auto &y : syms) {
            add(symLine(y, l)) ;
            add(symLine(y, inv)) ;
         }
      }
   }
   std::vector<uint32_t>().swap(table) ;
   std::stable_sort(acts.v.begin(), acts.v.end(),
                    [](const SAct &a, const SAct &b) {
                       return a.len < b.len ; }) ;
   acts.v.shrink_to_fit() ;
   return true ;
}

struct Choice { int c0 = 0, total = 0 ; bool searched = false ; Line P ; } ;

template <class GetActs>
Choice choose(const OStage &A, const OStage &B, GetActs getActs,
              const s8 *G, int X, int SL, int DEEP, int DP) {
   Choice ch ;
   u64 rA ;
   if (!A.rankG(G, rA))
      error("! certified pair: not at the stage start") ;
   const Line L0 = A.lineOf(rA) ;
   ch.c0 = (int)L0.size() ;
   ch.total = 1 << 20 ;
   auto eval = [&](Line P) {
      simplify(P) ;
      if ((int)P.size() >= ch.total)
         return ;
      s8 g[48] ;
      std::copy(G, G + 48, g) ;
      applyLine(P, g) ;
      u64 r1, r2 ;
      if (!A.rankG(g, r1) || A.dist[r1] != 0 || !B.rankG(g, r2))
         return ;
      int t = (int)P.size() + B.dist[r2] ;
      if (t >= ch.total || !keepOthers(A.ud(), P))
         return ;
      ch.total = t ;
      ch.P = P ;
   } ;
   eval(L0) ;
   if (ch.total <= X)
      return ch ;
   ch.searched = true ;
   // greedy: the first alternative within the budget is taken
   for (int s : A.ss) {
      eval(symLine(syms[s], L0)) ;
      if (ch.total <= X)
         return ch ;
   }
   const SActs &AS = getActs() ;
   const std::vector<SAct> &acts = AS.v ;
   s8 y[48], y1[48] ;
   for (auto &a : acts) {
      if (ch.total <= X)
         return ch ;
      for (int k=0; k<48; k++)
         y[a.D[k]] = G[k] ;
      u64 ry ;
      if (!A.rankG(y, ry))
         continue ;
      if ((int)a.len + A.dist[ry] > ch.c0 + SL)
         continue ;
      Line P = AS.line(a), l = A.lineOf(ry) ;
      P.insert(P.end(), l.begin(), l.end()) ;
      eval(P) ;
   }
   if (ch.total <= X || DEEP < 0)
      return ch ;
   for (auto &a1 : acts) {
      for (int k=0; k<48; k++)
         y1[a1.D[k]] = G[k] ;
      u64 r1 ;
      if (!A.rankG(y1, r1))
         continue ;
      if ((int)a1.len + A.dist[r1] > ch.c0 + SL + DEEP)
         continue ;
      if (ch.total <= X)
         return ch ;
      for (auto &a2 : acts) {
         if ((int)a2.len > DP ||
             (int)(a1.len + a2.len) > ch.c0 + SL)
            break ;
         for (int k=0; k<48; k++)
            y[a2.D[k]] = y1[k] ;
         u64 ry ;
         if (!A.rankG(y, ry))
            continue ;
         if ((int)(a1.len + a2.len) + A.dist[ry] > ch.c0 + SL)
            continue ;
         Line P = AS.line(a1), P2 = AS.line(a2) ;
         P.insert(P.end(), P2.begin(), P2.end()) ;
         Line l = A.lineOf(ry) ;
         P.insert(P.end(), l.begin(), l.end()) ;
         eval(P) ;
      }
   }
   return ch ;
}

// certsolve's --bound settings, with 3ax + 4op <= 38 (P = 71)
const int XUD = 33, XAX = 38, PROP = 10, SLACK = 6, DEEPS = 6, DEEPP = 8 ;
// That guarantees XUD + XAX = 71 per pair.  69 per pair is proved for
// the same certificate, but not yet that this search always finds it;
// phase 2 aims at 69 - (phase 1 length), and worst-case plans use 69
// tentatively (todo.md: close the gap).
const int PROVED = 69 ;

}   // namespace

struct CertOblique::Impl {
   OStage st[4] ;
   SActs acts[2] ;
   bool actsBuilt[2] = {false, false} ;
   std::string poolDir ;
   double avg = -1 ;
   long searches = 0, over[2] = {0, 0}, overProved = 0 ;
   const SActs &actsFor(int ph) {
      if (!actsBuilt[ph]) {
         double t0 = walltime() ;
         std::string err ;
         if (!buildActs(poolDir, PROP, ph == 1, acts[ph], err))
            error(("! " + err).c_str()) ;
         actsBuilt[ph] = true ;
         std::cerr << "certified pair: " << acts[ph].v.size()
                   << " search actions for phase " << ph + 1 << " ("
                   << (int)(walltime() - t0) << "s)" << std::endl ;
      }
      return acts[ph] ;
   }
   // One phase of one pair: the moves (and G advanced through them).
   // plain: the table lines only, no search (for cost sampling).
   // X: the target (default the phase's budget); the search keeps the
   // best it finds when it cannot meet a tighter target.
   Line phase(int ph, s8 *G, bool plain = false, int X = 0) {
      const OStage &A = st[2 * ph], &B = st[2 * ph + 1] ;
      int budget = ph ? XAX : XUD ;
      if (plain)
         X = 1 << 20 ;
      else if (X <= 0 || X > budget)
         X = budget ;
      Choice ch = choose(A, B, [&]() -> const SActs & {
                            return actsFor(ph) ; },
                         G, X, SLACK, DEEPS, DEEPP) ;
      searches += ch.searched ;
      if (plain)
         over[ph] += ch.total > (ph ? XAX : XUD) ;
      if (!plain && ch.total > budget)
         error("! certified pair: the boundary choice exceeds its "
               "budget") ;
      Line P = ch.P ;
      applyLine(P, G) ;
      u64 r ;
      if (!B.rankG(G, r))
         error("! certified pair: not at the second stage's start") ;
      Line Q = B.lineOf(r) ;
      applyLine(Q, G) ;
      if (!B.rankG(G, r) || B.dist[r] != 0)
         error("! certified pair: stage goal not reached") ;
      P.insert(P.end(), Q.begin(), Q.end()) ;
      return P ;
   }
} ;

CertOblique::CertOblique() {}
CertOblique::~CertOblique() {}

bool CertOblique::load(const std::string &certDir,
                       const std::string &cacheDir, std::string &err) {
   initGeometry() ;
   impl = std::make_unique<Impl>() ;
   impl->poolDir = certDir + "/../pools" ;
   const char *sub[4] = {"none..aUbU", "aUbU..aDbD", "3ax", "4op"} ;
   for (int k=0; k<4; k++) {
      impl->st[k].init(k) ;
      if (!impl->st[k].load(certDir + "/oblique/stages/" + sub[k],
                            cacheDir, err))
         return false ;
   }
   return true ;
}

void CertOblique::solve(Centres &cen, MoveSink &sink, int n,
                        const std::vector<int> &rows, const xorbit &ref) {
   (void)n ;
   int face[6] ;
   for (int f=0; f<6; f++)
      face[ref.a[4 * f]] = f ;
   auto readPair = [&](int p, int q, s8 *G) {
      for (int o=0; o<2; o++) {
         xorbit x = o ? cen.get(p, q) : cen.get(q, p) ;
         for (int j=0; j<24; j++)
            G[kOf(o, j)] = (s8)(o * 6 + face[x.a[j]]) ;
      }
   } ;
   // phase 1 of every pair, then phase 2 of every pair (aiming at 69 -
   // the pair's phase 1 length)
   std::vector<int> len0(rows.size() * rows.size(), 0) ;
   for (int ph=0; ph<2; ph++)
      for (size_t a=0; a<rows.size(); a++)
         for (size_t b=a+1; b<rows.size(); b++) {
            int p = rows[a], q = rows[b] ;
            s8 G[48], H[48] ;
            readPair(p, q, G) ;
            int &l0 = len0[a * rows.size() + b] ;
            Line l = impl->phase(ph, G, false, ph ? PROVED - l0 : 0) ;
            if (!ph)
               l0 = (int)l.size() ;
            else if (l0 + (int)l.size() > PROVED)
               impl->overProved++ ;
            for (auto &t : l)
               sink.move(t.f, t.d == 1 ? 1 : t.d == 2 ? p : q, t.q) ;
            readPair(p, q, H) ;
            if (!std::equal(G, G + 48, H))
               error("! certified pair: the cube disagrees with the "
                     "stage model") ;
         }
   for (int r : rows)
      for (int c : rows)
         if (r != c) {
            xorbit x = cen.get(r, c) ;
            for (int j=0; j<24; j++)
               if (x.a[j] != ref.a[j])
                  error("! certified pairs left an oblique unsolved") ;
         }
   if (impl->overProved)
      std::cerr << "certified pair: " << impl->overProved << " pair(s) "
                << "over the tentative 69 (71 still holds)" << std::endl ;
}

int CertOblique::pairBound() const {
   return PROVED ;
}

double CertOblique::cost(int k, bool odd, bool worst) {
   (void)odd ;
   double pairs = (double)k * (k - 1) / 2.0 ;
   if (worst)
      return pairs * pairBound() ;
   if (impl->avg < 0) {
      // random pairs (each orbit a uniformly random colouring), by the
      // plain table lines (the boundary search, rarely needed, can only
      // shorten them)
      std::mt19937_64 rr(271828) ;
      double s = 0 ;
      const int N = 2000 ;
      for (int i=0; i<N; i++) {
         s8 G[48] ;
         for (int o=0; o<2; o++) {
            int c[24] ;
            for (int j=0; j<24; j++)
               c[j] = j / 4 ;
            std::shuffle(c, c + 24, rr) ;
            for (int j=0; j<24; j++)
               G[kOf(o, j)] = (s8)(o * 6 + c[j]) ;
         }
         s += (double)impl->phase(0, G, true).size() ;
         s += (double)impl->phase(1, G, true).size() ;
      }
      impl->avg = s / N ;
      if (const char *e = getenv("OBLMAX")) {
         // the full search on random pairs: histogram of pair lengths
         int M = atoi(e), worst = 0 ;
         std::map<int, long> h ;
         s8 G[48] ;
         for (int i=0; i<M; i++) {
            for (int o=0; o<2; o++) {
               int cc[24] ;
               for (int j=0; j<24; j++)
                  cc[j] = j / 4 ;
               std::shuffle(cc, cc + 24, rr) ;
               for (int j=0; j<24; j++)
                  G[kOf(o, j)] = (s8)(o * 6 + cc[j]) ;
            }
            int l0 = (int)impl->phase(0, G, false).size() ;
            int t = l0 + (int)impl->phase(1, G, false, PROVED - l0).size() ;
            h[t]++ ;
            worst = std::max(worst, t) ;
         }
         std::cerr << "certified pair: " << M << " searched pairs, worst "
                   << worst << ":" ;
         for (auto &x : h)
            std::cerr << " " << x.first << ":" << x.second ;
         std::cerr << std::endl ;
      }
      if (getenv("OBLSTAT"))
         std::cerr << "certified pair: plain lines average " << impl->avg
                   << ", over budget " << impl->over[0] << " (1ud+2ud), "
                   << impl->over[1] << " (3ax+4op) of " << N << std::endl ;
   }
   return pairs * impl->avg ;
}

std::string CertOblique::name() const {
   std::string s = "cert-oblique" ;
   for (auto &st : impl->st)
      s += " " + st.name + ":" + std::to_string(st.W) ;
   return s + ", bound " + std::to_string(pairBound()) +
          " (proved; search guarantees " + std::to_string(XUD + XAX) + ")" ;
}

std::string CertOblique::fetch(const std::string &dir, std::string &err) {
   std::string cert = dir + "/certificate" ;
   struct stat sb ;
   if (stat((cert + "/oblique/MANIFEST").c_str(), &sb) == 0 &&
       stat((dir + "/pools/p9.cls").c_str(), &sb) == 0)
      return cert ;
   std::string cmd =
      "git clone --depth 1 --filter=blob:none --sparse "
      "https://github.com/rokicki/obliques '" + dir + "' && "
      "git -C '" + dir + "' sparse-checkout set certificate pools" ;
   std::cerr << "fetching the certificates: " << cmd << std::endl ;
   if (system(cmd.c_str()) != 0 ||
       stat((cert + "/oblique/MANIFEST").c_str(), &sb) != 0) {
      err = "could not fetch https://github.com/rokicki/obliques into " +
            dir ;
      return "" ;
   }
   return cert ;
}

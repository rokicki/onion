#include "cert.h"
#include <dirent.h>
#include <algorithm>
#include <array>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <unordered_map>
#include "xcube.h"

#include "certcommon.h"
using namespace certc ;

namespace {

// Dense rank of a stage position: per target group in order, the colex
// rank of its 4 positions among the free positions not taken by the
// earlier groups.
struct Dense {
   int nf = 0, ng = 0, free[24], tg[6] ;
   unsigned long long radix[6], total = 1, binom[25][5] ;
   void init(const std::vector<int> &freeK, const std::vector<int> &t) {
      nf = (int)freeK.size() ;
      ng = (int)t.size() ;
      for (int i=0; i<nf; i++)
         free[i] = freeK[i] ;
      for (int i=0; i<ng; i++)
         tg[i] = t[i] ;
      for (int a=0; a<=24; a++)
         for (int b=0; b<=4; b++)
            binom[a][b] = b == 0 ? 1 : a == 0 ? 0
                        : binom[a-1][b-1] + binom[a-1][b] ;
      total = 1 ;
      for (int i=0; i<ng; i++) {
         radix[i] = binom[nf - 4 * i][4] ;
         total *= radix[i] ;
      }
   }
   unsigned long long rank(const signed char *col) const {
      unsigned taken = 0 ;
      unsigned long long r = 0 ;
      for (int g=0; g<ng; g++) {
         unsigned long long rg = 0 ;
         int j = 0, idx = 0 ;
         for (int i=0; i<nf; i++) {
            if (taken >> i & 1)
               continue ;
            if (col[free[i]] == tg[g]) {
               j++ ;
               rg += binom[idx][j] ;
               taken |= 1u << i ;
            }
            idx++ ;
         }
         r = r * radix[g] + rg ;
      }
      return r ;
   }
   // the same rank from per-group masks over the free positions
   unsigned long long rankMasks(const unsigned *m) const {
      unsigned taken = 0 ;
      unsigned long long r = 0 ;
      for (int g=0; g<ng; g++) {
         unsigned long long rg = 0 ;
         int j = 0 ;
         for (unsigned x=m[g]; x; x &= x - 1) {
            int b = __builtin_ctz(x) ;
            int idx = b - __builtin_popcount(taken & ((1u << b) - 1)) ;
            rg += binom[idx][++j] ;
         }
         taken |= m[g] ;
         r = r * radix[g] + rg ;
      }
      return r ;
   }
   // col gets the solved groups S home, the target groups placed, -1
   // elsewhere
   void unrank(unsigned long long r, signed char *col, int S) const {
      for (int k=0; k<24; k++)
         col[k] = (S >> (k / 4) & 1) ? (signed char)(k / 4) : -1 ;
      unsigned long long rg[6] ;
      for (int g=ng-1; g>=0; g--) {
         rg[g] = r % radix[g] ;
         r /= radix[g] ;
      }
      unsigned taken = 0 ;
      for (int g=0; g<ng; g++) {
         int rem[24], n = 0 ;
         for (int i=0; i<nf; i++)
            if (!(taken >> i & 1))
               rem[n++] = i ;
         unsigned long long x = rg[g] ;
         for (int j=4, p=n-1; j>0; p--)
            if (x >= binom[p][j]) {
               x -= binom[p][j] ;
               taken |= 1u << rem[p] ;
               col[free[rem[p]]] = (signed char)tg[g] ;
               j-- ;
            }
      }
   }
} ;

int groupMask(const std::string &s) {
   if (s == "none")
      return 0 ;
   int m = 0 ;
   for (char ch : s) {
      const char *p = strchr(faceorder, ch) ;
      if (!p || !*p)
         return -1 ;
      m |= 1 << (p - faceorder) ;
   }
   return m ;
}

}   // namespace

// The probe: the move maps of the target orbit on the reference cube:
// the depth-2 x-centre orbit (2, 2) of a 6x6x6 (depths 1, 2), or the
// middle-line orbit (2, 3) of a 5x5x5 (depths 1, 2, 3 = the middle).
struct Probe {
   int maxd = 2 ;
   int dst[6][4][4][24] ;   // the piece at k goes to dst[f][d][q][k]
   void init(bool mid) {
      int n = mid ? 5 : 6, c = mid ? 3 : 2 ;
      maxd = mid ? 3 : 2 ;
      for (int f=0; f<6; f++)
         for (int d=1; d<=maxd; d++)
            for (int q=1; q<=3; q++) {
               xcube cb(n, 'U') ;
               cb.move(mv{d, (short)f, (short)q}) ;
               xorbit x = cb.getorbit(2, c) ;
               for (int j=0; j<24; j++)
                  dst[f][d][q][x.a[j]] = j ;
            }
   }
   void apply(const Line &l, signed char *col) const {
      signed char b[24] ;
      for (auto &t : l) {
         for (int k=0; k<24; k++)
            b[dst[t.f][t.d][t.q][k]] = col[k] ;
         std::copy(b, b + 24, col) ;
      }
   }
} ;

struct CertDiagonal::Stage {
   std::string name ;
   int S = 0, T = 0, worst = 0, longest = 0 ;
   std::vector<int> tg, freeK ;
   Dense D ;
   std::vector<unsigned char> R ;
   struct Act { unsigned char dst[24] ; Line l ; } ;
   std::vector<Act> acts ;
   std::unordered_map<unsigned long long, Line> seeds ;  // rank -> line
   std::vector<Line> lines ;
   const Probe *P = nullptr ;
   std::string prefix ;   // cache file prefix ("" diagonal, "mid-")

   void goal(signed char *g) const {
      for (int k=0; k<24; k++)
         g[k] = ((S | T) >> (k / 4) & 1) ? (signed char)(k / 4) : -1 ;
   }
   bool homeS(const signed char *col) const {
      for (int k=0; k<24; k++)
         if ((S >> (k / 4) & 1) && col[k] != k / 4)
            return false ;
      return true ;
   }
   bool read(const std::string &dir, std::string &err) {
      size_t dd = name.find("..") ;
      S = groupMask(name.substr(0, dd)) ;
      T = groupMask(name.substr(dd + 2)) ;
      if (S < 0 || T <= 0 || (S & T)) {
         err = "bad stage name " + name ;
         return false ;
      }
      for (int g=0; g<6; g++)
         if (T >> g & 1)
            tg.push_back(g) ;
      for (int k=0; k<24; k++)
         if (!(S >> (k / 4) & 1))
            freeK.push_back(k) ;
      DIR *d = opendir(dir.c_str()) ;
      if (!d) {
         err = "cannot open " + dir ;
         return false ;
      }
      std::vector<std::string> files ;
      while (dirent *e = readdir(d)) {
         std::string f = e->d_name ;
         if (f.size() > 5 && f[0] == 'w' &&
             f.compare(f.size() - 4, 4, ".txt") == 0)
            files.push_back(dir + "/" + f) ;
      }
      closedir(d) ;
      std::sort(files.begin(), files.end()) ;
      for (auto &f : files) {
         std::ifstream in(f) ;
         std::string s ;
         Line l ;
         while (std::getline(in, s)) {
            if (s.find_first_not_of(" \t\r") == std::string::npos)
               continue ;
            if (!parseLine(s, l, P->maxd)) {
               err = "bad line in " + f + ": " + s ;
               return false ;
            }
            lines.push_back(l) ;
            longest = std::max(longest, (int)l.size()) ;
         }
      }
      if (lines.empty()) {
         err = "no lines in " + dir ;
         return false ;
      }
      return true ;
   }
   void addAct(const Line &l, std::map<std::string, size_t> &seen) {
      Act a ;
      a.l = l ;
      signed char c[24] ;
      for (int k=0; k<24; k++)
         c[k] = (signed char)k ;
      P->apply(l, c) ;
      // c[j] = the piece now at j: the piece at k goes to j
      for (int j=0; j<24; j++)
         a.dst[(int)c[j]] = (unsigned char)j ;
      for (int k=0; k<24; k++)
         if ((S >> (k / 4) & 1) && a.dst[k] / 4 != k / 4)
            return ;
      // on the stage only the free positions matter (solved groups'
      // pieces stay on their face, and their colours are alike)
      std::string key ;
      bool id = true ;
      for (int k=0; k<24; k++)
         if (!(S >> (k / 4) & 1)) {
            key += (char)a.dst[k] ;
            id &= a.dst[k] == k ;
         }
      if (id)
         return ;
      auto it = seen.find(key) ;
      if (it == seen.end()) {
         seen[key] = acts.size() ;
         acts.push_back(a) ;
      } else if (acts[it->second].l.size() > l.size())
         acts[it->second] = a ;
   }
   bool build(const std::vector<Sym> &syms, const std::string &cache,
              std::string &err) {
      D.init(freeK, tg) ;
      std::map<std::string, size_t> seen ;
      for (int f=0; f<6; f++)
         for (int q=1; q<=3; q++)
            addAct({{f, 1, q}}, seen) ;
      signed char g[24], c[24] ;
      goal(g) ;
      for (auto &l : lines)
         for (auto &y : syms) {
            Line m = symLine(y, l) ;
            if ((int)l.size() <= 6) {
               addAct(m, seen) ;
               addAct(invLine(m), seen) ;
            }
            // the position m solves: the goal with m undone
            std::copy(g, g + 24, c) ;
            P->apply(invLine(m), c) ;
            if (!homeS(c))
               continue ;
            auto r = D.rank(c) ;
            auto it = seeds.find(r) ;
            if (it == seeds.end() || it->second.size() > m.size())
               seeds[r] = m ;
         }
      R.assign(D.total, 255) ;
      unsigned long long h = 1469598103934665603ULL ;
      h = fnv(name.data(), name.size(), h) ;
      for (auto &l : lines)
         for (auto &t : l) {
            int v = t.f * 64 + t.d * 4 + t.q ;
            h = fnv(&v, sizeof v, h) ;
         }
      char hx[20] ;
      snprintf(hx, sizeof hx, "%016llx", h) ;
      std::string file = cache.empty() ? "" : cache + "/" + prefix +
                         name + "-" + hx + ".len" ;
      bool have = false ;
      if (!file.empty()) {
         std::ifstream in(file, std::ios::binary) ;
         if (in.read((char *)R.data(), (std::streamsize)R.size()) &&
             in.peek() == EOF)
            have = true ;
      }
      if (!have) {
         fprintf(stderr, "cert %s: %zu actions, %llu positions\n",
                 name.c_str(), acts.size(), D.total) ;
         search() ;
         if (!file.empty()) {
            std::ofstream out(file, std::ios::binary) ;
            out.write((const char *)R.data(), (std::streamsize)R.size()) ;
         }
      }
      worst = 0 ;
      for (auto x : R) {
         if (x == 255) {
            err = name + ": some positions not reached" ;
            return false ;
         }
         worst = std::max(worst, (int)x) ;
      }
      if (worst > longest) {
         err = name + ": rebuilt worst above the longest kept line" ;
         return false ;
      }
      return true ;
   }
   // Levels from the goal and the seeds: each position of level v
   // marks the positions one action before it at v + cost.  Actions
   // are sorted by cost, so a deep level stops at the first one too
   // long (every position is within the longest kept line).
   void search() {
      std::stable_sort(acts.begin(), acts.end(),
                       [](const Act &x, const Act &y) {
                          return x.l.size() < y.l.size() ; }) ;
      signed char g[24] ;
      goal(g) ;
      R[D.rank(g)] = 0 ;
      for (auto &kv : seeds)
         if (R[kv.first] > kv.second.size())
            R[kv.first] = (unsigned char)kv.second.size() ;
      // per action: where the piece now at p was (as a free index)
      int fi[24] ;
      for (int k=0; k<24; k++)
         fi[k] = -1 ;
      for (int i=0; i<D.nf; i++)
         fi[D.free[i]] = i ;
      std::vector<std::array<unsigned char, 24>> from(acts.size()) ;
      for (size_t j=0; j<acts.size(); j++)
         for (int k=0; k<24; k++)
            if (fi[k] >= 0)
               from[j][acts[j].dst[k]] = (unsigned char)fi[k] ;
      signed char col[24] ;
      int pos[24], grp[24] ;
      std::vector<unsigned long long> rq(acts.size()) ;
      for (int v=0; v<longest; v++) {
         unsigned long long at = 0 ;
         for (unsigned long long r=0; r<D.total; r++) {
            if (R[r] != v)
               continue ;
            at++ ;
            D.unrank(r, col, S) ;
            int np = 0 ;
            for (int k=0; k<24; k++)
               for (int g=0; g<D.ng; g++)
                  if (col[k] == D.tg[g] && !(S >> (k / 4) & 1))
                     pos[np] = k, grp[np++] = g ;
            // ranks first (prefetching their lengths), then updates
            size_t na = 0 ;
            for (; na<acts.size(); na++) {
               if (v + (int)acts[na].l.size() > longest)
                  break ;
               // the position the action takes to col
               unsigned m[6] = {0, 0, 0, 0, 0, 0} ;
               const unsigned char *f = from[na].data() ;
               for (int i=0; i<np; i++)
                  m[grp[i]] |= 1u << f[pos[i]] ;
               rq[na] = D.rankMasks(m) ;
               __builtin_prefetch(&R[rq[na]], 1) ;
            }
            for (size_t j=0; j<na; j++) {
               unsigned char nv = (unsigned char)(v + acts[j].l.size()) ;
               if (R[rq[j]] > nv)
                  R[rq[j]] = nv ;
            }
         }
         fprintf(stderr, "cert %s: level %d, %llu positions, %.0fs\n",
                 name.c_str(), v, at, duration()) ;
      }
   }
   // the line for col (colours by face, -1 for other colours allowed)
   bool solve(signed char *c, Line &out) const {
      signed char s[24], n[24] ;
      for (int k=0; k<24; k++)
         s[k] = (c[k] >= 0 && ((S | T) >> c[k] & 1)) ? c[k] : -1 ;
      for (int guard=0; guard<256; guard++) {
         auto r = D.rank(s) ;
         int d = R[r] ;
         if (d == 0)
            return true ;
         auto it = seeds.find(r) ;
         if (it != seeds.end() && (int)it->second.size() == d) {
            out.insert(out.end(), it->second.begin(), it->second.end()) ;
            return true ;
         }
         bool step = false ;
         for (auto &a : acts) {
            int cost = (int)a.l.size() ;
            if (cost > d)
               continue ;
            for (int k=0; k<24; k++)
               n[a.dst[k]] = s[k] ;
            if (R[D.rank(n)] + cost == d) {
               out.insert(out.end(), a.l.begin(), a.l.end()) ;
               std::copy(n, n + 24, s) ;
               step = true ;
               break ;
            }
         }
         if (!step)
            return false ;
      }
      return false ;
   }
} ;

CertDiagonal::CertDiagonal(bool mid_) : mid(mid_), probe(new Probe) {}
CertDiagonal::~CertDiagonal() {}

bool CertDiagonal::load(const std::string &certDir,
                        const std::string &cacheDir, std::string &err) {
   probe->init(mid) ;
   std::string base = certDir + (mid ? "/mid/stages/" : "/diagonal/stages/") ;
   std::vector<std::string> names ;
   if (mid)
      names = {"none..UD", "UD..LFRB"} ;
   else
      names = {"none..D", "D..U", "UD..LFRB"} ;
   auto syms = symmetries() ;
   stages.clear() ;
   for (auto &nm : names) {
      auto st = std::make_unique<Stage>() ;
      st->name = nm ;
      st->P = probe.get() ;
      st->prefix = mid ? "mid-" : "" ;
      if (!st->read(base + nm, err) || !st->build(syms, cacheDir, err))
         return false ;
      stages.push_back(std::move(st)) ;
   }
   return true ;
}

void CertDiagonal::plan(const xorbit &x, const xorbit &ref,
                     std::vector<Tok> &out) const {
   // colours as faces: the face whose reference colour it is
   int face[6] ;
   for (int f=0; f<6; f++)
      face[ref.a[4 * f]] = f ;
   signed char c[24] ;
   for (int k=0; k<24; k++)
      c[k] = (signed char)face[x.a[k]] ;
   out.clear() ;
   for (auto &st : stages) {
      Line l ;
      if (!st->solve(c, l))
         error("! certified stage found no line") ;
      st->P->apply(l, c) ;
      out.insert(out.end(), l.begin(), l.end()) ;
   }
   for (int k=0; k<24; k++)
      if (c[k] != k / 4)
         error("! certified stages did not solve the orbit") ;
}

int CertDiagonal::worst() const {
   int w = 0 ;
   for (auto &st : stages)
      w += st->worst ;
   return w ;
}

std::string CertDiagonal::name() const {
   std::string s = mid ? "cert-mid" : "cert-diagonal" ;
   for (auto &st : stages)
      s += " " + st->name + ":" + std::to_string(st->worst) ;
   return s ;
}

// ---- wings

namespace {

struct WingAct { Line l ; unsigned char dst[24] ; } ;


}   // namespace

static std::vector<WingAct> wingActs ;
static std::vector<Line> wingCycles ;   // wing/cycles.txt, if present
static std::vector<Line> wingPairs ;    // wing/relpairs.txt, expanded

CertWing::CertWing() {}
CertWing::~CertWing() {}

bool CertWing::load(const std::string &certDir, const std::string &,
                    std::string &err) {
   // move maps of the depth-2 wing orbit of a 6x6x6 (our orbit 0)
   int dst[6][3][4][24] ;
   for (int f=0; f<6; f++)
      for (int d=1; d<=2; d++)
         for (int q=1; q<=3; q++) {
            xcube cb(6, 'U') ;
            cb.move(mv{d, (short)f, (short)q}) ;
            xorbit w = cb.wingorbit(0) ;
            for (int s=0; s<24; s++)
               dst[f][d][q][w.a[s]] = s ;
         }
   {
      // optional: one line per 3-cycle (the 3-cycle method's data,
      // longest 12), used by the 3-cycle wing solver only
      // and relcycles.txt: one line per 3-cycle relative to the frame
      // (outer turns not undone; longest 9)
      for (const char *f : {"/wing/cycles.txt", "/wing/relcycles.txt"}) {
         std::ifstream cy(certDir + f) ;
         std::string s ;
         Line l ;
         while (std::getline(cy, s))
            if (!s.empty() && s[0] != '#' && parseLine(s, l) &&
                !l.empty())
               wingCycles.push_back(l) ;
      }
   }
   {
      // optional: pair lines (depths 2 and 3 = two orbits), one per
      // class; every image under the 48 symmetries and inversion
      std::ifstream pr(certDir + "/wing/relpairs.txt") ;
      std::string s ;
      Line l ;
      auto sy = symmetries() ;
      wingPairs.clear() ;
      while (std::getline(pr, s))
         if (!s.empty() && s[0] != '#' && parseLine(s, l, 3) &&
             !l.empty())
            for (auto &y : sy)
               for (int inv=0; inv<2; inv++)
                  wingPairs.push_back(symLine(y, inv ? invLine(l) : l)) ;
   }
   std::string fn = certDir + "/wing/actions.txt" ;
   std::ifstream in(fn) ;
   if (!in) {
      err = "cannot read " + fn ;
      return false ;
   }
   wingActs.clear() ;
   std::string s ;
   while (std::getline(in, s)) {
      if (s.find_first_not_of(" \t\r") == std::string::npos)
         continue ;
      WingAct a ;
      if (!parseLine(s, a.l) || a.l.empty()) {
         err = "bad wing line: " + s ;
         return false ;
      }
      int p[24] ;
      for (int k=0; k<24; k++)
         p[k] = k ;
      for (auto &t : a.l) {
         if (t.d > 2) {
            err = "wing line deeper than 2: " + s ;
            return false ;
         }
         for (int k=0; k<24; k++)
            p[k] = dst[t.f][t.d][t.q][p[k]] ;
      }
      for (int k=0; k<24; k++)
         a.dst[k] = (unsigned char)p[k] ;
      wingActs.push_back(a) ;
   }
   return true ;
}

std::vector<std::vector<Tok>> CertWing::pairLines() const {
   return wingPairs ;
}

std::vector<std::vector<Tok>> CertWing::lines() const {
   std::vector<std::vector<Tok>> v ;
   for (auto &a : wingActs)
      v.push_back(a.l) ;
   v.insert(v.end(), wingCycles.begin(), wingCycles.end()) ;
   return v ;
}

std::string CertWing::name() const {
   return "cert-wing lines " + std::to_string(wingActs.size()) + " + " +
          std::to_string(wingCycles.size()) + " 3-cycles" ;
}

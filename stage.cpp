#include "stage.h"
#include <algorithm>
#include <cstring>
#include <set>
#include <sstream>
#include "moves.h"
#include "xcube.h"

P24 pid24() {
   P24 p ;
   for (int i=0; i<24; i++)
      p[i] = (uchar)i ;
   return p ;
}

P24 pinv(const P24 &p) {
   P24 r ;
   for (int i=0; i<24; i++)
      r[p[i]] = (uchar)i ;
   return r ;
}

xorbit papply(const P24 &p, const xorbit &x) {
   xorbit y ;
   for (int i=0; i<24; i++)
      y.a[p[i]] = x.a[i] ;
   return y ;
}

Frame idFrame() {
   return Frame{0, 1, 2, 3, 4, 5} ;
}

// --------------------------------------------------------------- parse

static Tok parseTok(const std::string &t) {
   size_t j = 0 ;
   while (j < t.size() && isdigit((unsigned char)t[j]))
      j++ ;
   Tok r ;
   r.d = j ? atoi(t.substr(0, j).c_str()) : 1 ;
   const char *p = j < t.size() ? strchr(faceorder, t[j]) : nullptr ;
   if (p == nullptr)
      error("! bad stage token") ;
   r.f = (int)(p - faceorder) ;
   std::string s = t.substr(j + 1) ;
   r.q = s == "" ? 1 : s == "'" ? 3 : 2 ;
   return r ;
}

static std::vector<Tok> parseToks(const std::string &s) {
   std::vector<Tok> v ;
   std::stringstream ss(s) ;
   std::string t ;
   while (ss >> t)
      v.push_back(parseTok(t)) ;
   return v ;
}

static std::vector<Tok> invToks(const std::vector<Tok> &v) {
   std::vector<Tok> r(v.rbegin(), v.rend()) ;
   for (auto &t : r)
      t.q = (4 - t.q) % 4 ;
   return r ;
}

Stage parseStage(const std::string &text) {
   Stage s ;
   s.text = text ;
   std::vector<std::string> parts ;
   std::string cur ;
   char sep = text.find('#') != std::string::npos ? '#' : ';' ;
   for (char ch : text) {
      if (ch == sep) {
         parts.push_back(cur) ;
         cur.clear() ;
      } else
         cur += ch ;
   }
   parts.push_back(cur) ;
   std::vector<Tok> Vs ;
   if (sep == '#') {
      if (parts.size() < 3)
         error("! stage needs C#A#Vs") ;
      s.C = parseToks(parts[0]) ;
      s.A = parseToks(parts[1]) ;
      Vs = parseToks(parts[2]) ;
   } else {
      if (parts.size() < 4)
         error("! stage needs C;W;R;Vs") ;
      s.C = parseToks(parts[0]) ;
      auto w = parseToks(parts[1]), r = parseToks(parts[2]) ;
      s.A = w ;
      s.A.insert(s.A.end(), r.begin(), r.end()) ;
      auto wi = invToks(w) ;
      s.A.insert(s.A.end(), wi.begin(), wi.end()) ;
      Vs = parseToks(parts[3]) ;
   }
   int ci = -1 ;
   for (size_t i=0; i<Vs.size(); i++)
      if (Vs[i].d == 3)
         ci = (int)i ;
   if (ci < 0)
      error("! stage has no column move") ;
   s.pre.assign(Vs.begin(), Vs.begin() + ci) ;
   s.V = Vs[ci] ;
   s.post.assign(Vs.begin() + ci + 1, Vs.end()) ;
   for (auto *v : {&s.C, &s.A, &s.pre, &s.post})
      for (auto &t : *v)
         if (t.d != 1 && t.d != 2)
            error("! unexpected depth in stage token") ;
   return s ;
}

// ------------------------------------------------------------- execute

static Tok rel(Tok t, const Frame &R) {
   t.f = R[t.f] ;
   return t ;
}

static std::vector<Tok> rel(const std::vector<Tok> &v, const Frame &R) {
   std::vector<Tok> r ;
   for (auto t : v)
      r.push_back(rel(t, R)) ;
   return r ;
}

// Apply a token word; depth-2 tokens act on each row in sel.
static void word(const TurnFn &turn, const std::vector<Tok> &w,
                 const std::vector<int> &sel, bool inverse) {
   int L = (int)w.size() ;
   for (int ii=0; ii<L; ii++) {
      const Tok &t = inverse ? w[L - 1 - ii] : w[ii] ;
      int q = inverse ? (4 - t.q) % 4 : t.q ;
      if (t.d == 2) {
         for (int r : sel)
            turn(t.f, r, q) ;
      } else
         turn(t.f, t.d, q) ;
   }
}

// One row-pattern group: the setup A on the selected rows (skipped for
// the empty pattern when A has no outer turns), pre, the column turns,
// post, and the setup undone.
static void groupBlock(const TurnFn &turn, const std::vector<Tok> &A,
                       const std::vector<Tok> &pre,
                       const std::vector<Tok> &post, bool A0,
                       const std::vector<int> &sel,
                       const std::vector<std::array<int,3>> &cols) {
   bool setup = !sel.empty() || A0 ;
   if (setup)
      word(turn, A, sel, false) ;
   word(turn, pre, {}, false) ;
   for (auto &c : cols)
      turn(c[0], c[1], c[2]) ;
   word(turn, post, {}, false) ;
   if (setup)
      word(turn, A, sel, true) ;
}

bool stageToggle = true ;

// A walk over a stage's row-pattern groups.  Between two groups the
// old way undoes the setup on the old rows and does it on the new ones,
// A'(s) A(s').  With A = (row tokens interleaved with outer tokens) and
// P the product of A's outer tokens, A(s) = W(s) P where W(s) is the
// product over the rows r in s of W_r = A_r P' (A_r: A with its row
// tokens on row r only).  W_r moves only orbits holding depth r (outer
// turns map every orbit to itself), so the W_r of different rows
// commute except on the band's own orbits (r1, r2), which the same-band
// leftovers solve afterwards.  So A'(s) A(s') can be done row by row:
// removed rows r first (A_r', then P A_r' for each further one), then
// added rows a (A_a for the first if a row was removed, else P' A_a;
// then P' A_a for each further one), and P at the end when no row was
// added.  Each transition takes whichever way has fewer raw moves, so
// raw counts (and the proven worst case) never go up.
namespace {
struct GroupWalk {
   const TurnFn &turn ;
   const std::vector<Tok> &A, &pre, &post ;
   bool A0 ;
   std::vector<Tok> P ;    // outer tokens of A, in order
   int a1 = 0, a2 = 0 ;    // outer and row tokens of A
   bool started = false ;
   std::vector<int> cur ;
   GroupWalk(const TurnFn &t, const std::vector<Tok> &A_,
             const std::vector<Tok> &pre_, const std::vector<Tok> &post_,
             bool A0_)
      : turn(t), A(A_), pre(pre_), post(post_), A0(A0_) {
      for (auto &x : A)
         if (x.d == 2)
            a2++ ;
         else {
            a1++ ;
            P.push_back(x) ;
         }
   }
   bool setup(const std::vector<int> &s) const { return !s.empty() || A0 ; }
   long rawOld(const std::vector<int> &s) const {
      return setup(s) ? a1 + (long)a2 * (long)s.size() : 0 ;
   }
   void move(const std::vector<int> &sel) {
      std::vector<int> rem, add ;
      for (int r : cur)
         if (!std::count(sel.begin(), sel.end(), r))
            rem.push_back(r) ;
      for (int r : sel)
         if (!std::count(cur.begin(), cur.end(), r))
            add.push_back(r) ;
      long m = (long)rem.size(), k = (long)add.size() ;
      long oldRaw = rawOld(cur) + rawOld(sel) ;
      long newRaw = (a1 + a2) * (m + k) + a1 * (m > 0 && k > 0 ? m + k - 2
                                                               : m + k) ;
      if (!stageToggle || newRaw >= oldRaw) {
         if (setup(cur))
            word(turn, A, cur, true) ;
         if (setup(sel))
            word(turn, A, sel, false) ;
      } else {
         for (size_t i=0; i<rem.size(); i++) {
            if (i > 0)
               word(turn, P, {}, false) ;
            word(turn, A, {rem[i]}, true) ;
         }
         for (size_t i=0; i<add.size(); i++) {
            if (i > 0 || rem.empty())
               word(turn, P, {}, true) ;
            word(turn, A, {add[i]}, false) ;
         }
         if (add.empty())
            word(turn, P, {}, false) ;
      }
      cur = sel ;
   }
   void group(const std::vector<int> &sel,
              const std::vector<std::array<int,3>> &cols) {
      if (!started) {
         if (setup(sel))
            word(turn, A, sel, false) ;
         cur = sel ;
         started = true ;
      } else
         move(sel) ;
      word(turn, pre, {}, false) ;
      for (auto &c : cols)
         turn(c[0], c[1], c[2]) ;
      word(turn, post, {}, false) ;
   }
   void finish() {
      if (started && setup(cur))
         word(turn, A, cur, true) ;
   }
} ;
}

void execGroups(const TurnFn &turn, const Stage &st0, const Frame &R,
                const std::vector<std::pair<std::vector<int>, int>> &gs) {
   std::vector<Tok> A = rel(st0.A, R) ;
   std::vector<Tok> pre = rel(st0.pre, R), post = rel(st0.post, R) ;
   bool A0 = false ;
   for (auto &t : A)
      if (t.d != 2)
         A0 = true ;
   Tok V = rel(st0.V, R) ;
   GroupWalk walk(turn, A, pre, post, A0) ;
   for (auto &g : gs)
      walk.group(g.first, {{V.f, g.second, V.q}}) ;
   walk.finish() ;
}

void execGroup(const TurnFn &turn, const Stage &st0, const Frame &R,
               const std::vector<int> &sel, int coldep) {
   std::vector<Tok> A = rel(st0.A, R) ;
   bool A0 = false ;
   for (auto &t : A)
      if (t.d != 2)
         A0 = true ;
   Tok V = rel(st0.V, R) ;
   groupBlock(turn, A, rel(st0.pre, R), rel(st0.post, R), A0, sel,
              {{V.f, coldep, V.q}}) ;
}

void execStage(const TurnFn &turn, const Stage &st0, const Frame &R,
               const std::vector<int> &rows, const std::vector<int> &deep,
               const std::vector<int> &nearp, const std::vector<int> &farp,
               int mid, const StageFix &fx, int cstart, int midp) {
   std::vector<Tok> C = rel(st0.C, R), A = rel(st0.A, R) ;
   std::vector<Tok> pre = rel(st0.pre, R), post = rel(st0.post, R) ;
   Tok V = rel(st0.V, R) ;
   C.erase(C.begin(), C.begin() + cstart) ;
   bool A0 = false ;      // does the setup have outer parts?
   for (auto &t : A)
      if (t.d != 2)
         A0 = true ;
   execHead(turn, st0, R, rows, cstart) ;
   int vf = V.f, vq = V.q, of = oppface[vf], oq = (4 - vq) % 4 ;
   // Group the column turns by row pattern, and visit the groups that
   // occur in Gray-code order (pattern p is visited at step g, where
   // p = g ^ (g >> 1)), starting with pattern 0.  Only the groups
   // that occur are touched, so wide bands cost nothing extra.
   int w = (int)rows.size() ;
   struct Turn { unsigned g ; int i ; int face ; int dep ; } ;
   std::vector<Turn> turns ;
   auto grayRank = [](unsigned p) {
      for (int s=1; s<32; s<<=1)
         p ^= p >> s ;
      return p ;
   } ;
   for (size_t i=0; i<deep.size(); i++) {
      turns.push_back({grayRank(nearp[i]), (int)(2 * i), vf, deep[i]}) ;
      turns.push_back({grayRank(farp[i]), (int)(2 * i + 1), of, deep[i]}) ;
   }
   if (mid > 0)
      turns.push_back({grayRank(midp), (int)(2 * deep.size()), vf,
                       mid}) ;
   std::sort(turns.begin(), turns.end(), [](const Turn &a, const Turn &b) {
      return a.g != b.g ? a.g < b.g : a.i < b.i ;
   }) ;
   GroupWalk walk(turn, A, pre, post, A0) ;
   for (size_t t0=0; t0<turns.size(); ) {
      size_t t1 = t0 ;
      while (t1 < turns.size() && turns[t1].g == turns[t0].g)
         t1++ ;
      unsigned g = turns[t0].g ;
      int p = (int)(g ^ (g >> 1)) ;
      std::vector<int> sel ;
      for (int i=0; i<w; i++)
         if (p >> i & 1)
            sel.push_back(rows[i]) ;
      std::vector<std::array<int,3>> cols ;
      for (size_t t=t0; t<t1; t++)
         cols.push_back({turns[t].face, turns[t].dep,
                         turns[t].face == vf ? vq : oq}) ;
      walk.group(sel, cols) ;
      t0 = t1 ;
   }
   walk.finish() ;
   execTail(turn, st0, R, rows, fx, cstart) ;
}

void execHead(const TurnFn &turn, const Stage &st0, const Frame &R,
              const std::vector<int> &rows, int cstart) {
   std::vector<Tok> C = rel(st0.C, R) ;
   C.erase(C.begin(), C.begin() + cstart) ;
   word(turn, C, rows, false) ;
}

void execTail(const TurnFn &turn, const Stage &st0, const Frame &R,
              const std::vector<int> &rows, const StageFix &fx,
              int cstart) {
   std::vector<Tok> C = rel(st0.C, R) ;
   std::vector<Tok> pre = rel(st0.pre, R), post = rel(st0.post, R) ;
   Tok V = rel(st0.V, R) ;
   C.erase(C.begin(), C.begin() + cstart) ;
   int vf = V.f, vq = V.q, of = oppface[vf], oq = (4 - vq) % 4 ;
   word(turn, pre, {}, false) ;
   for (int r : rows) {
      turn(vf, r, vq) ;
      turn(of, r, oq) ;
   }
   word(turn, post, {}, false) ;
   for (int j=(int)C.size()-1; j>=0; j--) {
      auto it = fx.fixes.find(j + cstart) ;
      if (it != fx.fixes.end())
         for (auto &fq : it->second)
            turn(fq.first, 1, fq.second) ;
      word(turn, {C[j]}, rows, true) ;
   }
   for (auto &fq : fx.fix)
      turn(fq.first, 1, fq.second) ;
}

// ------------------------------------------------------------- measure

// Small labelled cube (n = 6): every centre orbit numbered 0..23.
struct Probe {
   xcube cb{6, 'U'} ;
   void reset() { cb = xcube(6, 'U') ; }
   void turn(int f, int k, int q) {
      cb.move(mv{k, (short)f, (short)q}) ;
   }
   // content at canonical i went to canonical P[i]
   P24 orbitPerm(int r, int c) const {
      xorbit x = cb.getorbit(r, c) ;
      P24 P ;
      for (int j=0; j<24; j++)
         P[x.a[j]] = (uchar)j ;
      return P ;
   }
   P24 outerPerm(int f, int q) {
      reset() ;
      turn(f, 1, q) ;
      return orbitPerm(2, 3) ;
   }
} ;

const std::vector<P24> &rotations() {
   static std::vector<P24> rots ;
   if (!rots.empty())
      return rots ;
   Probe pr ;
   std::vector<P24> gens ;
   for (char fc : std::string("RUF")) {
      pr.reset() ;
      int f = (int)(strchr(faceorder, fc) - faceorder) ;
      for (int k=1; k<=6; k++)
         pr.turn(f, k, 1) ;
      gens.push_back(pr.orbitPerm(2, 3)) ;
   }
   std::set<P24> seen ;
   std::vector<P24> fr = {pid24()} ;
   seen.insert(pid24()) ;
   while (!fr.empty()) {
      P24 p = fr.back() ;
      fr.pop_back() ;
      for (auto &g : gens) {
         P24 q ;
         for (int i=0; i<24; i++)
            q[i] = g[p[i]] ;
         if (seen.insert(q).second)
            fr.push_back(q) ;
      }
   }
   rots.assign(seen.begin(), seen.end()) ;
   if (rots.size() != 24)
      error("! rotation group has the wrong size") ;
   return rots ;
}

P24 rotationOf(const Frame &R) {
   for (auto &r : rotations()) {
      bool ok = true ;
      for (int f=0; f<6; f++)
         if (r[4*f] / 4 != R[f])
            ok = false ;
      if (ok)
         return r ;
   }
   error("! frame is not a rotation") ;
}

// Is P a rotation up to outer turns?  If so return the rotation and the
// outer turns (face, q) that make it exact.
static bool findFix(Probe &pr, const P24 &P, P24 &rp,
                    std::vector<std::pair<int,int>> &fix) {
   P24 Pi = pinv(P) ;
   for (auto &r : rotations()) {
      bool ok = true ;
      for (int j=0; j<24; j++)
         if (r[Pi[j]] / 4 != j / 4)
            ok = false ;
      if (!ok)
         continue ;
      fix.clear() ;
      bool all = true ;
      for (int fi=0; fi<6 && all; fi++) {
         bool found = false ;
         for (int q=0; q<4 && !found; q++) {
            P24 op = q ? pr.outerPerm(fi, q) : pid24() ;
            bool m = true ;
            for (int j=fi*4; j<fi*4+4; j++)
               if (op[j] != r[Pi[j]])
                  m = false ;
            if (m) {
               found = true ;
               if (q)
                  fix.push_back({fi, q}) ;
            }
         }
         if (!found)
            all = false ;
      }
      if (all) {
         rp = r ;
         return true ;
      }
   }
   return false ;
}

// Run a stage on the probe (row 2, column 3); mode 0 off, 1 near on,
// 2 far on.  Returns the perms of orbits (2,3) and (3,2).
static std::pair<P24,P24> runProbe(Probe &pr, const Stage &st,
      const Frame &R, const StageFix &fx, int cstart, int mode) {
   pr.reset() ;
   TurnFn t = [&](int f, int k, int q) { pr.turn(f, k, q) ; } ;
   execStage(t, st, R, {2}, {3}, {mode == 1}, {mode == 2}, 0, fx,
             cstart) ;
   return {pr.orbitPerm(2, 3), pr.orbitPerm(3, 2)} ;
}

StageData measureStage(const Stage &st, const Frame &R) {
   Probe pr ;
   StageData sd ;
   sd.R = R ;
   for (int j=(int)st.C.size()-1; j>=0; j--)
      if (st.C[j].d == 2) {
         auto d = runProbe(pr, st, R, sd.fx, j + 1, 0) ;
         P24 rp ;
         std::vector<std::pair<int,int>> fx ;
         if (!findFix(pr, d.first, rp, fx))
            error("! inner fix failed") ;
         sd.fx.fixes[j] = fx ;
      }
   auto d0 = runProbe(pr, st, R, sd.fx, 0, 0) ;
   if (!findFix(pr, d0.first, sd.rp, sd.fx.fix))
      error("! forced part is not a rotation") ;
   auto off = runProbe(pr, st, R, sd.fx, 0, 0) ;
   auto nn = runProbe(pr, st, R, sd.fx, 0, 1) ;
   auto ff = runProbe(pr, st, R, sd.fx, 0, 2) ;
   if (off.first != sd.rp || off.second != sd.rp)
      error("! forced part mismatch") ;
   for (int role=0; role<2; role++) {
      P24 pn = role ? nn.second : nn.first ;
      P24 pf = role ? ff.second : ff.first ;
      int acts = (pn != sd.rp) + (pf != sd.rp) ;
      if (acts != 1)
         error("! a role is acted on by both or neither side") ;
      sd.side[role] = pn != sd.rp ? 0 : 1 ;
      sd.on[role] = pn != sd.rp ? pn : pf ;
   }
   if (sd.side[0] == sd.side[1])
      error("! both roles use the same side") ;
   Frame fm ;
   for (int i=0; i<6; i++)
      fm[i] = sd.rp[i * 4] / 4 ;
   for (int f=0; f<6; f++)
      sd.after[f] = fm[R[f]] ;
   return sd ;
}

// ------------------------------------------------------- middle line

std::pair<P24,P24> measureMid(const Stage &st, const Frame &R,
                              const StageFix &fx) {
   P24 m[2] ;
   for (int b=0; b<2; b++) {
      xcube cb(7, 'U') ;
      TurnFn t = [&](int f, int k, int q) {
         cb.move(mv{k, (short)f, (short)q}) ;
      } ;
      execStage(t, st, R, {2}, {3}, {0}, {0}, 4, fx, 0, b) ;
      xorbit x = cb.getorbit(2, 4) ;
      for (int j=0; j<24; j++)
         m[b][x.a[j]] = (uchar)j ;
   }
   return {m[0], m[1]} ;
}

P24 midRotationOf(const Frame &R) {
   static std::vector<P24> rots ;
   if (rots.empty()) {
      std::vector<P24> gens ;
      for (char fc : std::string("RUF")) {
         xcube cb(7, 'U') ;
         int f = (int)(strchr(faceorder, fc) - faceorder) ;
         for (int k=1; k<=7; k++)
            cb.move(mv{k, (short)f, 1}) ;
         xorbit x = cb.getorbit(2, 4) ;
         P24 g ;
         for (int j=0; j<24; j++)
            g[x.a[j]] = (uchar)j ;
         gens.push_back(g) ;
      }
      std::set<P24> seen = {pid24()} ;
      std::vector<P24> fr = {pid24()} ;
      while (!fr.empty()) {
         P24 p = fr.back() ;
         fr.pop_back() ;
         for (auto &g : gens) {
            P24 q ;
            for (int i=0; i<24; i++)
               q[i] = g[p[i]] ;
            if (seen.insert(q).second)
               fr.push_back(q) ;
         }
      }
      rots.assign(seen.begin(), seen.end()) ;
      if (rots.size() != 24)
         error("! middle-line rotation group has the wrong size") ;
   }
   for (auto &r : rots) {
      bool ok = true ;
      for (int f=0; f<6; f++)
         if (r[4*f] / 4 != R[f])
            ok = false ;
      if (ok)
         return r ;
   }
   error("! frame is not a rotation") ;
}

#include "planner.h"

static const uint64_t UNPLANNED = ~0ULL ;

int Planner::midx(const int *c) const {
   int r = 0 ;
   for (int v=0; v<C; v++)
      r = r * 25 + c[v] ;
   return r ;
}

// Rank a class string of length K (classes 0..C-1, counts cnt0).
uint64_t Planner::rankC(const uchar *x) const {
   int c[8] ;
   for (int v=0; v<C; v++)
      c[v] = cnt0[v] ;
   uint64_t r = 0 ;
   for (int i=0; i<K; i++) {
      for (int v=0; v<x[i]; v++)
         if (c[v]) {
            c[v]-- ;
            r += MT[midx(c)] ;
            c[v]++ ;
         }
      c[x[i]]-- ;
   }
   return r ;
}

void Planner::unrankC(uint64_t r, uchar *x) const {
   int c[8] ;
   for (int v=0; v<C; v++)
      c[v] = cnt0[v] ;
   for (int i=0; i<K; i++)
      for (int v=0; v<C; v++) {
         if (!c[v])
            continue ;
         c[v]-- ;
         uint64_t m = MT[midx(c)] ;
         if (r < m) {
            x[i] = (uchar)v ;
            break ;
         }
         r -= m ;
         c[v]++ ;
      }
}

bool Planner::set(int s, uint64_t i) {
   if (get(s, i))
      return false ;
   W[s][i >> 6] |= 1ULL << (i & 63) ;
   return true ;
}

uint64_t Planner::encode(int s, const xorbit &x) const {
   uchar a[24] ;
   for (int j=0; j<K; j++) {
      int cl = colClass[x.a[actS[s][j]]] ;
      if (cl < 0)
         error("! inactive colour on an active position") ;
      a[j] = (uchar)cl ;
   }
   return rankC(a) ;
}

bool Planner::canReach(int s, const xorbit &x) const {
   return get(s, encode(s, x)) ;
}

void Planner::build(const std::vector<P24> &off, const std::vector<P24> &on,
                    const xorbit &target, const std::string &key_) {
   key = key_ ;
   L = (int)off.size() ;
   C = 0 ;
   for (char ch : key)
      if (ch != 'x')
         C = std::max(C, ch - '0' + 1) ;
   if (C < 2 || C > 4)
      error("! phase key needs 2 to 4 classes") ;
   colClass.assign(6, -1) ;
   for (int c=0; c<6; c++)
      if (key[c] != 'x')
         colClass[c] = key[c] - '0' ;
   // Active positions per stage: those of the target at the end, and
   // preimages going backwards (off and on must agree).
   actS.assign(L + 1, {}) ;
   posS.assign(L + 1, std::vector<int>(24, -1)) ;
   for (int i=0; i<24; i++)
      if (colClass[target.a[i]] >= 0)
         actS[L].push_back(i) ;
   for (int st=L-1; st>=0; st--) {
      std::vector<char> inA(24, 0) ;
      for (int i : actS[st + 1])
         inA[i] = 1 ;
      for (int i=0; i<24; i++) {
         bool a = inA[off[st][i]], b = inA[on[st][i]] ;
         if (a != b)
            error("! on and off menus disagree on active positions") ;
         if (a)
            actS[st].push_back(i) ;
      }
   }
   for (int st=0; st<=L; st++)
      for (size_t j=0; j<actS[st].size(); j++)
         posS[st][actS[st][j]] = (int)j ;
   K = (int)actS[0].size() ;
   cnt0.assign(C, 0) ;
   for (int i : actS[L])
      cnt0[colClass[target.a[i]]]++ ;
   int tot = 1 ;
   for (int v=0; v<C; v++)
      tot *= 25 ;
   MT.assign(tot, 0) ;
   for (int idx=0; idx<tot; idx++) {
      int c[8], x = idx ;
      for (int v=C-1; v>=0; v--) {
         c[v] = x % 25 ;
         x /= 25 ;
      }
      bool ok = true ;
      for (int v=0; v<C; v++)
         if (c[v] > cnt0[v])
            ok = false ;
      if (!ok)
         continue ;
      uint64_t r = 1 ;
      int sacc = 0 ;
      for (int v=0; v<C; v++)
         for (int i=1; i<=c[v]; i++) {
            sacc++ ;
            r = r * sacc / i ;
         }
      MT[idx] = r ;
   }
   N = MT[midx(cnt0.data())] ;
   // Compact perms between consecutive stages: new[pm[j]] = old[j].
   auto compact = [&](const P24 &P, int st) {
      std::vector<int> pm(K) ;
      for (int j=0; j<K; j++) {
         int q = posS[st + 1][P[actS[st][j]]] ;
         if (q < 0)
            error("! menu moves an active sticker to an inactive spot") ;
         pm[j] = q ;
      }
      return pm ;
   } ;
   uchar tg[24] ;
   for (int j=0; j<K; j++)
      tg[j] = (uchar)colClass[target.a[actS[L][j]]] ;
   W.assign(L + 1, std::vector<uint64_t>((N + 63) / 64, 0)) ;
   pOff.assign(L, {}) ;
   pOn.assign(L, {}) ;
   plan0.assign(N, UNPLANNED) ;
   std::vector<uint64_t> cur = {rankC(tg)} ;
   set(L, cur[0]) ;
   for (int s=L-1; s>=0; s--) {
      std::vector<int> po = compact(off[s], s), pn = compact(on[s], s) ;
      pOff[s] = po ;
      pOn[s] = pn ;
      std::vector<uint64_t> nxt ;
      uchar a[24], b[24] ;
      for (uint64_t m : cur) {
         unrankC(m, a) ;
         // preimage under off: old[j] = new[po[j]]
         for (int j=0; j<K; j++)
            b[j] = a[po[j]] ;
         uint64_t r = rankC(b) ;
         if (set(s, r))
            nxt.push_back(r) ;
         for (int j=0; j<K; j++)
            b[j] = a[pn[j]] ;
         r = rankC(b) ;
         if (set(s, r))
            nxt.push_back(r) ;
      }
      cur.swap(nxt) ;
   }
}

uint64_t Planner::greedyPlan(const xorbit &x) const {
   return greedyPlanRank(encode(0, x)) ;
}

uint64_t Planner::greedyPlanRank(uint64_t r) const {
   if (plan0[r] != UNPLANNED)
      return plan0[r] ;
   if (!get(0, r))
      error("! orbit has no plan") ;
   uchar a[24], b[24] ;
   unrankC(r, a) ;
   uint64_t bits = 0 ;
   for (int s=0; s<L; s++) {
      // forward: new[p[j]] = old[j]
      for (int j=0; j<K; j++)
         b[pOff[s][j]] = a[j] ;
      if (!get(s + 1, rankC(b))) {
         bits |= 1ULL << s ;
         for (int j=0; j<K; j++)
            b[pOn[s][j]] = a[j] ;
      }
      for (int j=0; j<K; j++)
         a[j] = b[j] ;
   }
   plan0[r] = bits ;
   return bits ;
}

std::vector<double> Planner::bitProbabilities() const {
   // Every class state at stage 0 is equally likely (colours within a
   // class are exchangeable), so P(stage s on) is the fraction of
   // states whose greedy plan has bit s set.  Exact counts.
   std::vector<uint64_t> cnt(L, 0) ;
   for (uint64_t r=0; r<N; r++) {
      if (!get(0, r))
         error("! a start state has no plan") ;
      uint64_t b = greedyPlanRank(r) ;
      for (int s=0; s<L; s++)
         cnt[s] += b >> s & 1 ;
   }
   std::vector<double> p(L) ;
   for (int s=0; s<L; s++)
      p[s] = (double)cnt[s] / (double)N ;
   return p ;
}

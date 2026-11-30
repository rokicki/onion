// refsolve: reference whole-cube solver using onion centre stages.
//
// Order of work:
//   1. wing parity  (one slice turn per odd wing orbit)
//   2. centres      (onion bands, then leftover orbits)
//   3. corners      (and odd n: middle edges), outer turns only
//   4. wings        (3-cycles, batched across depths)
// Every move is simulated on the full cube (slow, simple), and the
// result is checked facelet by facelet.  See README.md.
#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include "estimate.h"
#include "solve.h"
#ifdef REFSOLVE_CERT
#include "cert.h"
#include "certobl.h"
#endif
#ifdef REFSOLVE_GULLI
#include "gulli.h"
#endif

static void usage() {
   std::cout <<
   "refsolve: onion reference solver for the n x n x n cube.\n\n"
   "Usage:  refsolve [options] n\n\n"
   "Input (default: a random position):\n"
   "  -i        read scramble moves from stdin\n"
   "  -f        read a facelet string (URFDLB, n*n each) from stdin\n"
   "  -r len    scramble with len random moves (printed)\n"
   "  -seed k   random seed (default 1)\n"
   "  -M count  do count solves and report averages\n"
   "Output:\n"
   "  -o        write the solution (lines starting with a space)\n"
   "  -d        details: report every band\n"
   "  -S        statistics: raw and merged moves of every phase\n"
   "Method:\n"
   "  -c file   chain file; repeat for several (default: all nets/*.chain,\n"
   "            hg5.chain first); the DP picks a chain per band\n"
   "  -D2 d     greedy: use the second chain from d deep layers\n"
   "  -s        slow: apply every move to the whole cube (same moves as\n"
   "            the fast solver), then check the solution by replaying it\n"
   "            on a fresh copy of the scrambled cube\n"
   "  -g        greedy band layout (default: the DP)\n"
   "  -B p      band layout: dp (default), greedy, or both (estimates)\n"
   "  -Wmax w   widest band (default 30)\n"
   "  -L b      leftover beam width (default 4; 0: the old fixed plan)\n"
   "  -oldgroups  undo and redo the whole setup between row-pattern\n"
   "            groups (default: toggle the changed rows only)\n"
   "  -Lp b     leftover mirror-pair beam width (default 1; 0: none)\n"
   "  -Lm 0     odd n: middle line by 3-cycle leftovers, not the onion\n"
   "  -plain    onion only: no certified stages, no gullicube inner\n"
   "            solver, even in a CERT=1 / GULLI=1 build\n"
   "  -I dir    inner subcube by gullicube's centre solver, data (*.cls)\n"
   "            in dir (needs make GULLI=1, where it is on by default with\n"
   "            the fetched gullicube's data); -Ib w: its beam width (16;\n"
   "            at most ~1.5 min single-threaded on the largest core the\n"
   "            DP picks, ~83 depths); -time s: instead pick the width by\n"
   "            gullicube's time budget of s seconds (probes, calibration)\n"
   "  -Iq 0     average mode: no gullicube band squares (default: each\n"
   "            band's same-band orbits by gullicube as a (2w+2)-cube\n"
   "            when its expected cost is below the 3-cycle leftovers')\n"
   "  -Fe 0     average mode: never solve the edges first (default: when\n"
   "            the plan is one gullicube inner subcube, the edges go\n"
   "            first, centres free: gullicube's frame-free wings + 3x3)\n"
   "  -C dir    work harder on smaller cubes: certified x-centre, wing\n"
   "            and oblique pair (69 each, tentative; inner subcube) solvers from\n"
   "            this certificate directory (rokicki/obliques; -C get\n"
   "            fetches it with git); needs make CERT=1, where -C get\n"
   "            is the default.  The first run\n"
   "            builds about 1.9 GB of tables, cached in -Cc dir\n"
   "            (default ~/.cache/refsolve); -Co 0: no certified pairs\n"
   "  -G        group-aware planning (fewer distinct patterns)\n"
   "  -W w      fixed band width (default: automatic)\n"
   "  -cg x     band rule: setup cost per pattern group (default 7); the\n"
   "            greedy then picks the exact cheapest width near it\n"
   "  -cgw      greedy widths by the cg model alone (before 2026-11-29)\n"
   "  -K x      band rule: fixed cost per stage (default 24)\n"
   "Estimates (no solve):\n"
   "  -e        estimate the move count for size n\n"
   "  -P a b    estimate for sizes a, 2a, 4a, ... up to b\n"
   "  -V        report the band overhead model and cost-per-depth\n"
   "            curves (n gives the parity)\n"
   "  -w        plan and estimate for the worst case, not average\n"
   "Testing:\n"
   "  -T        self-test (sizes 2..n)\n" ;
   exit(0) ;
}

// Directory of the executable, for finding nets/.
static std::string exeDir(const char *argv0) {
   std::string a = argv0 ;
   size_t sl = a.find_last_of('/') ;
   return sl == std::string::npos ? "" : a.substr(0, sl + 1) ;
}

// Every nets/*.chain beside the executable (or in ./nets), sorted,
// with hg5.chain first.
static std::vector<std::string> allChains(const std::string &dir) {
   namespace fs = std::filesystem ;
   fs::path p = fs::path(dir.empty() ? "." : dir) / "nets" ;
   if (!fs::is_directory(p))
      p = "nets" ;
   std::vector<std::string> v ;
   if (fs::is_directory(p))
      for (auto &e : fs::directory_iterator(p))
         if (e.path().extension() == ".chain")
            v.push_back(e.path().string()) ;
   std::sort(v.begin(), v.end(), [](const std::string &a,
                                    const std::string &b) {
      bool ha = a.find("hg5.chain") != std::string::npos ;
      bool hb = b.find("hg5.chain") != std::string::npos ;
      return ha != hb ? ha : a < b ;
   }) ;
   if (v.empty())
      error("! no chain files found (use -c)") ;
   return v ;
}

static std::string readAll(std::istream &in) {
   std::stringstream ss ;
   ss << in.rdbuf() ;
   return ss.str() ;
}

int main(int argc, char *argv[]) {
   std::cout << "-" ;
   for (int i=0; i<argc; i++)
      std::cout << " " << argv[i] ;
   std::cout << std::endl ;
   std::vector<std::string> chainFiles ;
   OnionOptions opt ;
   ll seed = 1, randmoves = 0, solves = 1, pa = 0, pb = 0 ;
   bool readmoves = false, readfacelets = false, writemoves = false ;
   bool estimateOnly = false, selftest = false, modelrep = false ;
   bool exactWidths = true ;   // greedy widths by exact band costs (-cgw: model)
   bool phaseStats = false ;
   int leftBeam = 4, pairBeam = 1 ;
   std::string certDir, certCache, gulliDir ;
   bool certPairs = true ;
   bool squaresOn = true ;   // -Iq 0: no gullicube band squares
   bool freeEdgesOn = true ; // -Fe 0: never the edges first
   int gulliWidth = -1 ;   // -1: 16, or the time budget with -time
   double timeBudget = 0 ;
   bool plain = false ;     // -plain: onion only, even with CERT / GULLI
   ll n = 0 ;
   for (int i=1; i<argc; i++) {
      std::string a = argv[i] ;
      auto next = [&]() -> const char * {
         if (i + 1 >= argc)
            usage() ;
         return argv[++i] ;
      } ;
      if (a == "-i") readmoves = true ;
      else if (a == "-f") readfacelets = true ;
      else if (a == "-r") randmoves = atoll(next()) ;
      else if (a == "-seed") seed = atoll(next()) ;
      else if (a == "-M") solves = atoll(next()) ;
      else if (a == "-o") writemoves = true ;
      else if (a == "-d") opt.verbose = true ;
      else if (a == "-S") phaseStats = true ;
      else if (a == "-c") chainFiles.push_back(next()) ;
      else if (a == "-D2") opt.D2 = atoi(next()) ;
      else if (a == "-G") opt.groupplan = true ;
      else if (a == "-g") opt.planner = 0 ;
      else if (a == "-W") opt.bands.wfixed = atoi(next()) ;
      else if (a == "-cg") opt.bands.cg = atof(next()) ;
      else if (a == "-cgw") exactWidths = false ;
      else if (a == "-K") opt.bands.kk = atof(next()) ;
      else if (a == "-e") estimateOnly = true ;
      else if (a == "-P") { pa = (ll)atof(next()) ; pb = (ll)atof(next()) ; }
      else if (a == "-w") opt.bands.worst = true ;
      else if (a == "-T") selftest = true ;
      else if (a == "-s") opt.fast = false ;
      else if (a == "-B") {
         std::string b = next() ;
         opt.planner = b == "dp" ? 1 : b == "both" ? 2 : 0 ;
      } else if (a == "-Wmax")
         opt.bands.wmax = opt.dpWmax = atoi(next()) ;
      else if (a == "-V") modelrep = true ;
      else if (a == "-L") leftBeam = atoi(next()) ;
      else if (a == "-Lp") pairBeam = atoi(next()) ;
      else if (a == "-Lm") opt.midOnion = atoi(next()) != 0 ;
      else if (a == "-C") certDir = next() ;
      else if (a == "-Cc") certCache = next() ;
      else if (a == "-Co") certPairs = atoi(next()) != 0 ;
      else if (a == "-I") gulliDir = next() ;
      else if (a == "-Ib") gulliWidth = atoi(next()) ;
      else if (a == "-Iq") squaresOn = atoi(next()) != 0 ;
      else if (a == "-Fe") freeEdgesOn = atoi(next()) != 0 ;
      else if (a == "-time") timeBudget = atof(next()) ;
      else if (a == "-oldgroups") stageToggle = false ;
      else if (a == "-plain") plain = true ;
      else if (a[0] == '-') usage() ;
      else n = (ll)atof(a.c_str()) ;
   }
   // Chains (decompositions): those given with -c, or else every
   // nets/*.chain (hg5.chain first, as the primary).  More chains
   // give the DP more choice but take longer to set up.
   if (chainFiles.empty())
      chainFiles = allChains(exeDir(argv[0])) ;
   std::vector<std::unique_ptr<Chain>> owned ;
   for (auto &f : chainFiles) {
      owned.push_back(std::make_unique<Chain>(f)) ;
      opt.chains.push_back(owned.back().get()) ;
   }
   Chain &chain = *opt.chains[0] ;
   rng.seed((unsigned long long)seed) ;
   LeftoverSolver left ;
   left.beam = leftBeam ;
   left.pairBeam = pairBeam ;
   // CERT=1 / GULLI=1 builds use those solvers unless -plain
   if (plain) {
      certDir.clear() ;
      gulliDir.clear() ;
   } else {
#ifdef REFSOLVE_CERT
      if (certDir.empty())
         certDir = "get" ;
#endif
#ifdef REFSOLVE_GULLI
      if (gulliDir.empty()) {
#ifdef REFSOLVE_GULLIDATA
         gulliDir = REFSOLVE_GULLIDATA ;
#else
         gulliDir = exeDir(argv[0]) + "/ext/gullicube/data" ;
#endif
      }
#endif
   }
#ifdef REFSOLVE_GULLI
   GulliInner gulliInner, gulliSquare ;
   GulliEdges gulliEdges ;
   if (!gulliDir.empty()) {
      std::string err ;
      if (gulliWidth < 0)
         gulliWidth = timeBudget > 0 ? 0 : 16 ;
      if (!gulliInner.load(gulliDir, n & 1, gulliWidth, err))
         error(("! " + err).c_str()) ;
      gulliInner.budget = timeBudget ;
      const char *home = getenv("HOME") ;
      std::string cdir = std::string(home ? home : ".") + "/.cache/refsolve" ;
      std::filesystem::create_directories(cdir) ;
      gulliInner.costFile = cdir + "/inner-gulli" +
                            std::string((n & 1) ? "-odd" : "-even") + ".cost" ;
      opt.inner = &gulliInner ;
      std::cout << "inner subcube: " << gulliInner.name() << std::endl ;
      if (squaresOn && !opt.bands.worst) {
         // band squares: an odd cube only when the leftovers would do
         // the middle line; a fixed width (no time budget per band)
         // (the inner solver itself when it fits: one data load)
         bool sqOdd = (n & 1) && !opt.midOnion ;
         if (sqOdd == (bool)(n & 1) && gulliWidth > 0)
            opt.square = &gulliInner ;
         else {
            if (!gulliSquare.load(gulliDir, sqOdd,
                                  gulliWidth > 0 ? gulliWidth : 16, err))
               error(("! " + err).c_str()) ;
            gulliSquare.costFile = cdir + "/inner-gulli" +
                                   std::string(sqOdd ? "-odd" : "-even") +
                                   ".cost" ;
            opt.square = &gulliSquare ;
         }
         std::cout << "band squares: " << opt.square->name() << std::endl ;
      }
      if (freeEdgesOn && !opt.bands.worst) {
         opt.freeEdges = &gulliEdges ;
         std::cout << "edges first when one inner subcube does all the "
                      "centres: " << gulliEdges.name() << std::endl ;
      }
   }
#else
   if (!gulliDir.empty())
      error("! -I needs a build with make GULLI=1") ;
   (void)gulliWidth ;
   (void)squaresOn ;
   (void)freeEdgesOn ;
   (void)timeBudget ;
#endif
#ifdef REFSOLVE_CERT
   CertDiagonal certDiag, certMid(true) ;
   CertWing certWing ;
   CertOblique certObl ;
   if (!certDir.empty()) {
      if (certCache.empty()) {
         const char *home = getenv("HOME") ;
         certCache = std::string(home ? home : ".") + "/.cache/refsolve" ;
      }
      std::filesystem::create_directories(certCache) ;
      std::string err ;
      if (certDir == "get") {
         certDir = CertOblique::fetch(certCache + "/obliques", err) ;
         if (certDir.empty())
            error(("! " + err).c_str()) ;
      }
      if (!certDiag.load(certDir, certCache, err) ||
          !certWing.load(certDir, certCache, err))
         error(("! certificate: " + err).c_str()) ;
      left.external[2] = &certDiag ;
      if (n & 1) {
         if (!certMid.load(certDir, certCache, err))
            error(("! certificate: " + err).c_str()) ;
         left.external[3] = &certMid ;
         std::cout << "certified: " << certMid.name() << std::endl ;
      }
      opt.wingCert = &certWing ;
      std::cout << "certified: " << certDiag.name() << "; "
                << certWing.name() << std::endl ;
      if (certPairs) {
         if (!std::filesystem::exists(certDir + "/oblique/MANIFEST"))
            error("! no oblique certificate in the -C directory "
                  "(-C get fetches it; -Co 0: no certified pairs)") ;
         if (!certObl.load(certDir, certCache, err))
            error(("! certificate: " + err).c_str()) ;
         opt.innerWorst = &certObl ;
         if (!opt.inner)
            opt.inner = &certObl ;
         // (not a band-square solver: its pair lines keep the orbits
         // of shallower depths but not of deeper ones, which in a band
         // are the onion's solved hooks)
         std::cout << "certified: " << certObl.name() << std::endl ;
      }
   }
#else
   if (!certDir.empty())
      error("! -C needs a build with make CERT=1") ;
   (void)certPairs ;
#endif
   {
      // which solver handles each kind of orbit the onion phases leave
      bool worst = opt.bands.worst ;
      InnerSolver *is = innerFor(opt, worst) ;
      auto ext = [&](int t) {
         return left.external[t] ? left.external[t]->name()
                                 : "3-cycle beam (L " +
                                      std::to_string(left.beam) + ")" ;
      } ;
      std::cout << (worst ? "worst-case" : "average") << " solvers: inner "
                << (is ? is->name() : "3-cycle leftovers")
                << (is && is->obliquesOnly() ? " + leftover x-centres" : "")
                << "; band squares "
                << (opt.square && !worst ? opt.square->name()
                                         : "3-cycle leftovers")
                << "; x-centres " << ext(2) ;
      if (n & 1)
         std::cout << "; middle line "
                   << (opt.midOnion ? "onion" : ext(3)) ;
      std::cout << "; wings 3-cycles"
                << (opt.wingCert ? " + certified lines" : "") << std::endl ;
   }
   {
      size_t sl = chainFiles[0].find_last_of('/') ;
      left.cacheFile = (sl == std::string::npos ? std::string()
                        : chainFiles[0].substr(0, sl + 1))
                       + "leftover.cost" ;
   }
   if (exactWidths)
      installExactWidths(opt, left) ;
   if (modelrep) {
      modelReport(chain, n & 1, opt.bands.worst, left, std::cout) ;
      return 0 ;
   }
   if (pa > 0) {
      for (ll sz=pa; sz<=pb; sz*=2)
         printEstimate(sz, chain, left, opt, std::cout) ;
      return 0 ;
   }
   if (n < 2)
      usage() ;
   if (estimateOnly) {
      printEstimate(n, chain, left, opt, std::cout) ;
      return 0 ;
   }
   if (n > 100000)
      error("! too big to solve; use -e to estimate") ;
   if (selftest)
      return selfTest(chain, left, opt, (int)n) ;
   if (opt.planner == 1) {
      opt.layout = dpBands(n, opt.chains, left, opt).layout ;
      // band widths, innermost first, with the scheme in brackets
      // where it changes; the innermost band has no onion part (the
      // inner solver or the leftovers)
      std::cout << "dp layout:" ;
      std::string last ;
      for (size_t i=0; i<opt.layout.size(); i++) {
         auto &b = opt.layout[i] ;
         std::string s ;
         if (i == 0)
            s = opt.inner ? "inner" : "leftovers" ;
         else {
            s = opt.chains[b.chain]->name ;
            size_t p = s.find_last_of('/') ;
            if (p != std::string::npos)
               s = s.substr(p + 1) ;
            if (s.size() > 6 && s.substr(s.size() - 6) == ".chain")
               s.resize(s.size() - 6) ;
         }
         if (s != last)
            std::cout << " [" << s << "]" ;
         last = s ;
         std::cout << " " << b.hi - b.lo + 1 ;
      }
      std::cout << std::endl ;
   }
   double totMerged = 0, totRaw = 0 ;
   for (ll it=0; it<solves; it++) {
      duration() ;
#ifdef REFSOLVE_GULLI
      gulliInner.startClock(it == 0) ;
#endif
      xcube cube((int)n, 'R') ;
      if (readmoves || readfacelets || randmoves) {
         cube = xcube((int)n, 'C') ;
         if (readfacelets)
            cube.fromfacelets(readAll(std::cin)) ;
         else {
            std::vector<mv> sc ;
            if (readmoves)
               sc = parse_moves(readAll(std::cin)) ;
            else {
               int last = -1 ;
               std::cout << "SCRAMBLE:" ;
               for (ll j=0; j<randmoves; j++) {
                  mv m ;
                  do {
                     m.face = (short)(rng() % 6) ;
                  } while (m.face == last) ;
                  last = m.face ;
                  m.dep = (int)(1 + rng() % ((n + 1) / 2)) ;
                  m.twist = (short)(1 + rng() % 3) ;
                  sc.push_back(m) ;
                  std::cout << " " << movestr(m) ;
               }
               std::cout << std::endl ;
            }
            for (auto &m : sc)
               cube.move(m) ;
         }
      }
      // -s: keep the scrambled cube and every move, to replay at the end
      xcube start = opt.fast ? xcube(2, 'C') : cube ;
      std::vector<mv> sol ;
      MoveSink sink((int)n, &cube, writemoves ? &std::cout : nullptr) ;
      if (!opt.fast)
         sink.record = &sol ;
      OnionStats ost ;
      solveCube(cube, sink, chain, left, opt, ost) ;
      std::string check = "solved (centres by construction; -s checks)" ;
      if (!opt.fast) {
         // the solver's own cube (every cubie moved) must be solved, and
         // so must a fresh copy of the start with the moves replayed
         for (auto &m : sol)
            start.move(m) ;
         if (!cube.solved() || !start.solved())
            error("! -s: the solution does not solve the cube") ;
         check = "SOLVED (checked: " + std::to_string(sol.size()) +
                 " moves replayed)" ;
      }
      double t = duration() ;
      totMerged += (double)sink.merged() ;
      totRaw += (double)sink.raw() ;
      std::cout << "N " << n << " moves " << sink.merged()
                << " (raw " << sink.raw() << ")" ;
      for (auto &p : sink.stats())
         std::cout << ", " << p.name << " " << p.merged ;
      std::cout << std::endl ;
      std::cout << "  time" ;
      {
         const char *sep = " " ;
         for (auto &p : sink.stats()) {
            char b[32] ;
            snprintf(b, sizeof b, "%.1fs", p.secs) ;
            std::cout << sep << p.name << " " << b ;
            sep = ", " ;
         }
      }
      std::cout << std::endl ;
      std::cout << "  bands " << ost.bands << " (" << ost.squares
                << " squares by gullicube" << (ost.freeEdges ? "; edges first, frame free" : "")
                << "), hook orbits "
                << ost.hookOrbits << ", leftover orbits "
                << ost.leftoverOrbits << " (" << ost.leftoverCycles
                << " 3-cycles), chain " << chain.name << " L="
                << chain.totalStages() << ", " << t << "s, " << check
                << std::endl ;
      if (phaseStats)
         for (auto &p : sink.stats())
            std::cout << "  phase " << p.name << ": raw " << p.raw
                      << ", merged " << p.merged << std::endl ;
   }
   if (solves > 1)
      std::cout << "average moves " << totMerged / solves << " (raw "
                << totRaw / solves << ") over " << solves << " solves"
                << std::endl ;
   return 0 ;
}

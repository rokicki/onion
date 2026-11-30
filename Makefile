# refsolve: onion reference solver.  Plain C++17, no dependencies.
#   make                 refsolve
#   make CERT=1          + certified x-centre, wing and oblique-pair stages
#                          (data fetched at run time: refsolve -C get)
#   make GULLI=1         + gullicube's centre solver for the inner subcube
#                          and (average mode) the bands' same-band squares
#                          (gullicube is fetched into ext/gullicube, pinned)
#   make tools           helpers (see README.md)
#   make CERT=1 GULLI=1 tools/lcmeasure   average moves per orbit by solver
CXX ?= c++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra
SRCS = main.cpp util.cpp moves.cpp xcube.cpp sink.cpp stage.cpp \
       planner.cpp chain.cpp bands.cpp cycles.cpp leftover.cpp \
       wings.cpp corners.cpp onion.cpp estimate.cpp \
       solve.cpp stickercube.cpp fastcentres.cpp bandmath.cpp
LIBSRCS = $(filter-out main.cpp,$(SRCS))
ifeq ($(CERT),1)
SRCS += cert.cpp certobl.cpp
CXXFLAGS += -DREFSOLVE_CERT
endif
# gullicube (https://github.com/rokicki/gullicube), the commit tested
GULLIREPO ?= https://github.com/rokicki/gullicube.git
GULLICOMMIT ?= 4a2b6cdfa6f181841e653833f32911fcafaed987
GULLIDIR ?= ext/gullicube
GULLISRC ?= $(GULLIDIR)/src
ifeq ($(GULLI),1)
SRCS += gulli.cpp
CXXFLAGS += -DREFSOLVE_GULLI -DREFSOLVE_GULLIDATA='"$(abspath $(GULLIDIR))/data"'
LDLIBS += -lpthread
endif
OBJS = $(SRCS:.cpp=.o)

refsolve: $(OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $(OBJS) $(LDLIBS)

# The default checkout (ext/gullicube) follows GULLICOMMIT: a stamp per
# commit, so a new pin fetches it and rebuilds gulli.o.  A GULLIDIR or
# GULLISRC of your own is used as it is.
ifeq ($(GULLIDIR)/src,$(GULLISRC))
ifeq ($(GULLIDIR),ext/gullicube)
GULLISTAMP = $(GULLIDIR)/.refsolve-$(GULLICOMMIT)
$(GULLISTAMP):
	mkdir -p $(GULLIDIR)
	cd $(GULLIDIR) && (test -d .git || git init -q) && git fetch -q --depth 1 $(GULLIREPO) $(GULLICOMMIT) && git checkout -q -f FETCH_HEAD
	rm -f $(GULLIDIR)/.refsolve-* ; touch $@
endif
endif

gulli.o: gulli.cpp gulli.h inner.h moves.h $(GULLISTAMP)
	$(CXX) -std=c++20 -O3 -w -DREFSOLVE_GULLI -I$(GULLISRC) \
	   -I$(GULLISRC)/brob -I$(GULLISRC)/full -c gulli.cpp

%.o: %.cpp *.h
	$(CXX) $(CXXFLAGS) -c $<

tools: tools/bandcheck tools/stagedump tools/allpat tools/gaincmp
tools/fecost: tools/fecost.cpp $(filter-out main.o,$(OBJS))
	$(CXX) $(CXXFLAGS) -o $@ $< $(filter-out main.o,$(OBJS)) $(LDLIBS)
tools/lcmeasure: tools/lcmeasure.cpp $(filter-out main.o,$(OBJS))
	$(CXX) $(CXXFLAGS) -o $@ $< $(filter-out main.o,$(OBJS)) $(LDLIBS)
tools/%: tools/%.cpp $(LIBSRCS:.cpp=.o)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LIBSRCS:.cpp=.o)

clean:
	rm -f *.o refsolve tools/bandcheck tools/stagedump tools/allpat tools/gaincmp tools/lcmeasure tools/fecost

.PHONY: tools clean

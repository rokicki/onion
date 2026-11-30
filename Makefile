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
GULLICOMMIT ?= 48bd54b36a95888639f63df63a24d8639b84cd23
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

$(GULLISRC):
	mkdir -p $(GULLIDIR)
	cd $(GULLIDIR) && git init -q && git fetch -q --depth 1 $(GULLIREPO) $(GULLICOMMIT) && git checkout -q FETCH_HEAD

gulli.o: gulli.cpp gulli.h inner.h | $(GULLISRC)
	$(CXX) -std=c++20 -O3 -w -DREFSOLVE_GULLI -I$(GULLISRC) \
	   -I$(GULLISRC)/brob -I$(GULLISRC)/full -c gulli.cpp

%.o: %.cpp *.h
	$(CXX) $(CXXFLAGS) -c $<

tools: tools/bandcheck tools/stagedump tools/allpat tools/gaincmp
tools/lcmeasure: tools/lcmeasure.cpp $(filter-out main.o,$(OBJS))
	$(CXX) $(CXXFLAGS) -o $@ $< $(filter-out main.o,$(OBJS)) $(LDLIBS)
tools/%: tools/%.cpp $(LIBSRCS:.cpp=.o)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LIBSRCS:.cpp=.o)

clean:
	rm -f *.o refsolve tools/bandcheck tools/stagedump tools/allpat tools/gaincmp tools/lcmeasure

.PHONY: tools clean

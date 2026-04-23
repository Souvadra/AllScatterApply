CXX ?= CC
SRUN ?= SRUN

# Compile-time configuration
CCTHRESH    ?= 50
CLEAN_DEFS = -DCCTHRESH=$(CCTHRESH) -DOUTPUT=1 -DREMOVESMALL=1

CXXFLAGS = -std=c++17 -O3 -march=native -DNDEBUG
CLEAN_CXXFLAGS = -std=c++17 -O3 -march=native -DNDEBUG $(CLEAN_DEFS)
LIBS = -lmpi


ROOT    = ..
MXX     = -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
GRAPHIO = -I$(ROOT)/auxGraphIO

INCLUDE = $(MXX) $(GRAPHIO) $(ASAP) -I.

GRAPHIO_SRC = $(ROOT)/auxGraphIO/distgraph.cpp $(ROOT)/auxGraphIO/distreader.cpp

.PHONY: all clean
all: cleansmalls

cleansmalls: cleansmalls.cpp $(GRAPHIO_SRC)
	$(CXX) $(CLEAN_CXXFLAGS) $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f cleansmalls *.o
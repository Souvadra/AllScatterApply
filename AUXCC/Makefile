CXX ?= CC
SRUN ?= SRUN


CXXFLAGS = -std=c++17 -O3 -march=native -DNDEBUG
LIBS = -lmpi


ROOT    = ..
MXX     = -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
GRAPHIO = -I$(ROOT)/auxGraphIO

INCLUDE = $(MXX) $(GRAPHIO) $(ASAP) -I.

GRAPHIO_SRC = $(ROOT)/auxGraphIO/distgraph.cpp $(ROOT)/auxGraphIO/distreader.cpp

.PHONY: all clean
all: auxcc

auxcc: auxcc.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f auxcc *.o
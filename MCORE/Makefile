CXX ?= CC
CXXFLAGS = -std=c++17 -O3 -march=native -DNDEBUG

ROOT    = ..
MXX     = -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
GRAPHIO = -I$(ROOT)/graphIO
ASAP    = -I$(ROOT)/ASAP

INCLUDE = $(MXX) $(GRAPHIO) $(ASAP) -I.

LIBS = -lm -lmpi

GRAPHIO_SRC = $(ROOT)/graphIO/distgraph.cpp $(ROOT)/graphIO/distreader.cpp

.PHONY: all clean
all: mcore

mcore: mcore.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f mcore *.o

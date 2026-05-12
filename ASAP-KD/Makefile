include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.pre.mak
include $(HCLIB_ROOT)/include/hclib.mak
include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.post.mak

CXX ?= CC
BALE_FLAGS ?= -DUSE_SHMEM=1

# Compile-time configuration
APPBUFLEN    ?= 100000
PKTBUFLEN    ?= 32
CROSSOVER    ?= 40
BITWIDTH     ?= 32

KD_DEFS = -DAPPBUFLEN=$(APPBUFLEN) -DPKTBUFLEN=$(PKTBUFLEN) -DCROSSOVER=$(CROSSOVER) -DBITWIDTH=$(BITWIDTH)

CXXFLAGS = -std=c++17 -O3 -march=native $(BALE_FLAGS) $(HCLIB_CFLAGS) $(KD_DEFS) -DNDEBUG
LIBS = $(HCLIB_LDFLAGS) $(HCLIB_LDLIBS) -lspmat -lconvey -lexstack -llibgetput -lhclib_bale_actor -lm -lmpi -lsma

ROOT    = ..
MXX     = -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
GRAPHIO = -I$(ROOT)/graphIO
ASAP    = -I$(ROOT)/ASAP

INCLUDE = $(MXX) $(GRAPHIO) $(ASAP) -I.

GRAPHIO_SRC = $(ROOT)/graphIO/distgraph.cpp $(ROOT)/graphIO/distreader.cpp

.PHONY: all clean

all: kcore_both kcore_pkt kcore_none

kcore_both: kcore.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=2 $(INCLUDE) $^ -o $@ $(LIBS)

kcore_pkt: kcore.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=1 $(INCLUDE) $^ -o $@ $(LIBS)

kcore_none: kcore.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=0 $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f kcore_both kcore_pkt kcore_none *.o
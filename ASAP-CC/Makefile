include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.pre.mak
include $(HCLIB_ROOT)/include/hclib.mak
include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.post.mak

CXX        ?= CC
BALE_FLAGS ?= -DUSE_SHMEM=1

# compile time configuration
APPBUFLEN  ?= 100000
PKTBUFLEN  ?= 32
BITWIDTH   ?= 32

BASE_DEFS  = -DAPPBUFLEN=$(APPBUFLEN) -DPKTBUFLEN=$(PKTBUFLEN) -DBITWIDTH=$(BITWIDTH)

CXXFLAGS   = -std=c++17 -O3 -march=native $(BALE_FLAGS) $(HCLIB_CFLAGS) $(BASE_DEFS) -DNDEBUG
LIBS       = $(HCLIB_LDFLAGS) $(HCLIB_LDLIBS) \
             -lspmat -lconvey -lexstack -llibgetput -lhclib_bale_actor -lm -lmpi -lsma

ROOT       = ..
MXX        = -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
GRAPHIO    = -I$(ROOT)/graphIO
ASAP       = -I$(ROOT)/ASAP

INCLUDE    = $(MXX) $(GRAPHIO) $(ASAP) -I.

GRAPHIO_SRC = $(ROOT)/graphIO/distgraph.cpp $(ROOT)/graphIO/distreader.cpp

.PHONY: all clean

all: cc_both cc_pkt cc_none

# application buffer + packet buffer
cc_both: cc.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=2 $(INCLUDE) $^ -o $@ $(LIBS)

# packet buffer only
cc_pkt: cc.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=1 $(INCLUDE) $^ -o $@ $(LIBS)

# no buffer
cc_none: cc.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=0 $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f cc_both cc_pkt cc_none *.o
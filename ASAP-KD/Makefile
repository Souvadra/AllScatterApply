include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.pre.mak
include $(HCLIB_ROOT)/include/hclib.mak
include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.post.mak

CXX ?= CC
BALE_FLAGS ?= -DUSE_SHMEM=1
CXXFLAGS = -std=c++17 -O3 -march=native $(BALE_FLAGS) $(HCLIB_CFLAGS) -DNDEBUG
LIBS = $(HCLIB_LDFLAGS) $(HCLIB_LDLIBS) -lspmat -lconvey -lexstack -llibgetput -lhclib_bale_actor -lm -lmpi -lsma

ROOT    = ..
MXX     = -I$(ROOT)/lib/mxx/include -I$(ROOT)/lib/mxx/ext
GRAPHIO = -I$(ROOT)/graphIO
ASAP    = -I$(ROOT)/ASAP

INCLUDE = $(MXX) $(GRAPHIO) $(ASAP) -I.

GRAPHIO_SRC = $(ROOT)/graphIO/distgraph.cpp $(ROOT)/graphIO/distreader.cpp

.PHONY: all clean
all: kcore

kcore: kcore.cpp $(GRAPHIO_SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f kcore *.o
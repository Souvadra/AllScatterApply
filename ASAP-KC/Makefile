include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.pre.mak
include $(HCLIB_ROOT)/include/hclib.mak
include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.post.mak

CXX ?= CC
BALE_FLAGS ?= -DUSE_SHMEM=1

# Compile-time configuration
KMERLEN        ?= 31
PKTBUFLEN      ?= 32
APPBUFLEN      ?= 100000

KMER_DEFS = -DKMERLEN=$(KMERLEN) -DPKTBUFLEN=$(PKTBUFLEN) -DAPPBUFLEN=$(APPBUFLEN)

CXXFLAGS = -std=c++17 -O3 -march=native $(BALE_FLAGS) $(HCLIB_CFLAGS) $(KMER_DEFS) -DNDEBUG
LIBS = $(HCLIB_LDFLAGS) $(HCLIB_LDLIBS) -lspmat -lconvey -lexstack -llibgetput -lhclib_bale_actor -lm -lmpi -lsma

ROOT = ..
ASAP = -I$(ROOT)/ASAP
KMER = -I. -I./utils -I./utils/fqreader

INCLUDE = $(ASAP) $(KMER)

KMER_SRC = kmercount.cpp kcounter_funcs.cpp asapkmer.cpp utils/kccommon.cpp utils/fqreader/fqreader.cpp

.PHONY: all clean

all: kmercount_both kmercount_pkt kmercount_none

# application buffer + packet buffer
kmercount_both: $(KMER_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=2 $(INCLUDE) $^ -o $@ $(LIBS)

# packet buffer only
kmercount_pkt: $(KMER_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=1 $(INCLUDE) $^ -o $@ $(LIBS)

# direct actor put (no buffering)
kmercount_none: $(KMER_SRC)
	$(CXX) $(CXXFLAGS) -DBUFFER_MODE=0 $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f kmercount_both kmercount_pkt kmercount_none *.o
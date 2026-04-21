include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.pre.mak
include $(HCLIB_ROOT)/include/hclib.mak
include $(HCLIB_ROOT)/../modules/bale_actor/inc/hclib_bale_actor.post.mak

CXX ?= CC
BALE_FLAGS ?= -DUSE_SHMEM=1
CXXFLAGS = -std=c++17 -O3 -march=native $(BALE_FLAGS) $(HCLIB_CFLAGS) -DNDEBUG
LIBS = $(HCLIB_LDFLAGS) $(HCLIB_LDLIBS) -lspmat -lconvey -lexstack -llibgetput -lhclib_bale_actor -lm -lmpi -lsma

ROOT = ..
ASAP = -I$(ROOT)/ASAP
KMER = -I. -I./utils -I./utils/fqreader

INCLUDE = $(ASAP) $(KMER)

KMER_SRC = kmercount.cpp kcounter_funcs.cpp asapkmer.cpp utils/kccommon.cpp utils/fqreader/fqreader.cpp

.PHONY: all clean
all: kmercount

kmercount: $(KMER_SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDE) $^ -o $@ $(LIBS)

clean:
	rm -f kmercount *.o
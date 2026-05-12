#ifndef ASAPkcore_H
#define ASAPkcore_H
#include <mpi.h> 
#include <vector>
#include <fstream>
#include "distgraph.h"
#include <algorithm>
#include <cassert>

#include "common.h"
#include "ska_sort.h"
#include "ASAP.h"

#ifndef CROSSOVER
#define CROSSOVER 40
#endif

#ifndef APPBUFLEN
#define APPBUFLEN 100000
#endif

#ifndef PKTBUFLEN
#define PKTBUFLEN 32
#endif

/*
  2: application buffer + packet buffer
  1: packet buffer only
  0: no buffer
*/

#ifndef BUFFER_MODE
#define BUFFER_MODE 2
#endif


template <typename uintV>
struct KCOREPacket {
  uintV key;    // destination vertex
  uintV core;
  uintV srcvtx;
};

template <typename uintV>
class tinyhist {
public:
  uintV kcoremax;
  uintV core;
  std::vector<uintV> count;

  tinyhist(uintV kcoremax) {
    this->kcoremax = kcoremax;
  }

  void init(uintV core_est) {
    this->core = std::min(core_est, static_cast<uintV>(kcoremax));
    count.resize(core_est, core_est); /* this is important */
  }

  void initmidway(uintV core_est, std::vector<uintV> &currvec) {
    this->core = std::min(core_est, static_cast<uintV>(kcoremax));
    count.resize(core_est);
    std::copy(currvec.begin(), currvec.end(), count.begin());
  }

  void update(uintV prv, uintV cur) {
    uintV sidx = std::min(cur, core);
    uintV eidx = std::min(prv, core);
    
    for (size_t i = sidx; i < eidx; i++) count[i]--;
  }

  uintV get_core() {
    uintV ans = core;
    while ((ans > 1) && (count[ans-1] < ans)) {
      ans--;
    }
    core = ans;
    count.resize(core);
    return core;
  }
};

/*************************  MAIN CLASS  *****************************/
template <typename uintV>
class ASAPkcore {
  static constexpr uintV uintVmax = std::numeric_limits<uintV>::max();

  struct KCOREDATA1 {
    std::vector<uintV>*     pnodes;
    std::vector<uintV>*     pedges;
    std::vector<size_t>*    poffsets;
    std::vector<uintV>*     pest;
    // std::vector<uintV>*     pcore;
  };

  struct KCOREDATA2 {
    std::vector<uintV>*             pnodes;
    std::vector<uintV>*             pedges;
    std::vector<size_t>*            poffsets;
    std::vector<uintV>*             pest;
    // std::vector<uintV>*             pcore;
    std::vector<tinyhist<uintV>>*   phistv;
  };

  struct KCOREPolicy1 {
    static int owner_pe(uintV key) {
      const uint64_t seed = GLOBALSEED;
      return MurmurHash64A(key, seed) % TOTAL_PE;
    }
    static void UponRecv(KCOREDATA1* dt, KCOREPacket<uintV> pkt) {
      std::vector<uintV>*     pnodes    = dt->pnodes;
      std::vector<uintV>*     pedges    = dt->pedges;
      std::vector<size_t>*    poffsets  = dt->poffsets;
      std::vector<uintV>*     pest      = dt->pest;

      auto dstit = std::lower_bound(pnodes->begin(), pnodes->end(), pkt.key);
      size_t dstidx = std::distance(pnodes->begin(), dstit);

      size_t sidx = (*poffsets)[dstidx];
      size_t eidx = (*poffsets)[dstidx+1];

      auto srcit = std::lower_bound(pedges->begin() + sidx, pedges->begin() + eidx, pkt.srcvtx);
      size_t srcidx = std::distance(pedges->begin(), srcit);
      
      (*pest)[srcidx] = pkt.core;
    }
  };

  struct KCOREPolicy2 {
    static int owner_pe(uintV key) {
      const uint64_t seed = GLOBALSEED;
      return MurmurHash64A(key, seed) % TOTAL_PE;
    }
    static void UponRecv(KCOREDATA2* dt, KCOREPacket<uintV> pkt) {
      std::vector<uintV>*             pnodes    = dt->pnodes;
      std::vector<uintV>*             pedges    = dt->pedges;
      std::vector<size_t>*            poffsets  = dt->poffsets;
      std::vector<uintV>*             pest      = dt->pest;
      std::vector<tinyhist<uintV>>*   phistv    = dt->phistv;

      auto dstit = std::lower_bound(pnodes->begin(), pnodes->end(), pkt.key);
      size_t dstidx = std::distance(pnodes->begin(), dstit);

      size_t sidx = (*poffsets)[dstidx];
      size_t eidx = (*poffsets)[dstidx+1];

      auto srcit = std::lower_bound(pedges->begin() + sidx, pedges->begin() + eidx, pkt.srcvtx);
      size_t srcidx = std::distance(pedges->begin(), srcit);

      /* get the prv core estimation given by src vtx */
      uintV prvcore = (*pest)[srcidx];
      uintV curcore = pkt.core;
      
      (*pest)[srcidx] = curcore;
      (*phistv)[dstidx].update(prvcore, curcore);
    }
  };

private: 
  Graph<uintV, std::pair<uintV, uintV>>& G;

public:
  std::vector<uintV> kest;
  std::vector<uintV> core;
  uintV k;

  /* Pointers to call from inside lambda objects */
  std::vector<uintV>* pnodes;
  std::vector<uintV>* pedges;
  std::vector<size_t>* poffsets;
  std::vector<uintV>* pest;
  std::vector<uintV>* pcore;

  ASAPkcore(Graph<uintV>& G, uintV k_): G(G), k(k_){
    kest.resize(G.edges.size());
    core.resize(G.n);

    /* Get pointers to everything coz Actors don't like reference */
    pnodes = &G.nodes;
    pedges = &G.edges;
    poffsets = &G.offsets;
    pest = &kest;
    pcore = &core;
  }

  uintV computeindex(size_t nodeIdx) {
    size_t sidx = (*poffsets)[nodeIdx];
    size_t eidx = (*poffsets)[nodeIdx +1];

    uintV kproxy = std::min(k,(*pcore)[nodeIdx]);
    
    std::vector<uintV> count(kproxy, 0);

    for (size_t i = sidx; i < eidx; i++) {
      uintV j = std::min(kproxy, pest->at(i));
      count[j-1]++;
    }
    for (size_t i = kproxy-1; i > 0; i--) count[i-1] += count[i];

    size_t ans = kproxy;
    while ((ans > 1) && (count[ans-1] < ans)) {
      ans--;
    }
    return ans;
  }

  std::vector<uintV> computeindex_vector(size_t nodeIdx) {
    size_t sidx = (*poffsets)[nodeIdx];
    size_t eidx = (*poffsets)[nodeIdx +1];

    uintV kproxy = std::min(k,(*pcore)[nodeIdx]);
    
    std::vector<uintV> count(kproxy, 0);

    for (size_t i = sidx; i < eidx; i++) {
      uintV j = std::min(kproxy, pest->at(i));
      count[j-1]++;
    }
    for (size_t i = kproxy-1; i > 0; i--) count[i-1] += count[i];

    return count;
  }

  void tinyhistvec_once(std::vector<tinyhist<uintV>>* phistv, std::vector<uint8_t>* pcorechanged) {
    using ASAPType = ASAP<KCOREPacket<uintV>, uintV, KCOREDATA2, KCOREPolicy2, PKTBUFLEN, APPBUFLEN>;

    KCOREDATA2* dt = new KCOREDATA2{pnodes, pedges, poffsets, pest, phistv};
    ASAPType* commobj = new ASAPType(dt);

    hclib::finish([=]() {

      commobj->selectr->start();

#if BUFFER_MODE == 2
      size_t pkts_in_buffer = 0;
#endif

      for (size_t i = 0; i < pnodes->size(); i++) {
        uintV src = (*pnodes)[i];
        if ((*pcorechanged)[i] != 1) continue;
        for (size_t j = (*poffsets)[i]; j < (*poffsets)[i+1]; j++) {
          if ((*pcore)[i] >= (*pest)[j]) continue;
          uintV dst = (*pedges)[j];
          KCOREPacket<uintV> pkt{dst, (*pcore)[i], src};

#if BUFFER_MODE == 2
          (*commobj->appbuf)[pkts_in_buffer++] = pkt;
          if (__builtin_expect(pkts_in_buffer == APPBUFLEN, 0)) {
            commobj->EmptyAppBuffer(pkts_in_buffer);
          }

#elif BUFFER_MODE == 1
          commobj->Add2PktBuffer(pkt);

#else
          {
            int owner = KCOREPolicy2::owner_pe(pkt.key);
            typename ASAPType::msgpkt direct_pkt;
            direct_pkt.keys[0] = pkt;
            direct_pkt.size    = 1;
            commobj->selectr->send(PUT, direct_pkt, owner);
          }
#endif
        }
      }

#if BUFFER_MODE == 2
      /* Flush any remaining entries in the application buffer */
      commobj->EmptyAppBuffer(pkts_in_buffer);
#endif
      /* Flush any remaining entries in the packet buffer and signal done */
      commobj->EmptyPkt();
    });

    delete commobj;
  }

  void normalvec_once(std::vector<uint8_t>* pcorechanged) {
    using ASAPType = ASAP<KCOREPacket<uintV>, uintV, KCOREDATA1, KCOREPolicy1, PKTBUFLEN, APPBUFLEN>;

    KCOREDATA1* dt = new KCOREDATA1{pnodes, pedges, poffsets, pest};
    ASAPType* commobj = new ASAPType(dt);

    hclib::finish([=]() {

      commobj->selectr->start();

#if BUFFER_MODE == 2
      size_t pkts_in_buffer = 0;
#endif

      for (size_t i = 0; i < pnodes->size(); i++) {
        uintV src = (*pnodes)[i];
        if ((*pcorechanged)[i] != 1) continue;
        for (size_t j = (*poffsets)[i]; j < (*poffsets)[i+1]; j++) {
          if ((*pcore)[i] >= (*pest)[j]) continue;
          uintV dst = (*pedges)[j];
          KCOREPacket<uintV> pkt{dst, (*pcore)[i], src};

#if BUFFER_MODE == 2
          (*commobj->appbuf)[pkts_in_buffer++] = pkt;
          if (__builtin_expect(pkts_in_buffer == APPBUFLEN, 0)) {
            commobj->EmptyAppBuffer(pkts_in_buffer);
          }

#elif BUFFER_MODE == 1
          commobj->Add2PktBuffer(pkt);

#else
          {
            int owner = KCOREPolicy1::owner_pe(pkt.key);
            typename ASAPType::msgpkt direct_pkt;
            direct_pkt.keys[0] = pkt;
            direct_pkt.size    = 1;
            commobj->selectr->send(PUT, direct_pkt, owner);
          }
#endif
        }
      }

#if BUFFER_MODE == 2
      /* Flush any remaining entries in the application buffer */
      commobj->EmptyAppBuffer(pkts_in_buffer);
#endif
      /* Flush any remaining entries in the packet buffer and signal done */
      commobj->EmptyPkt();
    });

    delete commobj;
  }



  int iterKCORE() {
    /* vector of tiny histograms that'll give me my final kcore counts */
    std::vector<tinyhist<uintV>> coreobjvec(G.n, tinyhist<uintV>(k));

    /* get a pointer to that vector */
    std::vector<tinyhist<uintV>>* phistv = &coreobjvec;
 
    /* initialization */
    for (size_t i = 0; i < pnodes->size(); i++) (*pcore)[i] = G.degrees[i];
    for (size_t i = 0; i < pedges->size(); i++) (*pest)[i] = uintVmax;

    /* to save communication (fine grained checking) */
    std::vector<uint8_t> corechanged(pcore->size(), 1);
    std::vector<uint8_t> *pcorechanged = &corechanged;

    /* Variables to keep track of per iteration */
    int iter = 0;
    bool global_change = true;
    bool change = true;

    bool first_hist = true;

    /* Starting the main while loop for each round of communication */
    while(global_change){
      if (iter <= CROSSOVER) {
        normalvec_once(pcorechanged);
      } else {
        if (first_hist) {
          for (size_t i = 0; i < pnodes->size(); i++) {
            std::vector<uintV> curr_count = computeindex_vector(i);
            coreobjvec[i].initmidway((*pcore)[i], curr_count);
          }
          first_hist = false;
        }
        tinyhistvec_once(phistv, pcorechanged);
      }

      /* Assume nothing will happen this round of communication */
      change = false;
      uint64_t num_changed = 0;

      /* get the updated core estimate */
      for (size_t i = 0; i < pnodes->size(); i++) {
        uintV oldest = (*pcore)[i];
        uintV newest;
        if (iter <= CROSSOVER)
          newest = computeindex(i);
        else
          newest = (*phistv)[i].get_core();

        bool node_changed = newest < oldest;
        (*pcorechanged)[i] = node_changed ? 1 : 0;
        change |= node_changed;
        num_changed += node_changed ? 1 : 0; 
        (*pcore)[i] = std::min(newest, oldest);
      }

      iter++;
      MPI_Allreduce(&change, &global_change, 1, MPI_C_BOOL, MPI_LOR, G.comm);
    }

    /* find the maximum core count */
    uintV local_maxcore = 0;
    uintV global_maxcore = 0;
    for (auto& elem : core) local_maxcore = std::max(local_maxcore, elem);

    MPI_Datatype mpi_uintV;
    if      constexpr (std::is_same_v<uintV, uint8_t>)  mpi_uintV = MPI_UINT8_T;
    else if constexpr (std::is_same_v<uintV, uint16_t>) mpi_uintV = MPI_UINT16_T;
    else if constexpr (std::is_same_v<uintV, uint32_t>) mpi_uintV = MPI_UINT32_T;
    else if constexpr (std::is_same_v<uintV, uint64_t>) mpi_uintV = MPI_UINT64_T;
    else static_assert(sizeof(uintV) == 0, "unsupported uintV type for MPI reduce");

    MPI_Allreduce(&local_maxcore, &global_maxcore, 1, mpi_uintV, MPI_MAX, G.comm);
    if (CURR_PE == 0) {
      std::cout << "max core: " << global_maxcore << std::endl;
    }
    return iter;
  }

};

#endif
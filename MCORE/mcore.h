#ifndef MCORE_H
#define MCORE_H
#include <mpi.h>
#include <vector>
#include <fstream>
#include <algorithm>
#include <cassert>
#include <limits>
#include <cstdint>

#include "distgraph.h"
#include "common.h"
#include "ska_sort.h"
#include "corehelper.h"

template <typename uintV>
struct coreV {
  uintV dstvtx;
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
/* TODO: current implementation cannot exceed UINT32_MAX nodes */
template <typename uintV>
class MCORE {
  static constexpr uintV uintVmax = std::numeric_limits<uintV>::max();

private:
  Graph<uintV, std::pair<uintV, uintV>>& G;

public:
  std::vector<uintV> kest;
  std::vector<uintV> core;
  uintV k;

  /* Pointers to call from inside lambda objects */
  std::vector<uintV>*    pnodes;
  std::vector<uintV>*    pedges;
  std::vector<size_t>*   poffsets;
  std::vector<uintV>*    pest;
  std::vector<uintV>*    pcore;

  MCORE(Graph<uintV, std::pair<uintV, uintV>>& G, uintV k_): G(G), k(k_) {
    kest.resize(G.edges.size());
    core.resize(G.n);

    pnodes   = &G.nodes;
    pedges   = &G.edges;
    poffsets = &G.offsets;
    pest     = &kest;
    pcore    = &core;
  }

  /* Owning-PE policy matches KD/asapkcore.h's owner_pe: hash vertex into [0, nprocs). */
  static int pe_owning(uintV v, int nprocs) {
    return MurmurHash64A(static_cast<uint64_t>(v), GLOBALSEED) % nprocs;
  }

  uintV computeindex(size_t nodeIdx) {
    size_t sidx = (*poffsets)[nodeIdx];
    size_t eidx = (*poffsets)[nodeIdx + 1];

    uintV kproxy = std::min(k, (*pcore)[nodeIdx]);

    std::vector<uintV> count(kproxy, 0);

    for (size_t i = sidx; i < eidx; i++) {
      uintV j = std::min(kproxy, pest->at(i));
      count[j-1]++;
    }
    for (uintV i = kproxy - 1; i > 0; i--) count[i-1] += count[i];

    uintV ans = kproxy;
    while ((ans > 1) && (count[ans-1] < ans)) {
      ans--;
    }
    return ans;
  }

  void process_received_data(std::vector<coreV<uintV>> &rbuf) {
    std::sort(rbuf.begin(), rbuf.end(),
      [](const coreV<uintV> &a, const coreV<uintV> &b) {
        if (a.dstvtx != b.dstvtx) return a.dstvtx < b.dstvtx;
        return a.srcvtx < b.srcvtx;
      });

    /* rbuf sorted w.r.t. dstvtx — walk once, binary-searching each new dstvtx in pnodes. */
    int64_t prvdstvtx = -1;
    size_t dstidx = 0, sidx = 0, eidx = 0;

    for (size_t i = 0; i < rbuf.size(); i++) {
      coreV<uintV> pkt = rbuf[i];

      if (static_cast<int64_t>(pkt.dstvtx) != prvdstvtx) {
        auto dstit = std::lower_bound(pnodes->begin(), pnodes->end(), pkt.dstvtx);
        dstidx = std::distance(pnodes->begin(), dstit);
        prvdstvtx = pkt.dstvtx;
        sidx = (*poffsets)[dstidx];
        eidx = (*poffsets)[dstidx + 1];
      }

      auto srcit = std::lower_bound(pedges->begin() + sidx,
                                    pedges->begin() + eidx,
                                    pkt.srcvtx);
      size_t srcidx = std::distance(pedges->begin(), srcit);

      (*pest)[srcidx] = pkt.core;
    }

    rbuf.clear();
  }

  int mpikcore() {
    /* initialization */
    for (size_t i = 0; i < pnodes->size(); i++) pcore->at(i) = G.degrees[i];
    for (size_t i = 0; i < pedges->size(); i++) pest->at(i)  = uintVmax;

    /* to save communication (fine grained checking) */
    std::vector<uint8_t> corechanged(pcore->size(), 1);
    std::vector<uint8_t>* pcorechanged = &corechanged;

    int iter = 0;
    bool global_change = true;
    bool change = true;

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    std::vector<std::vector<coreV<uintV>>> sendbuffer_per_pe;
    sendbuffer_per_pe.resize(size);

    std::vector<coreV<uintV>> sbuf;
    std::vector<coreV<uintV>> rbuf;

    while (global_change) {
      for (size_t i = 0; i < pnodes->size(); i++) {
        uintV src = (*pnodes)[i];
        if ((*pcorechanged)[i] != 1) continue;
        for (size_t j = (*poffsets)[i]; j < (*poffsets)[i+1]; j++) {
          if ((*pcore)[i] >= (*pest)[j]) continue;
          uintV dst = (*pedges)[j];
          coreV<uintV> pkt{dst, (*pcore)[i], src};
          int dest_pe = pe_owning(dst, size);
          sendbuffer_per_pe[dest_pe].push_back(pkt);
        }
      }

      custom_many2many<coreV<uintV>>(sendbuffer_per_pe, sbuf, rbuf, rank, size);
      process_received_data(rbuf);

      change = false;
      uint64_t num_changed = 0;

      for (size_t i = 0; i < pnodes->size(); i++) {
        uintV oldest = (*pcore)[i];
        uintV newest = computeindex(i);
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
    MPI_Allreduce(&local_maxcore, &global_maxcore, 1,
                  make_mpidatatype<uintV>(), MPI_MAX, G.comm);
    if (rank == 0) {
      std::cout << "max core: " << global_maxcore << std::endl;
    }
    return iter;
  }
};

#endif

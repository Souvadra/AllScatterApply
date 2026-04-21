#ifndef ASAPBFT_H
#define ASAPBFT_H
#include <vector>
#include <fstream>
#include "distgraph.h"
#include <algorithm>
#include <cassert>

#include "common.h"
#include "ska_sort.h"
#include "ASAP.h"

#ifndef APPBUFLEN
#define APPBUFLEN 100000
#endif

#ifndef PKTBUFLEN
#define PKTBUFLEN 32
#endif

/*
 * APPBUFLEN=100000, PKTBUFLEN=32 are default values in ASAP.h class.
 * No need to specify them in ASAP instantiation unless for default values
 */

template <typename uintV>
struct BFTPacket {
  uintV key;
  uintV BFTid;
  uintV level;
};

/*************************  MAIN CLASS  *****************************/
/* TODO: current implementation cannot exceed UINT32_MAX nodes */
template <typename uintV>
class ASAPBFT {
    static constexpr uintV uintVmax = std::numeric_limits<uintV>::max();

    struct BFTDATA {
      std::vector<uintV>* pnodes;
      std::vector<uintV>* pnxtid;
      std::vector<uintV>* pnxtlvl;
    };

    struct BFTPolicy {
      static int owner_pe(uintV key) {
        const uint64_t seed = GLOBALSEED;
        return MurmurHash64A(key, seed) % TOTAL_PE;
      }
      static bool Merge(BFTPacket<uintV> &l, BFTPacket<uintV> &r) {
        const bool eq = (l.key == r.key);
        if (eq && (r.BFTid < l.BFTid)) {
          l.BFTid = r.BFTid;
          l.level = r.level;
        }
        return eq;
      }
      static void UponRecv(BFTDATA* dt, BFTPacket<uintV> pkt) {
        std::vector<uintV>* pnodes = dt->pnodes;
        std::vector<uintV>* pnxtbftid = dt->pnxtid;
        std::vector<uintV>* pnxtlvl = dt->pnxtlvl;

        auto it = std::lower_bound(pnodes->begin(), pnodes->end(), pkt.key);
        size_t index = std::distance(pnodes->begin(), it);

        uintV BFTid = (*pnxtbftid)[index];
        if (pkt.BFTid < BFTid) {
          (*pnxtbftid)[index] = pkt.BFTid;
          (*pnxtlvl)[index] = pkt.level + 1;
        }
      }
    };

private:
    Graph<uintV, std::pair<uintV, uintV>>& G;

public:
    std::vector<uintV> BFTid;
    std::vector<uintV> next_BFTid;
    std::vector<uintV> prv_BFTid;
    std::vector<uintV> lvl;
    std::vector<uintV> nxtlvl;

    /* make a bunch of pointers to call from inside lambda objects */
    std::vector<uintV>* pprvid;
    std::vector<uintV>* pid;
    std::vector<uintV>* pnxtid;
    std::vector<uintV>* pnodes;
    std::vector<uintV>* pedges;
    std::vector<uint64_t>* poffsets;
    std::vector<uintV>* plvl;
    std::vector<uintV>* pnxtlvl;

    ASAPBFT(Graph<uintV>& G): G(G){
        BFTid.resize(G.n);
        next_BFTid.resize(G.n);
        prv_BFTid.resize(G.n);
        lvl.resize(G.n);
        nxtlvl.resize(G.n);

        /* Get pointers to everything coz Actors don't like reference */
        pprvid = &prv_BFTid;
        pid = &BFTid;
        pnxtid = &next_BFTid;
        pnodes = &G.nodes;
        pedges = &G.edges;
        poffsets = &G.offsets;
        plvl = &lvl;
        pnxtlvl = &nxtlvl;
    }
    
    /* main actor objects */
    int iterBFT() {
        for(size_t i = 0; i < BFTid.size(); i++) {
            prv_BFTid[i] = static_cast<uintV>(uintVmax);
            uintV min_neighbor = G.nodes[i];
            for (size_t j = G.offsets[i]; j < G.offsets[i+1]; j++) {
                min_neighbor = std::min(min_neighbor, G.edges[j]);
            }
            BFTid[i] = min_neighbor;
            next_BFTid[i] = min_neighbor;
            lvl[i] = 0;
            nxtlvl[i] = 0;
        }

        /* Variables to keep track of per iteration */
        int iter = 0;
        bool global_change = true;
        bool change = true;
        
        /* Starting the main while loop for each round of communication */
        while(global_change){
            /* Assume nothing will happen this round of communication */
            change = false;

            /* Start the message handler */
            BFTDATA* dt = new BFTDATA{pnodes, pnxtid, pnxtlvl};
            ASAP<BFTPacket<uintV>, uintV, BFTDATA, BFTPolicy>* commobj = new ASAP<BFTPacket<uintV>, uintV, BFTDATA, BFTPolicy>(dt);

            /* call per iteration of the message handler */
            hclib::finish([=]() {
                size_t pkts_in_buffer = 0;

                commobj->selectr->start();
                uint64_t num_msg = 0;
                for (size_t i = 0; i < pid->size(); i++) {
                    uintV curr_BFTid = (*pid)[i];
                    uintV prv_BFTid = (*pprvid)[i];
                    if (prv_BFTid != curr_BFTid) {
                        uintV currlvl = (*plvl)[i];
                        for (size_t j = (*poffsets)[i]; j < (*poffsets)[i+1]; j++) {
                            BFTPacket<uintV> pkt{(*pedges)[j], curr_BFTid, currlvl};
                            (*commobj->appbuf)[pkts_in_buffer++] = pkt;
                            if (__builtin_expect(pkts_in_buffer == APPBUFLEN, 0)) {
                                commobj->EmptyAppBuffer(pkts_in_buffer);
                            }
                        }
                    }
                }

                /* Make sure to process the remaining elements */
                commobj->EmptyAppBuffer(pkts_in_buffer);
                commobj->EmptyPkt();
            });

            /* delete the message handler */
            delete commobj;            

            /* prv_BFTid now has the values of BFTid */
            for(size_t i = 0; i < BFTid.size(); i++) {
                prv_BFTid[i] = BFTid[i];
                BFTid[i] = next_BFTid[i];
                lvl[i] = nxtlvl[i];
                change = change || (prv_BFTid[i] != BFTid[i]);
            }
            iter++;
            MPI_Allreduce(&change, &global_change, 1, MPI_C_BOOL, MPI_LOR, G.comm);
        }
        return iter;

    }

};

#endif
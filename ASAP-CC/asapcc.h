#ifndef ASAPCC_H
#define ASAPCC_H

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

// BUFFER_MODE controls the send strategy:
//   2 = application buffer + packet buffer (default)
//   1 = packet buffer only
//   0 = direct actor put (no buffering)
#ifndef BUFFER_MODE
#define BUFFER_MODE 2
#endif

template <typename uintV>
struct CCPacket {
  uintV key;
  uintV ccid;
};

template <typename uintV>
class ASAPCC {
    static constexpr uintV uintVmax = std::numeric_limits<uintV>::max();

    struct CCDATA {
      std::vector<uintV>* pnodes;
      std::vector<uintV>* pnxtid;
    };

    struct CCPolicy {
      static int owner_pe(uintV key) {
        const uint64_t seed = GLOBALSEED;
        return MurmurHash64A(key, seed) % TOTAL_PE;
      }
      static bool Merge(CCPacket<uintV> &l, CCPacket<uintV> &r) {
        const bool eq = (l.key == r.key);
        if (eq) l.ccid = std::min(l.ccid, r.ccid);
        return eq;
      }
      static void UponRecv(CCDATA* dt, CCPacket<uintV> pkt) {
        std::vector<uintV>* pnodes = dt->pnodes;
        std::vector<uintV>* pnxtccid = dt->pnxtid;

        auto it = std::lower_bound(pnodes->begin(), pnodes->end(), pkt.key);
        size_t index = std::distance(pnodes->begin(), it);

        uintV ccid = (*pnxtccid)[index];
        ccid = std::min(pkt.ccid, ccid);
        (*pnxtccid)[index] = ccid;
      }
    };

    // Convenience alias for the ASAP type used throughout iterCC
    using ASAPType = ASAP<CCPacket<uintV>, uintV, CCDATA, CCPolicy, PKTBUFLEN, APPBUFLEN>;

private:
    Graph<uintV, std::pair<uintV, uintV>>& G;

public:
    std::vector<uintV> ccid;
    std::vector<uintV> next_ccid;
    std::vector<uintV> prv_ccid;

    /* make a bunch of pointers to call from inside lambda objects */
    std::vector<uintV>* pprvid;
    std::vector<uintV>* pid;
    std::vector<uintV>* pnxtid;
    std::vector<uintV>* pnodes;
    std::vector<uintV>* pedges;
    std::vector<size_t>* poffsets;

    ASAPCC(Graph<uintV>& G): G(G){
        ccid.resize(G.n);
        next_ccid.resize(G.n);
        prv_ccid.resize(G.n);

        /* Get pointers to everything coz Actors don't like reference */
        pprvid = &prv_ccid;
        pid = &ccid;
        pnxtid = &next_ccid;
        pnodes = &G.nodes;
        pedges = &G.edges;
        poffsets = &G.offsets;
    }

    /* main actor objects */
    int iterCC() {
        for(size_t i = 0; i < ccid.size(); i++) {
            prv_ccid[i] = static_cast<uintV>(uintVmax);
            uintV min_neighbor = G.nodes[i];
            for (size_t j = G.offsets[i]; j < G.offsets[i+1]; j++) {
                min_neighbor = std::min(min_neighbor, G.edges[j]);
            }
            ccid[i] = min_neighbor;
            next_ccid[i] = min_neighbor;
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
            CCDATA* dt = new CCDATA{pnodes, pnxtid};
            ASAPType* commobj = new ASAPType(dt);

            /* call per iteration of the message handler */
            hclib::finish([=]() {

                commobj->selectr->start();

#if BUFFER_MODE == 2
                // Mode 2: application buffer + packet buffer
                size_t pkts_in_buffer = 0;
#endif

                for (size_t i = 0; i < pid->size(); i++) {
                    uintV curr_ccid = (*pid)[i];
                    uintV prv_ccid  = (*pprvid)[i];
                    if (prv_ccid != curr_ccid) {
                        for (size_t j = (*poffsets)[i]; j < (*poffsets)[i+1]; j++) {
                            CCPacket<uintV> pkt{(*pedges)[j], curr_ccid};

#if BUFFER_MODE == 2
                            // Stage into the application buffer; flush when full
                            (*commobj->appbuf)[pkts_in_buffer++] = pkt;
                            if (__builtin_expect(pkts_in_buffer == APPBUFLEN, 0)) {
                                commobj->EmptyAppBuffer(pkts_in_buffer);
                            }

#elif BUFFER_MODE == 1
                            // Stage directly into the per-PE packet buffer
                            commobj->Add2PktBuffer(pkt);

#else
                            // Direct actor put — build a one-item msgpkt and send immediately
                            {
                                int owner = CCPolicy::owner_pe(pkt.key);
                                typename ASAPType::msgpkt direct_pkt;
                                direct_pkt.keys[0] = pkt;
                                direct_pkt.size    = 1;
                                commobj->selectr->send(PUT, direct_pkt, owner);
                            }
#endif
                        }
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

            /* prv_ccid now has the values of ccid */
            for(size_t i = 0; i < ccid.size(); i++) {
                prv_ccid[i] = ccid[i];
                ccid[i] = next_ccid[i];
                change = change || (prv_ccid[i] != ccid[i]);
            }
            iter++;
            MPI_Allreduce(&change, &global_change, 1, MPI_C_BOOL, MPI_LOR, G.comm);
        }
        return iter;
    }
};

#endif
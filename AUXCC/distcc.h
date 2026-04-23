#ifndef DISTCC_H
#define DISTCC_H
#include <mpi.h> //for verbose
#include <vector>
#include <fstream>
#include "distgraph.h"
#include "distauxil.h"
#include "mpitype.h"
#include <algorithm>

typedef uint32_t uintP; 

template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class DistCC {
    static constexpr uintV uintVmax = std::numeric_limits<uintV>::max();

private:
    Graph<uintV, tuple_type>& G;
    AuxillaryGraph<uintV, tuple_type>& AG;

    std::vector<uintP> ccsendbuf;
    std::vector<uintP> ccrecvbuf;
    std::vector<uintV> level; /* final answer for each CC run */ 

public:
    std::vector<uintP> ccid;
    std::vector<uintP> next_ccid;
    std::vector<uintP> prv_ccid;

    DistCC(Graph<uintV>& G, AuxillaryGraph<uintV>& AG): G(G), AG(AG){
        ccid.resize(G.n);
        next_ccid.resize(G.n);
        level.resize(G.n, 0);
    }

    std::vector<uintP>& get_ccsendbuf(){return ccsendbuf;}
    std::vector<uintP>& get_ccrecvbuf(){return ccrecvbuf;}   

    int run(){
        for(size_t i = 0; i < ccid.size(); i++){
            next_ccid[i] = G.nodes[i];
        }
        int iter = 0;
        bool global_change = true;
        bool change = true;
        while(global_change){
            change = false;

            for(size_t i = 0; i < ccid.size(); i++){ 
                ccid[i] = next_ccid[i];
            }

            AG.m2m_exchange_ghost(ccsendbuf, ccrecvbuf, [&](const size_t& nodeidx) {
                return ccid[nodeidx];
            });

            uintP c_v, c_u;
            uintP c_v_init;
            for(size_t i = 0; i < G.n; i++){ 
                c_v_init = ccid[i];
                c_v = ccid[i]; //logically c_v = next_ccid[v]
                for(size_t j = G.offsets[i]; j < G.offsets[i+1]; j++){
                    c_u = AG.get_u_info(i, j, ccid, ccrecvbuf);

                    if(c_u < c_v){ //c_u<next_ccid[v]
                        c_v = c_u;
                    }

                }
                next_ccid[i] = c_v;
                change = change || (c_v_init != c_v);
            }
            iter++;
            MPI_Allreduce(&change, &global_change, 1, MPI_C_BOOL, MPI_LOR, G.comm);
        }
        return iter;
    }
};

#endif
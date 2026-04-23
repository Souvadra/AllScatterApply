#ifndef DISTAUXIL_H
#define DISTAUXIL_H

#include "distgraph.h"
#include <algorithm>
#include <numeric>
#include "mxx/datatypes.hpp"

template <typename uintV = uint32_t, typename tuple_type = std::pair<uintV, uintV>>
class AuxillaryGraph{
public:
    Graph<uintV>& G;
    std::vector<tuple_type> localnbrptr; 
    std::vector<tuple_type> m2m_coo; 

    std::vector<std::tuple<uintV, uintV, uintV>> sendlist; // (j glob id, i(node local id), sendbufidx)

    bool first_m2m = true;
    int total_send_count = 0;
    std::vector<int> sendcount;
    std::vector<int> senddispls;

    int total_receive_count;
    std::vector<int> recvcounts;
    std::vector<int> recvdispls;

    static constexpr uintV uintVmax = std::numeric_limits<uintV>::max();
    static constexpr auto combine_pair = [](const uintV& a, const uintV& b) {
        if constexpr (std::is_same_v<tuple_type, std::pair<uintV, uintV>>) {
        return std::make_pair(a, b);
        } else {
        return std::make_tuple(a, b);
        }
    };

    AuxillaryGraph(Graph<uintV>& G): G(G){
        init_m2mcoo_sendlist();
    };


    /* operate on coo, not csr */
    void init_m2mcoo_sendlist(){ 
        if (G.coo.empty()) return;

        this->m2m_coo = G.coo; //!! COPY FOR NOW, change to std::move if we don't want COO
        assert(this->m2m_coo.size() == G.coo.size());
        assert(std::equal(this->m2m_coo.begin(), this->m2m_coo.end(), G.coo.begin()));
        // this->m2m_coo = std::move(G.coo);
        
        this->localnbrptr.clear();

        sendcount.resize(G.commsize, 0);
        senddispls.resize(G.commsize, 0);

        uintV prev_node = std::get<0>(m2m_coo.front());
        uintV curr_nodeidx = 0;
        this->localnbrptr.emplace_back(combine_pair(uintVmax, uintVmax));

        int prev_dstproc = -1;
        int dstproc = 0;
        for (size_t j = 0; j < G.m; j++) {
            auto& [node, nbr] = m2m_coo[j];
            if (node != prev_node) {
                this->localnbrptr.emplace_back(combine_pair(uintVmax, uintVmax));

                curr_nodeidx++;
                prev_node = node;

                prev_dstproc = -1;    
                dstproc = 0;
            }

            while(nbr >= G.nodeid_splits[dstproc + 1]) dstproc++;

            if(dstproc != G.rank){
                if(dstproc != prev_dstproc){
                    sendlist.emplace_back(nbr, curr_nodeidx, sendcount[dstproc]);
                    sendcount[dstproc]++;
                    prev_dstproc = dstproc;
                }
            }else{
                /*local pointers + local degree*/
                if(std::get<1>(this->localnbrptr.back()) == uintVmax){
                    std::get<0>(this->localnbrptr.back()) = j;
                    std::get<1>(this->localnbrptr.back()) = 1;
                }else{
                   std::get<1>(this->localnbrptr.back())++;
                }
            }
            node = curr_nodeidx; /* replace node with nodeidx*/
        }
        /***************************************************/
        /* build m2m data structure */
        std::exclusive_scan(sendcount.begin(), sendcount.end(), senddispls.begin(), 0);
        total_send_count = senddispls.back() + sendcount.back();
        assert(total_send_count == std::accumulate(sendcount.begin(), sendcount.end(), 0));

        // msg vol
        size_t global_total_send = 0;
        MPI_Allreduce(&total_send_count, &global_total_send, 1, MPI_INT, MPI_SUM, G.comm);
        if (G.rank == 0) {
            std::cout << "Global total_send_count: " << global_total_send << std::endl;
            std::cout << "uint32 send (GB): " << (static_cast<long double>(global_total_send)*4)/(1ULL<<30) << std::endl;
            std::cout << "uint64 send (GB): " << (static_cast<long double>(global_total_send)*8)/(1ULL<<30) << std::endl;
        }


        sort(sendlist.begin(), sendlist.end(), [](auto a, auto b){
            if (std::get<0>(a) == std::get<0>(b)) {
                return std::get<1>(a) < std::get<1>(b);
            }
            return std::get<0>(a) < std::get<0>(b);
        });

        dstproc = 0;
        for(size_t i = 0; i < sendlist.size(); i++){
            auto& [ghostnodeid, localnodeidx, sendidx] = sendlist[i];
            while(ghostnodeid >= G.nodeid_splits[dstproc + 1]) dstproc++;

            sendidx += senddispls[dstproc];
        }
        /***************************************************/
        relabel_coo_to_recvbufidx();
    }

    void relabel_coo_to_recvbufidx(){
        uintV nbrnodes_id = 0;
        
        /* sort by nbr (.second)*/
        std::vector<uintV> index(G.m);
        std::iota(index.begin(), index.end(), 0);

        /* sort the index vector based on v2 of (v1, v2) edgelist */
        std::stable_sort(index.begin(), index.end(),
            [this](size_t a, size_t b){
            if (std::get<1>(m2m_coo[a]) == std::get<1>(m2m_coo[b])) {
            return std::get<0>(m2m_coo[a]) < std::get<0>(m2m_coo[b]);
            }
            return std::get<1>(m2m_coo[a]) < std::get<1>(m2m_coo[b]);
            });

        std::vector<tuple_type> sorted_edgelist(G.m);
        for (size_t i = 0; i < G.m; ++i) {
            sorted_edgelist[i] = m2m_coo[index[i]];
        }   

        std::vector<uintV> reverse_permutation(G.m);
        for (size_t i = 0; i < G.m; i++) {
            reverse_permutation[index[i]] = i;
        }

        /* relabel nbr to recvbuf idx or / local node idx */
        int dstproc = 0;
        auto nodeit = G.nodes.begin();

        uintV prev_nbr = uintVmax;
        for(size_t i = 0; i < G.m; i++){ 
            auto& [localnodeidx, nbr] = sorted_edgelist[i];
            while(nbr >= G.nodeid_splits[dstproc + 1]) dstproc++; //find dstproc

            if(dstproc!= G.rank){
                if (nbr != prev_nbr) { 
                    nbrnodes_id += 1;
                    prev_nbr = nbr;
                }
                nbr = nbrnodes_id - 1; //!!

            }else{
                /* find it in the node array */
                prev_nbr = nbr;
                auto it = std::find(nodeit, G.nodes.end(), nbr);
                nbr = it - G.nodes.begin(); 
                nodeit = it;
            }
        }

        for (size_t i = 0; i < G.m; i++) {
            m2m_coo[i] = sorted_edgelist[reverse_permutation[i]];
        }
    }


    template <typename DataT, typename F>
    inline void m2m_sendbuf_ghostflat(Graph<uintV>& G, std::vector<DataT>& sendbuf, F func){
        DataT data;
        sendbuf.resize(total_send_count);
        for(const auto& [j, localnodeidx, sendbufidx]: this->sendlist){
            data = func(localnodeidx);
            sendbuf[sendbufidx] = data;
        }
    }

    void recvvecs_init(){
        recvcounts.resize(G.commsize);
        recvdispls.resize(G.commsize);
        MPI_Alltoall(sendcount.data(), 1, MPI_INT, recvcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
        std::exclusive_scan(recvcounts.begin(), recvcounts.end(), recvdispls.begin(), 0);
        this->total_receive_count = recvdispls.back() + recvcounts.back();
    }

    template<typename DataT, typename F>
    inline void m2m_exchange_ghost(std::vector<DataT>& sendbuf, std::vector<DataT>& recvbuf, F func){        
        /* populate sendbuf */
        m2m_sendbuf_ghostflat(G, sendbuf, func); 

        /* if first m2m, init recvcounts / recvdispls */
        if(this->first_m2m){
            recvvecs_init();
            first_m2m = false;
            //msg vol
            size_t global_total_recv = 0;
            MPI_Allreduce(&total_receive_count, &global_total_recv, 1, MPI_INT, MPI_SUM, G.comm);
            if (G.rank == 0) {
                std::cout << "Global total_receive_count: " << global_total_recv << std::endl;
            }
        }
        recvbuf.resize(total_receive_count);



        // MPI_Datatype mpi_type = get_MPIType<DataT>();
        mxx::datatype mpi_type = mxx::get_datatype<DataT>();
        MPI_Alltoallv(
            sendbuf.data(),
            sendcount.data(),
            senddispls.data(),
            mpi_type.type(),
            recvbuf.data(),
            recvcounts.data(),
            recvdispls.data(),
            mpi_type.type(),
            G.comm
        );
    }

    inline uintV local_nbr_start (uintV i) {return std::get<0>(localnbrptr[i]);}
    inline uintV local_nbr_end (uintV i) {return std::get<0>(localnbrptr[i]) + std::get<1>(localnbrptr[i]);}

    template <typename DataT>
    inline DataT get_u_info(size_t i, size_t j, std::vector<DataT>& local, std::vector<DataT>& ghostrecvbuf){
        const auto& [iidx, jidx] = this->m2m_coo[j];
        if(local_nbr_start(i) <= j && j < local_nbr_end(i)){
            return local[jidx];
        }else{
            return ghostrecvbuf[jidx];
        }
    }

};

#endif // DISTAUXIL_H
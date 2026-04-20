#ifndef SUFFIXSUM_H
#define SUFFIXSUM_H
#include "mxx/comm.hpp"
    
/* Suffix sum with custom operator over a distributed array */
namespace mxx {
    template <typename Iterator, typename Func>
    void local_suffix_scan_inplace(Iterator begin, Iterator end, Func func) {
        if (std::distance(begin, end) == 0)
            return;
        
        typedef typename std::iterator_traits<Iterator>::value_type T;
        
        Iterator it = end - 1;
        T val = *it;
        --it;
        
        while (it >= begin) {
            // val = func(*it, val);
            val = func(val, *it);
            *it = val;
            --it;
        }
    }

    template <typename InIterator, typename OutIterator, typename Func>
    void local_suffix_scan(InIterator begin, InIterator end, OutIterator out, Func func) {
        if (std::distance(begin, end) == 0)
            return;
        
        typedef typename std::iterator_traits<OutIterator>::value_type T;
        
        std::copy(begin, end, out);
        local_suffix_scan_inplace(out, out + std::distance(begin, end), func);
    }

    
    template <typename T, typename Func>
    T reverse_exscan(const T& x, Func func, const mxx::comm& comm, const bool commutative) {
        int reversed_rank = comm.size() - 1 - comm.rank();
        mxx::comm reversed_comm = comm.split(0, reversed_rank);
        
        T result = mxx::exscan(x, func, reversed_comm, commutative);
        if (comm.rank() == comm.size() - 1) {
            return T{};
        }
        
        return result;
    }

    template <typename Iterator, typename Func>
    inline void global_suffix_scan_inplace(Iterator begin, Iterator end, Func func, const bool commutative, const mxx::comm& comm = mxx::comm()) {
        size_t n = std::distance(begin, end);
        mxx::comm nonzero_comm = comm.split(n > 0);
        
        if (n > 0) {
            local_suffix_scan_inplace(begin, end, func);
            
            typedef typename std::iterator_traits<Iterator>::value_type T;
            T local_sum = *begin;

            T suffix_sum = reverse_exscan(local_sum, func, nonzero_comm, commutative);

            if (nonzero_comm.rank() != nonzero_comm.size() - 1) {
                Iterator it = end - 1;
                for (size_t i = 0; i < n; ++i) {
                    // *it = func(*it, suffix_sum);
                    *it = func(suffix_sum, *it);
                    --it;
                }
            }
        }
    }

    template <typename InIterator, typename OutIterator, typename Func>
    void global_suffix_scan(InIterator begin, InIterator end, OutIterator out, Func func, const bool commutative, const mxx::comm& comm = mxx::comm()) {
        OutIterator o = out;
        size_t n = std::distance(begin, end);
        mxx::comm nonzero_comm = comm.split(n > 0);
        
        if (n > 0) {
            local_suffix_scan(begin, end, out, func);
            
            typedef typename std::iterator_traits<OutIterator>::value_type T;
            T local_sum = *(out);
            
            T suffix_sum = reverse_exscan(local_sum, func, nonzero_comm, commutative);
            
            if (nonzero_comm.rank() != nonzero_comm.size() - 1) {
                OutIterator it = out + n - 1;
                for (size_t i = 0; i < n; ++i) {
                    // *it = func(*it, suffix_sum);
                    *it = func(suffix_sum, *it);
                    --it;
                }
            }
        }
    }

    template <typename Iterator, typename Func>
    inline void global_suffix_scan_inplace(Iterator begin, Iterator end, Func func, const mxx::comm& comm = mxx::comm()) {
        global_suffix_scan_inplace(begin, end, func, true, comm);
    }

    template <typename InIterator, typename OutIterator, typename Func>
    inline void global_suffix_scan(InIterator begin, InIterator end, OutIterator out, Func func, const mxx::comm& comm = mxx::comm()) {
        global_suffix_scan(begin, end, out, func, true, comm);
    }


    template <typename Iterator>
    inline void global_suffix_scan_inplace(Iterator begin, Iterator end, const mxx::comm& comm = mxx::comm()) {
        global_suffix_scan_inplace(begin, end, std::plus<typename std::iterator_traits<Iterator>::value_type>(), true, comm);
    }

    template <typename InIterator, typename OutIterator>
    inline void global_suffix_scan(InIterator begin, InIterator end, OutIterator out, const mxx::comm& comm = mxx::comm()) {
        global_suffix_scan(begin, end, out, std::plus<typename std::iterator_traits<OutIterator>::value_type>(), true, comm);
    }


    // std::vector overload
    template <typename T, typename Func>
    inline void global_suffix_scan_inplace(std::vector<T>& in, Func func, const bool commutative, const mxx::comm& comm = mxx::comm()) {
        global_suffix_scan_inplace(in.begin(), in.end(), func, commutative, comm);
    }

    template <typename T, typename Func>
    inline std::vector<T> global_suffix_scan(const std::vector<T>& in, Func func, const bool commutative, const mxx::comm& comm = mxx::comm()) {
        std::vector<T> result(in.size());
        global_suffix_scan(in.begin(), in.end(), result.begin(), func, commutative, comm);
        return result;
    }

    template <typename T, typename Func>
    inline std::vector<T> global_suffix_scan(const std::vector<T>& in, Func func, const mxx::comm& comm = mxx::comm()) {
        std::vector<T> result(in.size());
        global_suffix_scan(in.begin(), in.end(), result.begin(), func, true, comm);
        return result;
    }

    template <typename T>
    inline std::vector<T> global_suffix_scan(const std::vector<T>& in, const mxx::comm& comm = mxx::comm()) {
        std::vector<T> result(in.size());
        global_suffix_scan(in.begin(), in.end(), result.begin(), std::plus<T>(), true, comm);
        return result;
    }

}
#endif // SUFFIXSUM_H
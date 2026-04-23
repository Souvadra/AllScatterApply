#ifndef MPITYPE_H
#define MPITYPE_H

#include <mpi.h>
// Define the mpi_traits structure template
// Define an enum for the supported types
enum class MPIType {
    UINT,
    INT,
    FLOAT,
    DOUBLE,
    LONG,
    ULONG,
    ULLONG
};

// Define the mpi_traits structure template
template <typename T>
struct mpi_traits {
    static constexpr bool builtin = false;
    static MPI_Datatype mpi_type;
    static MPI_Datatype register_type();
};

// Specialization for the supported types
template <>
struct mpi_traits<unsigned int> {
    static constexpr bool builtin = true;
    static constexpr MPIType type = MPIType::UINT;
};

template <>
struct mpi_traits<int> {
    static constexpr bool builtin = true;
    static constexpr MPIType type = MPIType::INT;
};

template <>
struct mpi_traits<float> {
    static constexpr bool builtin = true;
    static constexpr MPIType type = MPIType::FLOAT;
};

template <>
struct mpi_traits<double> {
    static constexpr bool builtin = true;
    static constexpr MPIType type = MPIType::DOUBLE;
};

template <>
struct mpi_traits<long> {
    static constexpr bool builtin = true;
    static constexpr MPIType type = MPIType::LONG;
};

template <>
struct mpi_traits<unsigned long> {
    static constexpr bool builtin = true;
    static constexpr MPIType type = MPIType::ULONG;
};


template <>
struct mpi_traits<unsigned long long> {
    static constexpr bool builtin = true;
    static constexpr MPIType type = MPIType::ULLONG;
};


// Define the get_MPIType function
template <typename T>
MPI_Datatype get_MPIType() {
    if constexpr (mpi_traits<T>::builtin) {
        switch (mpi_traits<T>::type) {
            case MPIType::UINT: return MPI_UNSIGNED;
            case MPIType::INT: return MPI_INT;
            case MPIType::FLOAT: return MPI_FLOAT;
            case MPIType::DOUBLE: return MPI_DOUBLE;
            case MPIType::LONG: return MPI_LONG;
            case MPIType::ULONG: return MPI_UNSIGNED_LONG;
            case MPIType::ULLONG: return MPI_UINT64_T;
            default: throw std::runtime_error("Unsupported MPI type");
        }
    } else {
        return mpi_traits<T>::register_type();
    }
}
#endif // MPITYPE_H
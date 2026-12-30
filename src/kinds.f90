module kinds
    use, intrinsic :: iso_fortran_env, only: real32, real64
    use mpi_f08, only: MPI_Datatype, MPI_REAL, MPI_DOUBLE_PRECISION
    implicit none
    integer, parameter :: wp = kind(1.0)
    ! mpi_wp follows wp. merge can't pick between MPI_Datatype constants, so pick
    ! between their integer IDs. Any kind other than real32 gets the double type.
    type(MPI_Datatype), parameter :: mpi_wp = MPI_Datatype( &
        merge(MPI_REAL%MPI_VAL, MPI_DOUBLE_PRECISION%MPI_VAL, wp == real32))

    enum, bind(c)
        enumerator :: EULER = 1, SYMP_EULER, VERLET, RK4, YOSHIDA4
    end enum

end module kinds

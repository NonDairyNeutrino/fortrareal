program main
    use mpi_f08
    implicit none
    integer :: rank
    integer :: nranks

    ! start MPI
    call MPI_Init()
    ! get this rank's id
    call MPI_Comm_rank(MPI_COMM_WORLD, rank)
    ! get the number of ranks
    call MPI_Comm_size(MPI_COMM_WORLD, nranks)

    if (nranks < 2) then
        print *, "Fewer than 2 ranks; aborting."
        ! kill every rank
        call MPI_Finalize()
        error stop 1
    end if

    if (rank == 0) then
        print *, "I'm the director on rank ", rank, "!"
    else
        print *, "I'm a worker on rank ", rank, "!"
    end if

    ! stop MPI
    call MPI_Finalize()

end program main

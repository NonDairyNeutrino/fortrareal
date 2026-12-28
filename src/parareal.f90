module parareal
    use kinds, only: wp
    use problem, only: nbodies
    use mpi_f08
    implicit none

    contains

    subroutine parareal_solve(time, position, velocity, fine_disc, iterations, tol, comm)
        real(wp), intent(inout) :: time(:), position(:, :, :), velocity(:, :, :)
        integer, intent(in) :: fine_disc
        integer, intent(out) :: iterations
        real(wp), intent(in), optional :: tol
        type(MPI_Comm), intent(in), optional :: comm

        ! local vars
        integer :: coarse_disc
        type(MPI_Comm) :: comm_local
        real(wp) :: tol_local
        integer :: rank, nranks, k
        logical :: converged

        coarse_disc = size(time) - 1
        tol_local = sqrt(epsilon(1.0_wp))
        if (present(tol)) tol_local = tol
        comm_local = MPI_COMM_WORLD
        if (present(comm)) comm_local = comm

        ! get this rank's id
        call MPI_Comm_rank(comm_local, rank)
        ! get the number of ranks
        call MPI_Comm_size(comm_local, nranks)

        if (nranks < 2) then
            print *, "Fewer than 2 ranks; aborting."
            call MPI_Abort(comm_local, 1)
        end if

        ! check if position length matches time
        if (any(shape(position) /= [3, nbodies, size(time)])) then
            print *, "Position array does not have the right dimensions"
            call MPI_Abort(comm_local, 1)
        end if

        ! check if velocity length matches time
        if (any(shape(velocity) /= [3, nbodies, size(time)])) then
            print *, "Velocity array does not have the right dimensions"
            call MPI_Abort(comm_local, 1)
        end if

        if (rank == 0) then
            ! get initial coarse solution
            call coarse_solve()
        end if

        ! do the loop
        do k = 1, coarse_disc
            iterations = k
            ! distribute subproblems
            call distribute_states()
            if (rank /= 0) then
            ! find fine solutions in parallel
                call fine_solve()
            end if
            ! collect solutions and correct
            call gather_states()

            ! find coarse solution
            if (rank == 0) then
                call coarse_solve()
                converged = check_convergence(k)
            end if

            call MPI_Bcast(converged, 1, MPI_LOGICAL, 0, comm_local)
            if (converged) exit
        end do

        print *, "rank:", rank, "iterations:", iterations

    end subroutine parareal_solve

    subroutine coarse_solve()
        print *, "coarse_solve"
    end subroutine coarse_solve

    subroutine distribute_states()
        print *, "distribute_states"
    end subroutine distribute_states

    subroutine fine_solve()
        print *, "fine_solve"
    end subroutine fine_solve

    subroutine gather_states()
        print *, "gather_states"
    end subroutine gather_states

    function check_convergence(k) result(converged)
        integer, intent(in) :: k
        logical :: converged

        print *, "check_convergence", k
        if (k == 3) then
            converged = .true.
        else
            converged = .false.
        end if
    end function check_convergence

end module parareal

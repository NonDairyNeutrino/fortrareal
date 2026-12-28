program main
    use mpi_f08
    use parareal
    use kinds, only: wp
    use problem, only: nbodies

    implicit none

    real(wp), allocatable :: time(:), position(:, :, :), velocity(:, :, :)
    integer :: coarse_disc, fine_disc, iterations

    ! start MPI
    call MPI_Init()

    coarse_disc = 128
    fine_disc   = 128
    allocate(time(coarse_disc + 1))
    allocate(position(3, nbodies, coarse_disc + 1))
    allocate(velocity(3, nbodies, coarse_disc + 1))

    time(1) = 0.0_wp
    time(coarse_disc + 1) = 1.0_wp
    position(:, :, 1) = 0.0_wp
    velocity(:, :, 1) = 0.0_wp

    call parareal_solve(time, position, velocity, fine_disc, iterations)

    ! stop MPI
    call MPI_Finalize()

end program main

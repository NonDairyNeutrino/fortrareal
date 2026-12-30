! Integrator orders for forces that depend on position only
program test_oscillator
    use kinds, only: wp
    use problem, only: nbodies, ang_freq
    use order_check, only: check_order
    implicit none

    integer, parameter :: expected(5) = [1, 1, 2, 4, 4]
    ! not a whole period, where some error terms cancel
    real(wp), parameter :: t_end = 0.7_wp

    real(wp), dimension(3, nbodies) :: x0, v0, x_exact, v_exact
    logical :: passed(5)
    integer :: i

    if (wp /= kind(1.0d0)) error stop "order tests need real64; compile with -r8"

    x0 = 1.0_wp
    v0 = 0.5_wp
    x_exact = x0 * cos(ang_freq * t_end) + v0 / ang_freq * sin(ang_freq * t_end)
    v_exact = -x0 * ang_freq * sin(ang_freq * t_end) + v0 * cos(ang_freq * t_end)

    do i = 1, 5
        call check_order(i, expected(i), t_end, x0, v0, x_exact, v_exact, passed(i))
    end do

    if (.not. all(passed)) error stop "wrong integrator order"
end program test_oscillator

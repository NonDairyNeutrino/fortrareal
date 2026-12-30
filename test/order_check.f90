! Measures an integrator's order by running it with n, 2n and 4n steps
module order_check
    use kinds, only: wp, EULER, SYMP_EULER, VERLET, RK4, YOSHIDA4
    use problem, only: nbodies
    use integrators, only: step
    implicit none

    integer, parameter :: integrator_list(5) = [EULER, SYMP_EULER, VERLET, RK4, YOSHIDA4]
    character(len=10), parameter :: integrator_names(5) = &
        [character(len=10) :: "Euler", "Symp Euler", "Verlet", "RK4", "Yoshida-4"]

    integer, parameter :: base_steps = 260
    real(wp), parameter :: order_tolerance = 0.2_wp

    contains

    ! x0 and v0 are the state at time 0; x_exact and v_exact the solution at t_end
    subroutine check_order(index, expected, t_end, x0, v0, x_exact, v_exact, passed)
        integer, intent(in) :: index, expected
        real(wp), intent(in) :: t_end
        real(wp), intent(in), dimension(3, nbodies) :: x0, v0, x_exact, v_exact
        logical, intent(out) :: passed

        real(wp) :: x(3, nbodies, 3), v(3, nbodies, 3), h
        real(wp) :: error(3), diff(2), order_exact, order_self
        integer :: run, i, nsteps

        do run = 1, 3
            nsteps = base_steps * 2**(run - 1)
            h = t_end / nsteps
            x(:, :, run) = x0
            v(:, :, run) = v0
            do i = 1, nsteps
                call step(integrator_list(index), h, (i - 1) * h, x(:, :, run), v(:, :, run))
            end do
            ! against the formula
            error(run) = distance(x(:, :, run), v(:, :, run), x_exact, v_exact)
        end do

        ! against each other
        do run = 1, 2
            diff(run) = distance(x(:, :, run), v(:, :, run), x(:, :, run + 1), v(:, :, run + 1))
        end do

        order_exact = log(error(2) / error(3)) / log(2.0_wp)
        order_self  = log(diff(1) / diff(2)) / log(2.0_wp)

        passed = abs(order_exact - expected) < order_tolerance &
           .and. abs(order_self - expected) < order_tolerance

        print "(a10, a, i2, a, f6.2, a, f6.2, a, es9.2, 2x, a)", integrator_names(index), &
            "  expected", expected, "  exact", order_exact, "  self", order_self, &
            "  error", error(3), trim(merge("ok  ", "FAIL", passed))
    end subroutine check_order

    pure function distance(x_a, v_a, x_b, v_b) result(d)
        real(wp), intent(in), dimension(3, nbodies) :: x_a, v_a, x_b, v_b
        real(wp) :: d

        d = maxval(abs(x_a - x_b)) + maxval(abs(v_a - v_b))
    end function distance

end module order_check

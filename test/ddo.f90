! Integrator orders for forces that depend on time, position and velocity:
!   x'' + 2 damping x' + ang_freq^2 x = drive_strength cos(drive_ang_freq t)
program test_ddo
    use kinds, only: wp
    use problem, only: nbodies, ang_freq, damping, drive_strength, drive_ang_freq
    use order_check, only: check_order
    implicit none

    ! Yoshida-4 drops to first order when forces depend on velocity
    integer, parameter :: expected(5) = [1, 1, 2, 4, 1]
    real(wp), parameter :: t_end = 0.7_wp

    real(wp), dimension(3, nbodies) :: x0, v0, x_exact, v_exact, c1, c2
    real(wp) :: denom, a, b, damped_freq, decay, c, s
    logical :: passed(5)
    integer :: i

    if (wp /= kind(1.0d0)) error stop "order tests need real64; compile with -r8"

    x0 = 1.0_wp
    v0 = 0.5_wp

    ! steady oscillation: a cos(drive t) + b sin(drive t)
    denom = (ang_freq**2 - drive_ang_freq**2)**2 + (2.0_wp * damping * drive_ang_freq)**2
    a = drive_strength * (ang_freq**2 - drive_ang_freq**2) / denom
    b = drive_strength * 2.0_wp * damping * drive_ang_freq / denom

    ! decaying part: exp(-damping t) (c1 cos(damped t) + c2 sin(damped t))
    ! this form assumes the oscillator is underdamped
    damped_freq = sqrt(ang_freq**2 - damping**2)
    c1 = x0 - a
    c2 = (v0 - b * drive_ang_freq + damping * c1) / damped_freq

    decay = exp(-damping * t_end)
    c = cos(damped_freq * t_end)
    s = sin(damped_freq * t_end)

    x_exact = a * cos(drive_ang_freq * t_end) + b * sin(drive_ang_freq * t_end) &
            + decay * (c1 * c + c2 * s)
    v_exact = drive_ang_freq * (b * cos(drive_ang_freq * t_end) - a * sin(drive_ang_freq * t_end)) &
            + decay * ((damped_freq * c2 - damping * c1) * c &
                     - (damped_freq * c1 + damping * c2) * s)

    do i = 1, 5
        call check_order(i, expected(i), t_end, x0, v0, x_exact, v_exact, passed(i))
    end do

    if (.not. all(passed)) error stop "wrong integrator order"
end program test_ddo

program test_poloidal_rotation
    !! Neoclassical poloidal rotation V_pol = C dT_i/dr (poloidal_rotation_m) and the
    !! effective poloidal velocity used for E0r (rhs_balance_m), Markl 2023 eq. (26).
    use QLBalance_kinds, only: dp
    use poloidal_rotation_m, only: init_poloidal_rotation_coefficient, poloidal_velocity, &
                                   poloidal_rotation_ready, poloidal_rotation_coefficient, &
                                   reset_poloidal_rotation
    use control_mod, only: poloidal_rotation_model
    use wave_code_data, only: Vth
    use rhs_balance_m, only: effective_poloidal_velocity, store_poloidal_velocity, &
                             init_poloidal_rotation_from_state
    use grid_mod, only: npoib, ipbeg, ipend, deriv_coef, reint_coef
    implicit none

    real(dp), parameter :: tol = 1.0e-14_dp
    real(dp) :: vpol_in(4), dTi0(4), v(4), params_in(4, 3)

    vpol_in = [2.0_dp, -4.0_dp, 0.0_dp, 5.0_dp]
    dTi0 = [1.0_dp, 2.0_dp, 0.0_dp, -5.0_dp]

    ! Module: C = Vth / dTi at the reference state; zero where dTi = 0.
    call reset_poloidal_rotation()
    if (poloidal_rotation_ready()) error stop 'coefficient must start unset'
    call init_poloidal_rotation_coefficient(vpol_in, dTi0)
    if (any(abs(poloidal_rotation_coefficient() - [2.0_dp, -2.0_dp, 0.0_dp, -1.0_dp]) > tol)) &
        error stop 'wrong coefficient'
    ! Reproduces the input at the reference state ...
    if (any(abs(poloidal_velocity(dTi0) - vpol_in) > tol)) error stop 'input not reproduced'
    ! ... and is proportional to dT_i/dr afterwards (k, geometry fixed).
    if (any(abs(poloidal_velocity(0.5_dp*dTi0) - 0.5_dp*vpol_in) > tol)) &
        error stop 'not proportional to dT_i/dr'
    ! The reference state is reproduced bit for bit: (V/dT) dT /= V in floating point for
    ! these values, and KiLCA responds to last-bit changes of Vth at the 1e-7 level.
    call reset_poloidal_rotation()
    call init_poloidal_rotation_coefficient([0.7_dp, 1.3_dp, 99745.66_dp], &
                                            [0.3_dp, 1.1_dp, -2.7_dp])
    if (any(poloidal_velocity([0.3_dp, 1.1_dp, -2.7_dp]) /= [0.7_dp, 1.3_dp, 99745.66_dp])) &
        error stop 'reference state must be reproduced exactly'

    ! Helper, 'fixed': the input Vth regardless of dT_i/dr.
    allocate (Vth(4))
    Vth = vpol_in
    call reset_poloidal_rotation()
    poloidal_rotation_model = 'fixed'
    v = effective_poloidal_velocity(3.0_dp*dTi0)
    if (any(abs(v - vpol_in) > tol)) error stop 'fixed model must keep Vth'
    if (poloidal_rotation_ready()) error stop 'fixed model must not set the coefficient'

    ! Helper, 'neoclassical': first call (initial state) sets C from Vth and reproduces it;
    ! later states scale with dT_i/dr; the stored Vth follows.
    poloidal_rotation_model = 'neoclassical'
    v = effective_poloidal_velocity(dTi0)
    if (any(abs(v - vpol_in) > tol)) error stop 'initial state must reproduce Vth'
    call store_poloidal_velocity(v)
    v = effective_poloidal_velocity(2.0_dp*dTi0)
    if (any(abs(v - 2.0_dp*vpol_in) > tol)) error stop 'V_pol must follow dT_i/dr'
    call store_poloidal_velocity(v)
    if (any(abs(Vth - 2.0_dp*vpol_in) > tol)) error stop 'stored Vth must follow'
    ! A restart from the stored state recovers the same coefficient.
    call reset_poloidal_rotation()
    v = effective_poloidal_velocity(2.0_dp*dTi0)
    if (any(abs(poloidal_rotation_coefficient() - [2.0_dp, -2.0_dp, 0.0_dp, -1.0_dp]) > tol)) &
        error stop 'restart must recover the coefficient'

    ! Near-zero reference gradient (<= 1e-2 max|dT_i/dr|): V_pol / dT_i/dr is not trusted
    ! there, so V_pol keeps its reference value instead of scaling with a huge C.
    call reset_poloidal_rotation()
    call init_poloidal_rotation_coefficient([2.0_dp, 3.0_dp, 5.0_dp], &
                                            [1.0_dp, 1.0e-4_dp, -1.0_dp])
    if (any(abs(poloidal_rotation_coefficient() - [2.0_dp, 0.0_dp, -5.0_dp]) > tol)) &
        error stop 'small gradient must not set C'
    if (any(abs(poloidal_velocity([1.0_dp, 1.0e-4_dp, -1.0_dp]) &
                - [2.0_dp, 3.0_dp, 5.0_dp]) > tol)) &
        error stop 'reference state must be reproduced with a small gradient'
    if (any(abs(poloidal_velocity([10.0_dp, 1.0e-1_dp, -10.0_dp]) &
                - [20.0_dp, 3.0_dp, 50.0_dp]) > tol)) &
        error stop 'V_pol must stay at its reference where C = 0'

    ! ParameterScan: C from the unscaled input state, whatever the first scan factor.
    ! Boundary grid of two points (as test_rhs_balance): dT_i/dr = [2, 4].
    npoib = 2
    ipbeg = [1, 2]
    ipend = [2, 3]
    allocate (reint_coef(2, 2), deriv_coef(2, 2))
    reint_coef(:, 1) = [0.25_dp, 0.75_dp]
    reint_coef(:, 2) = [0.5_dp, 0.5_dp]
    deriv_coef(:, 1) = [-1.0_dp, 1.0_dp]
    deriv_coef(:, 2) = [-1.0_dp, 1.0_dp]
    params_in = 1.0_dp
    params_in(4, :) = [5.0_dp, 7.0_dp, 11.0_dp]
    deallocate (Vth)
    allocate (Vth(2))
    Vth = [3.0_dp, 6.0_dp]
    poloidal_rotation_model = 'neoclassical'
    ! A coefficient left from a scaled state (fac_Ti = 0.8) must be replaced.
    call reset_poloidal_rotation()
    v(1:2) = effective_poloidal_velocity(0.8_dp*[2.0_dp, 4.0_dp])
    call init_poloidal_rotation_from_state(params_in)
    if (any(abs(poloidal_rotation_coefficient() - [1.5_dp, 1.5_dp]) > tol)) &
        error stop 'C must come from the unscaled input state'
    v(1:2) = effective_poloidal_velocity(0.8_dp*[2.0_dp, 4.0_dp])
    if (any(abs(v(1:2) - [2.4_dp, 4.8_dp]) > tol)) error stop 'scan point 0.8 wrong'
    v(1:2) = effective_poloidal_velocity([2.0_dp, 4.0_dp])
    if (any(abs(v(1:2) - [3.0_dp, 6.0_dp]) > tol)) error stop 'unscaled point must give Vth'
    ! 'fixed' leaves the coefficient alone.
    call reset_poloidal_rotation()
    poloidal_rotation_model = 'fixed'
    call init_poloidal_rotation_from_state(params_in)
    if (poloidal_rotation_ready()) error stop 'fixed model must not set the coefficient'

    write (*, *) 'test_poloidal_rotation passed'
end program test_poloidal_rotation

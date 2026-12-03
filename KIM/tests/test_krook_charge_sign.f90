program test_krook_charge_sign
    ! Species-sign checks of the Krook rho-Phi drive.
    !
    ! For an electron and an ion with equal v_T, nu, |omega_c| and lambda_D:
    ! - an E_r drive only (A1 = -Z e E_r / T, A2 = 0) is the E x B frequency, which does not
    !   depend on the charge, so Krook_G1_rho_phi must be equal for both species;
    ! - a temperature-gradient drive only (A1 = -1.5 A2, A2 = T'/T equal for both) is the
    !   diamagnetic frequency, proportional to 1/Z, so G1, G2 and G3 must change sign.
    use KIM_kinds_m, only: dp
    use species_m, only: plasma, species_t, init_electron_species
    use Krook_kernel_plasma_prefacs_m, only: Krook_G1_rho_phi, Krook_G2_rho_phi, &
        Krook_G3_rho_phi

    implicit none

    type(species_t) :: elec, ion
    real(dp), parameter :: a1_ion = 0.11_dp

    allocate(plasma%ks(2), plasma%kp(2))
    plasma%ks = 0.7_dp
    plasma%kp = -0.03_dp

    call init_electron_species(elec)
    ion%Zspec = 1
    call populate(elec, -1.0_dp)
    call populate(ion, 1.0_dp)

    ! E x B drive
    elec%A1 = -a1_ion
    ion%A1 = a1_ion
    elec%A2 = 0.0_dp
    ion%A2 = 0.0_dp
    call require_close(Krook_G1_rho_phi(1, elec), Krook_G1_rho_phi(1, ion), &
        'Krook G1 rho_phi: E x B drive is charge independent')

    ! temperature-gradient drive
    elec%A2 = -0.04_dp
    ion%A2 = -0.04_dp
    elec%A1 = -1.5_dp * elec%A2
    ion%A1 = -1.5_dp * ion%A2
    call require_close(Krook_G1_rho_phi(1, elec), -Krook_G1_rho_phi(1, ion), &
        'Krook G1 rho_phi: diamagnetic drive changes sign with the charge')
    call require_close(Krook_G2_rho_phi(1, elec), -Krook_G2_rho_phi(1, ion), &
        'Krook G2 rho_phi: diamagnetic drive changes sign with the charge')
    call require_close(Krook_G3_rho_phi(1, elec), -Krook_G3_rho_phi(1, ion), &
        'Krook G3 rho_phi: diamagnetic drive changes sign with the charge')

    print *, 'Krook charge-sign tests PASSED'

contains

    subroutine populate(spec, sign_charge)
        type(species_t), intent(inout) :: spec
        real(dp), intent(in) :: sign_charge

        allocate(spec%A1(2), spec%A2(2), spec%rho_L(2), spec%z0(2), spec%omega_c(2))
        allocate(spec%vT(2), spec%lambda_D(2))
        spec%vT = 3.0_dp
        spec%omega_c = sign_charge * 7.0_dp
        spec%rho_L = abs(spec%vT / spec%omega_c)
        spec%lambda_D = 2.0_dp
        spec%z0 = cmplx(0.4_dp, 0.3_dp, dp)
    end subroutine populate

    subroutine require_close(got, want, label)
        complex(dp), intent(in) :: got, want
        character(*), intent(in) :: label
        real(dp) :: error

        error = abs(got - want) / max(abs(want), tiny(1.0_dp))
        if (error > 1.0e-12_dp) then
            print *, 'FAIL: ', label
            print *, '  got:  ', got
            print *, '  want: ', want
            error stop 'Krook charge-sign mismatch'
        end if
    end subroutine require_close

end program test_krook_charge_sign

module poloidal_rotation_m
    !! Neoclassical poloidal rotation in the radial force balance.
    !!
    !! Markl et al., Nucl. Fusion 63 (2023) 126007, eq. (26):
    !!     E0r = 1/(e_i n_i) d(n_i T_i)/dr + sqrt(g) B0^theta/c (V^phi - q V^theta),
    !!     V^theta = c k B0_phi dT_i/dr / (e_i sqrt(g) <B0^2>),
    !! with the neoclassical coefficient k (NEO-2). QL-Balance carries the poloidal
    !! velocity as V_pol = r V^theta (input profile Vth, cm/s) on the boundary grid.
    !! The equilibrium is fixed, so k and the geometric factor are constant in time
    !! and V_pol is proportional to dT_i/dr:
    !!     V_pol(r, t) = C(r) dT_i/dr(r, t),   C = V_pol,input / dT_i/dr(initial state).
    !! C encodes k from the input Vth (cylinder: k = C e B0^2 / (c B0z), see
    !! rmp_integral_ion_tensor_kamel/scripts/neoclassical_k.py). It is set once, from
    !! the (unsmoothed) ion temperature gradient of the first state the code
    !! evaluates. V_pol is evaluated as V_pol,ref + C (dT_i/dr - dT_i/dr,ref), the
    !! same function, so that the reference state gives the input bit for bit (C dT_i/dr
    !! alone differs from it in the last bits, which KiLCA amplifies to ~1e-7).
    !! Where |dT_i/dr| at the reference state is at most gradient_floor times its maximum
    !! over the grid, V_pol / (dT_i/dr) is not a reliable estimate of C (two independently
    !! interpolated profiles near a zero crossing): there C = 0, so V_pol stays at the
    !! reference value. This bounds C by |V_pol,ref| / (gradient_floor max|dT_i/dr|) and keeps
    !! E0r unchanged at t = 0.
    !! Restart: C is formed from the restart state's stored Vth and T_i; since the
    !! stored Vth is the evolved C dT_i/dr, this recovers C up to the change of
    !! dT_i/dr within one step. A restart from output written with a fixed Vth
    !! uses that Vth as reference instead.
    use QLBalance_kinds, only: dp
    implicit none
    private
    public :: init_poloidal_rotation_coefficient, poloidal_velocity, &
              poloidal_rotation_ready, poloidal_rotation_coefficient, &
              reset_poloidal_rotation

    real(dp), parameter :: gradient_floor = 1.0e-2_dp  !! relative to max|dT_i/dr|
    real(dp), allocatable, save :: coef(:)  !! C = V_pol / (dT_i/dr) [cm/s per (erg/cm)]
    real(dp), allocatable, save :: vpol_ref(:)  !! V_pol at the reference state [cm/s]
    real(dp), allocatable, save :: dTi_dr_ref(:)  !! dT_i/dr at the reference state [erg/cm]

contains

    subroutine init_poloidal_rotation_coefficient(vpol, dTi_dr)
        !! Set C from a reference V_pol profile and dT_i/dr [erg/cm] on the same grid.
        real(dp), intent(in) :: vpol(:), dTi_dr(:)
        real(dp) :: threshold
        if (size(vpol) /= size(dTi_dr)) &
            error stop 'init_poloidal_rotation_coefficient: size mismatch'
        call reset_poloidal_rotation()
        vpol_ref = vpol
        dTi_dr_ref = dTi_dr
        threshold = gradient_floor*maxval(abs(dTi_dr))
        allocate (coef(size(dTi_dr)))
        where (abs(dTi_dr) > threshold)
            coef = vpol / dTi_dr
        elsewhere
            coef = 0.0_dp
        end where
    end subroutine init_poloidal_rotation_coefficient

    logical function poloidal_rotation_ready()
        poloidal_rotation_ready = allocated(coef)
    end function poloidal_rotation_ready

    function poloidal_velocity(dTi_dr) result(vpol)
        !! V_pol = C dT_i/dr on the grid of C (the reference V_pol where C = 0).
        real(dp), intent(in) :: dTi_dr(:)
        real(dp) :: vpol(size(dTi_dr))
        if (.not. allocated(coef)) error stop 'poloidal_velocity: coefficient not initialised'
        if (size(dTi_dr) /= size(coef)) error stop 'poloidal_velocity: size mismatch'
        vpol = vpol_ref + coef * (dTi_dr - dTi_dr_ref)
    end function poloidal_velocity

    function poloidal_rotation_coefficient() result(c)
        real(dp), allocatable :: c(:)
        if (.not. allocated(coef)) error stop 'poloidal_rotation_coefficient: not initialised'
        c = coef
    end function poloidal_rotation_coefficient

    subroutine reset_poloidal_rotation()
        !! Forget C (tests; a new run initialises it again).
        if (allocated(coef)) deallocate (coef)
        if (allocated(vpol_ref)) deallocate (vpol_ref)
        if (allocated(dTi_dr_ref)) deallocate (dTi_dr_ref)
    end subroutine reset_poloidal_rotation

end module poloidal_rotation_m

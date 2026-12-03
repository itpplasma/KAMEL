module config_m

    use KIM_kinds_m, only: dp

    implicit none

    ! KIM_CONFIG namelist variables
    integer :: number_of_ion_species ! number of ion species
    logical :: read_species_from_namelist ! read species from namelist or use deuterium plasma
    character(100) :: type_of_run
    character(100) :: collision_model ! type of collision model
    character(20) :: ion_collision_model = 'FokkerPlanck' ! FokkerPlanck or collisionless Krook/Hamiltonian
    real(dp) :: collisionless_kpar_epsilon = -1.0_dp ! causal +i epsilon pole [1/cm]; required for collisionless ions
    real(dp) :: ion_fp_collision_scale = 1.0_dp ! multiplier applied only to computed FP ion collision frequencies
    integer :: artificial_debye_case
    logical :: turn_off_ions ! if true, only the first species (electrons) is considered in calculations
    logical :: turn_off_electrons
    character(100) :: plasma_type ! type of plasma ('H' for hydrogen, 'D' for deuterium)
    integer, parameter :: IFUNC_MODEL_INHERIT = -1
    integer, parameter :: IFUNC_MODEL_NUMBER = 0
    integer, parameter :: IFUNC_MODEL_ENERGY = 1
    integer, parameter :: IFUNC_MODEL_MOMENTUM = 2
    integer, parameter :: IFUNC_MODEL_ENERGY_MOMENTUM = 3
    ! KiLCA-compatible per-species conservation models: 0=N, 1=N+E,
    ! 2=N+P_parallel, 3=N+E+P_parallel. The -1 default inherits the legacy
    ! boole_energy_conservation setting.
    integer :: electron_ifunc_conservation_model = IFUNC_MODEL_INHERIT
    integer :: ion_ifunc_conservation_model = IFUNC_MODEL_INHERIT
    integer :: resolved_electron_ifunc_conservation_model = IFUNC_MODEL_ENERGY
    integer :: resolved_ion_ifunc_conservation_model = IFUNC_MODEL_ENERGY
    ! Diagnostic control for the ion thermodynamic-force terms. This changes
    ! only A1i/A2i; the physical Ti profile and all quantities derived from it
    ! remain unchanged.
    character(24) :: ion_temperature_gradient_model = 'full'
    ! Deprecated compatibility setting. It is consulted only when a species'
    ! integer conservation model is left at IFUNC_MODEL_INHERIT.
    logical :: boole_energy_conservation = .true.

    ! WKB_DISPERSION namelist variables
    character(20) :: WKB_dispersion_mode = 'KIM'      ! 'KIM' (full Bessel) or 'FLRE' (finite Larmor radius)
    character(20) :: WKB_dispersion_solver = 'Muller' ! 'Muller'
    logical :: WKB_solve_for_kr_squared = .false.     ! If true, solve for kr^2; if false, solve for kr
    integer :: WKB_max_tracked_branches = 4           ! Max branches for per-branch root tracking
    real(dp) :: WKB_branch_search_halfwidth = 1.5_dp  ! Search window half-width for tracking
    real(dp) :: WKB_broad_search_halfwidth = 5.0_dp   ! Broad search window half-width
    integer :: WKB_broad_search_interval = 0          ! Run broad search every N points (0=only at start)
    real(dp) :: WKB_root_tolerance = 1.0d-6           ! |f(z)| tolerance for valid roots
    logical :: WKB_verbose = .false.                  ! Verbose dispersion solver output
    logical :: WKB_use_initial_root = .false.         ! Seed the first Muller point explicitly
    real(dp) :: WKB_initial_root_real = 0.0_dp        ! Real part of initial root (kr or kr^2)
    real(dp) :: WKB_initial_root_imag = 0.0_dp        ! Imaginary part of initial root (kr or kr^2)
    character(256) :: WKB_initial_root_profile = ''   ! Optional r, Re(root), Im(root) seed profile

    ! KIM_PERIODIC namelist variables (forced-periodicity electrostatic run-type).
    ! Window half-widths and Fourier cutoff are set in units of the resonant-
    ! surface Larmor radius rho_L(rm): dx_asis = scale*rho_L, dx_tr = scale*rho_L,
    ! k_max = scale/rho_L. Defaults apply when the &KIM_PERIODIC group is absent.
    real(dp), parameter :: periodic_dr_asis_scale_default = 5.0_dp
    real(dp), parameter :: periodic_dr_tr_scale_default = 10.0_dp
    real(dp), parameter :: periodic_kmax_scale_default = 5.0_dp
    integer, parameter :: periodic_n_rg_default = 96
    real(dp) :: periodic_dr_asis_scale = periodic_dr_asis_scale_default
    real(dp) :: periodic_dr_tr_scale = periodic_dr_tr_scale_default
    real(dp) :: periodic_kmax_scale = periodic_kmax_scale_default
    integer :: periodic_n_rg = periodic_n_rg_default
    ! Assemble and reconstruct the expensive periodic radial-current response.
    ! Keep disabled by default for field/diagnostic-only periodic runs.
    logical :: periodic_calculate_radial_current = .false.
    ! Assemble and return the periodic ion diffusion tensor. Keep disabled by
    ! default; QL-Balance explicitly enables it for coupled transport.
    logical :: periodic_calculate_ion_tensor = .false.
    ! Solve Ampere's law inside the period (Br varies across the layer). The
    ! k_r = 0 amplitude psi = Br_boundary/(i ks(r_res)) is prescribed by
    ! periodic_em_psi_definition ('extrapolated' or 'resonance').
    logical :: periodic_electromagnetic = .false.
    character(len=16) :: periodic_em_psi_definition = 'extrapolated'
    ! Two-condition matching to the cylindrical outer region (requires
    ! periodic_electromagnetic and the 'extrapolated' psi): the k_r = 0
    ! amplitude AND the odd outer slope (coil-driven, fully shielded part plus
    ! the one-sided Delta') are imposed. periodic_outer_target_current is the
    ! toroidal target current I (c = 1 units, as QL-Balance I_par_toroidal; set
    ! by QL-Balance before each solve); periodic_outer_wall_radius <= 0: no wall.
    logical :: periodic_outer_slope = .false.
    real(dp) :: periodic_outer_target_current = -1.0_dp
    real(dp) :: periodic_outer_wall_radius = -1.0_dp
    ! Order p of the exponential filter sigma_m = exp(-alpha (|m|/M)^p) applied
    ! to the Fourier coefficients when the periodic solution is reconstructed in
    ! r (0 = no filter). It removes the Gibbs ringing of the truncated series;
    ! the solve and the Fourier-space ion tensor are unchanged.
    integer :: periodic_filter_order = 0
    ! Radial-field profile driving the periodic solver (columns r [cm], Re Br, Im Br [G]);
    ! empty = constant drive Br_boundary_re + i Br_boundary_im over the window.
    character(len=1024) :: periodic_br_profile_file = ''
    ! Reproduce the global FEM kernel approximations for direct comparisons:
    ! drop k_s^2 from Bessel arguments and take electrons in the zero-FLR limit.
    ! The forced-periodic solver uses its full Fourier kernel by default.
    logical :: periodic_match_global_kernel_approximations = .false.
    complex(dp) :: periodic_Bparallel_ratio = (0.0_dp, 0.0_dp)

    ! KIM_FLR2 namelist variables. These switches only select terms in the
    ! imported FLR2 response; all profiles and susceptibilities come from KIM.
    logical :: flr2_electron_flr = .true.
    logical :: flr2_ion_flr = .true.
    logical :: flr2_electron_potential = .true.
    logical :: flr2_ion_potential = .true.
    logical :: flr2_electron_current = .true.
    logical :: flr2_ion_current = .true.
    logical :: flr2_include_potential_in_current = .true.

    ! KIM_IO namelist variables
    character(256) :: profile_location ! path to profile directory
    character(256) :: output_path         ! path to output directory
    character(256) :: dispersion_output_path  ! path to dispersion output subdirectory
    character(256) :: h5_out_file ! file name of the hdf5 output file
    logical :: hdf5_input, hdf5_output
    integer :: log_level = 3         ! maps to LVL_INFO
    integer :: data_verbosity = 1    ! standard output
    logical :: calculate_asymptotics ! enable/disable asymptotic calculations
    ! Write kim_diagnostics.dat (dqle22, Ipar, Ipar_e) regardless of
    ! hdf5_output; this flat file is the scan driver's interface.
    logical :: write_diagnostics_dat = .false.

    character(256) :: nml_config_path = "./KIM_config.nml" ! path to the namelist file

    logical :: profiles_in_memory = .false.  ! When true, skip file-based profile reading

    logical :: rescale_density
    real(dp) :: number_density_rescale
    real(dp) :: ion_flr_scale_factor
    real(dp) :: collision_frequency_scale = 1.0_dp

    ! KIM_PROFILES namelist variables
    character(20) :: coord_type = 'auto'           ! 'auto', 'sqrt_psiN', or 'r_eff'
    character(256) :: input_profile_dir = './'     ! Directory for raw input profiles
    character(256) :: equil_file = ''              ! Path to equil_r_q_psi.dat (empty = compute from geqdsk)
    character(256) :: geqdsk_file = ''             ! Path to GEQDSK g-file for equilibrium calculation

    ! Input profile filenames (for sqrt_psiN coordinate input)
    character(256) :: n_input_file = 'n_of_psiN.dat'
    character(256) :: Te_input_file = 'Te_of_psiN.dat'
    character(256) :: Ti_input_file = 'Ti_of_psiN.dat'
    character(256) :: Vz_input_file = 'Vz_of_psiN.dat'

    ! Output profile filenames (in profile_location)
    character(256) :: n_file = 'n.dat'
    character(256) :: Te_file = 'Te.dat'
    character(256) :: Ti_file = 'Ti.dat'
    character(256) :: Vz_file = 'Vz.dat'
    character(256) :: Er_file = 'Er.dat'
    character(256) :: q_file = 'q.dat'

    ! Optional flux-surface geometry from a host code (see host_geometry_m).
    ! Empty keeps KIM's screw-pinch B0, k_parallel, k_s and a unit radial metric.
    ! A relative path is taken relative to profile_location.
    character(256) :: geometry_file = ''

contains

    pure logical function ifunc_model_is_valid(model)

        integer, intent(in) :: model

        ifunc_model_is_valid = model >= IFUNC_MODEL_INHERIT &
            .and. model <= IFUNC_MODEL_ENERGY_MOMENTUM

    end function ifunc_model_is_valid

    pure logical function ion_temperature_gradient_model_is_valid(model)

        character(*), intent(in) :: model

        select case (trim(model))
        case ('full', 'zero_A2', 'zero_Tprime')
            ion_temperature_gradient_model_is_valid = .true.
        case default
            ion_temperature_gradient_model_is_valid = .false.
        end select

    end function ion_temperature_gradient_model_is_valid

    pure subroutine temperature_gradient_force_terms(species_index, model, &
            normalized_gradient, a1_temperature, a2)

        integer, intent(in) :: species_index
        character(*), intent(in) :: model
        real(dp), intent(in) :: normalized_gradient
        real(dp), intent(out) :: a1_temperature, a2

        a1_temperature = -1.5_dp * normalized_gradient
        a2 = normalized_gradient

        if (species_index > 0) then
            select case (trim(model))
            case ('zero_A2')
                a2 = 0.0_dp
            case ('zero_Tprime')
                a1_temperature = 0.0_dp
                a2 = 0.0_dp
            case default
                continue
            end select
        end if

    end subroutine temperature_gradient_force_terms

    pure integer function resolve_ifunc_model(model, legacy_energy_conservation)

        integer, intent(in) :: model
        logical, intent(in) :: legacy_energy_conservation

        if (model == IFUNC_MODEL_INHERIT) then
            resolve_ifunc_model = merge(IFUNC_MODEL_ENERGY, IFUNC_MODEL_NUMBER, &
                legacy_energy_conservation)
        else
            resolve_ifunc_model = model
        end if

    end function resolve_ifunc_model

    pure function ifunc_model_name(model) result(name)

        integer, intent(in) :: model
        character(len=16) :: name

        select case (model)
        case (IFUNC_MODEL_NUMBER)
            name = '0 (N)'
        case (IFUNC_MODEL_ENERGY)
            name = '1 (N+E)'
        case (IFUNC_MODEL_MOMENTUM)
            name = '2 (N+P)'
        case (IFUNC_MODEL_ENERGY_MOMENTUM)
            name = '3 (N+E+P)'
        case (IFUNC_MODEL_INHERIT)
            name = '-1 (inherit)'
        case default
            name = 'invalid'
        end select

    end function ifunc_model_name

    integer function ifunc_model_for_species(species_index)

        integer, intent(in) :: species_index

        if (species_index == 0) then
            ifunc_model_for_species = resolved_electron_ifunc_conservation_model
        else
            ifunc_model_for_species = resolved_ion_ifunc_conservation_model
        end if

    end function ifunc_model_for_species

    logical function ifunc_model_conserves_energy(species_index) result(conserves)
        ! Models 1 and 3 restore energy; then I03 = I21 analytically.

        integer, intent(in) :: species_index

        select case (ifunc_model_for_species(species_index))
        case (IFUNC_MODEL_ENERGY, IFUNC_MODEL_ENERGY_MOMENTUM)
            conserves = .true.
        case default
            conserves = .false.
        end select

    end function ifunc_model_conserves_energy

end module config_m

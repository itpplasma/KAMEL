subroutine kim_read_config

    use config_m
    use constants_m
    use setup_m
    use grid_m
    use poisson_solver_m, only: solve_poisson
    use config_display_m, only: display_kim_configuration
    use logger_m, only: set_log_level
    use getIfunc_config_m, only: getIfunc_boole_energy_conservation => boole_energy_conservation

    implicit none

    character(len=256), dimension(:), allocatable :: args
    character(len=512) :: periodic_iomsg
    integer :: ix, num_args
    logical :: ex, periodic_group_present

    namelist /KIM_CONFIG/ number_of_ion_species, artificial_debye_case, &
                        type_of_run, collision_model, read_species_from_namelist, &
                        ion_collision_model, collisionless_kpar_epsilon, ion_fp_collision_scale, &
                        turn_off_ions, turn_off_electrons, plasma_type, rescale_density, &
                        number_density_rescale, ion_flr_scale_factor, &
                        collision_frequency_scale, boole_energy_conservation, &
                        electron_ifunc_conservation_model, ion_ifunc_conservation_model, &
                        ion_temperature_gradient_model

    namelist /WKB_DISPERSION/ WKB_dispersion_mode, WKB_dispersion_solver, &
                        WKB_solve_for_kr_squared, &
                        WKB_max_tracked_branches, WKB_branch_search_halfwidth, &
                        WKB_broad_search_halfwidth, WKB_broad_search_interval, &
                        WKB_root_tolerance, WKB_verbose, WKB_use_initial_root, &
                        WKB_initial_root_real, WKB_initial_root_imag, &
                        WKB_initial_root_profile

    namelist /KIM_IO/ profile_location, hdf5_input, hdf5_output, &
                        log_level, data_verbosity, output_path, calculate_asymptotics, &
                        h5_out_file, write_diagnostics_dat

    namelist /KIM_SETUP/ btor, R0, m_mode, n_mode, omega, spline_base, &
                        type_br_field, collisions_off, set_profiles_constant, bc_type, mphi_max, &
                        Br_boundary_re, Br_boundary_im

    namelist /KIM_GRID/ grid_spacing_rg, grid_spacing_xl, l_space_dim, theta_integration, &
                        theta_integration_method, &
                        rg_space_dim, &
                        Larmor_skip_factor, gauss_int_nodes_Ntheta, gauss_int_nodes_Nx, gauss_int_nodes_Nxp, &
                        r_plas, r_min, width_res, ampl_res, hrmax_scaling, &
                        rkf45_atol, rkf45_rtol, kernel_taper_skip_threshold, &
                        quadpack_algorithm, quadpack_key, quadpack_limit, &
                        quadpack_epsabs, quadpack_epsrel, quadpack_use_u_substitution

    namelist /KIM_PROFILES/ coord_type, input_profile_dir, equil_file, geqdsk_file, &
                        n_input_file, Te_input_file, Ti_input_file, Vz_input_file, &
                        n_file, Te_file, Ti_file, Vz_file, Er_file, q_file, geometry_file

    ! Optional group for the forced-periodicity electrostatic run-type. Read
    ! separately (iostat-guarded, below) so config files without it still parse.
    namelist /KIM_PERIODIC/ periodic_dr_asis_scale, periodic_dr_tr_scale, &
                        periodic_kmax_scale, periodic_n_rg, &
                        periodic_match_global_kernel_approximations, periodic_Bparallel_ratio, &
                        periodic_calculate_radial_current, periodic_calculate_ion_tensor, &
                        periodic_electromagnetic, periodic_em_psi_definition, &
                        periodic_outer_slope, periodic_outer_target_current, &
                        periodic_outer_wall_radius, periodic_filter_order, &
                        periodic_br_profile_file

    namelist /KIM_FLR2/ flr2_electron_flr, flr2_ion_flr, &
                        flr2_electron_potential, flr2_ion_potential, &
                        flr2_electron_current, flr2_ion_current, &
                        flr2_include_potential_in_current

    integer :: flr2_iostat, periodic_iostat

    num_args = command_argument_count()
    if (num_args > 1) then
        write(*,*) 'Too many arguments'
        stop
    else if (num_args == 1) then
        allocate(args(num_args))  ! I've omitted checking the return status of the allocation
        do ix = 1, num_args
            call get_command_argument(ix,args(ix))
            print *, 'Argument ', ix, ': ', args(ix)
        end do
        nml_config_path = trim(args(1))
        write(*,*) 'Namelist path provided: ', nml_config_path
    end if

    electron_ifunc_conservation_model = IFUNC_MODEL_INHERIT
    ion_ifunc_conservation_model = IFUNC_MODEL_INHERIT
    ion_temperature_gradient_model = 'full'
    boole_energy_conservation = .true.

    open(unit = 77, file = trim(nml_config_path))
    read(unit = 77, nml = KIM_CONFIG)
    read(unit = 77, nml = WKB_DISPERSION)
    read(unit = 77, nml = KIM_IO)
    read(unit = 77, nml = KIM_SETUP)
    read(unit = 77, nml = KIM_GRID)
    ! geometry_file is optional: reset it so a solver handle cannot inherit
    ! a previous configuration's host geometry.
    geometry_file = ''
    read(unit = 77, nml = KIM_PROFILES)

    ! Optional KIM_PERIODIC group: reset module state before every read so an
    ! omitted group cannot inherit values from a preceding solver handle.
    periodic_dr_asis_scale = periodic_dr_asis_scale_default
    periodic_dr_tr_scale = periodic_dr_tr_scale_default
    periodic_kmax_scale = periodic_kmax_scale_default
    periodic_n_rg = periodic_n_rg_default
    periodic_match_global_kernel_approximations = .false.
    periodic_Bparallel_ratio = (0.0_dp, 0.0_dp)
    periodic_calculate_radial_current = .false.
    periodic_calculate_ion_tensor = .false.
    periodic_electromagnetic = .false.
    periodic_em_psi_definition = 'extrapolated'
    periodic_outer_slope = .false.
    periodic_outer_target_current = -1.0_dp
    periodic_outer_wall_radius = -1.0_dp
    periodic_filter_order = 0
    periodic_br_profile_file = ''
    periodic_group_present = namelist_header_present(77, 'KIM_PERIODIC')
    periodic_iomsg = ''
    rewind(unit = 77)
    read(unit = 77, nml = KIM_PERIODIC, iostat = periodic_iostat, &
         iomsg = periodic_iomsg)
    if ((periodic_group_present .and. periodic_iostat /= 0) .or. &
            (.not. periodic_group_present .and. periodic_iostat > 0)) then
        write(*,*) 'Error reading KIM_PERIODIC namelist: ', trim(periodic_iomsg)
        error stop 'Malformed KIM_PERIODIC namelist'
    end if
    if (trim(periodic_em_psi_definition) /= 'extrapolated' .and. &
            trim(periodic_em_psi_definition) /= 'resonance') then
        write(*,*) 'Invalid periodic_em_psi_definition: ', trim(periodic_em_psi_definition)
        error stop 'periodic_em_psi_definition must be extrapolated or resonance'
    end if
    if (periodic_outer_slope .and. (.not. periodic_electromagnetic .or. &
            trim(periodic_em_psi_definition) /= 'extrapolated')) then
        error stop 'periodic_outer_slope requires periodic_electromagnetic and extrapolated psi'
    end if
    if (periodic_filter_order < 0) then
        write(*,*) 'Invalid periodic_filter_order: ', periodic_filter_order
        error stop 'periodic_filter_order must be 0 (off) or a positive filter order'
    end if

    ! Optional standalone-FLR2 term switches. KIM's background and shared
    ! susceptibility settings remain controlled by the existing groups.
    flr2_electron_flr = .true.
    flr2_ion_flr = .true.
    flr2_electron_potential = .true.
    flr2_ion_potential = .true.
    flr2_electron_current = .true.
    flr2_ion_current = .true.
    flr2_include_potential_in_current = .true.
    rewind(unit = 77)
    read(unit = 77, nml = KIM_FLR2, iostat = flr2_iostat)

    close(unit = 77)

    if (.not. ifunc_model_is_valid(electron_ifunc_conservation_model)) then
        write(*,*) 'Invalid electron_ifunc_conservation_model: ', &
            electron_ifunc_conservation_model
        error stop 'I-function conservation models must be -1, 0, 1, 2, or 3'
    end if
    if (.not. ifunc_model_is_valid(ion_ifunc_conservation_model)) then
        write(*,*) 'Invalid ion_ifunc_conservation_model: ', ion_ifunc_conservation_model
        error stop 'I-function conservation models must be -1, 0, 1, 2, or 3'
    end if
    if (.not. ion_temperature_gradient_model_is_valid( &
            ion_temperature_gradient_model)) then
        write(*,*) 'Invalid ion_temperature_gradient_model: ', &
            trim(ion_temperature_gradient_model)
        error stop 'ion_temperature_gradient_model must be full, zero_A2, or zero_Tprime'
    end if
    ! A weight of 1 or more gives a zero Larmor band (log(1/tau) <= 0), so the
    ! global kernels would silently keep only the diagonal neighbours.
    if (.not. (kernel_taper_skip_threshold > 0.0d0 .and. kernel_taper_skip_threshold < 1.0d0)) then
        write(*,*) 'Invalid kernel_taper_skip_threshold: ', kernel_taper_skip_threshold
        error stop 'kernel_taper_skip_threshold is a taper weight and must lie in (0, 1)'
    end if

    resolved_electron_ifunc_conservation_model = resolve_ifunc_model( &
        electron_ifunc_conservation_model, boole_energy_conservation)
    resolved_ion_ifunc_conservation_model = resolve_ifunc_model( &
        ion_ifunc_conservation_model, boole_energy_conservation)

    ! Preserve the legacy wrapper for standalone QL-Balance callers.
    getIfunc_boole_energy_conservation = boole_energy_conservation

    call set_log_level(log_level)

    ! Map single-switch theta_integration to adaptive backend; allow users to omit theta_integration_method
    select case (trim(theta_integration))
    case ('RKF45')
        theta_integration_method = 'RKF45'
    case ('QUADPACK')
        theta_integration_method = 'QUADPACK'
    case ('GaussLegendre')
        ! fixed path; method unused
    case default
        write(*,*) 'Error: Unknown theta_integration: ', trim(theta_integration)
        stop
    end select

    ! Validate QUADPACK algorithm selection (finite-interval theta integrals)
    if (trim(theta_integration_method) == 'QUADPACK') then
        if (.not. (trim(quadpack_algorithm) == 'QAG' .or. trim(quadpack_algorithm) == 'QAGS')) then
            write(*,*) 'Error: QUADPACK algorithm must be QAG or QAGS for finite theta integrals. Got: ', trim(quadpack_algorithm)
            stop
        end if
    end if

    if (collisions_off .and. collision_model == "FokkerPlanck") then
        write(*,*) 'Error: collision_model is set to "FokkerPlanck" but collisions_off is true.'
        write(*,*) 'Please set collisions_off to false or change collision_model.'
        stop
    end if

    if (ion_fp_collision_scale <= 0.0_dp) then
        error stop 'ion_fp_collision_scale must be > 0 for FP collision kernels'
    end if

    ! Only the P1 hat basis is implemented; the electron kernel rejects
    ! anything else, but only after setup.
    if (spline_base /= 1) then
        error stop 'spline_base must be 1: only the P1 hat basis is implemented'
    end if

    select case (trim(ion_collision_model))
    case ('FokkerPlanck')
        continue
    case ('collisionless')
        if (trim(collision_model) /= 'FokkerPlanck') then
            error stop 'ion_collision_model=collisionless requires collision_model=FokkerPlanck'
        end if
        if (trim(theta_integration) /= 'GaussLegendre') then
            error stop 'ion_collision_model=collisionless currently requires GaussLegendre integration'
        end if
        if (collisionless_kpar_epsilon <= 0.0_dp) then
            error stop 'ion_collision_model=collisionless requires collisionless_kpar_epsilon > 0 [1/cm]'
        end if
    case default
        error stop 'ion_collision_model must be FokkerPlanck or collisionless'
    end select

    if (collision_frequency_scale <= 0.0_dp) then
        write(*,*) 'Error: collision_frequency_scale must be positive. Got: ', collision_frequency_scale
        stop
    end if

    write(output_path, '(A,A,I0,A,I0,A)') trim(output_path), '/m', m_mode, '_n', n_mode, '/'
    inquire(file=trim(output_path), exist=ex)
    if (.not. ex) then
        call system('mkdir -p '//trim(output_path))
    end if

    ! Set dispersion output path (subdirectory of output_path)
    dispersion_output_path = trim(output_path)//'dispersion/'

    ! Display formatted configuration
    call display_kim_configuration()

contains

    logical function namelist_header_present(unit_number, group_name) result(found)
        integer, intent(in) :: unit_number
        character(*), intent(in) :: group_name
        character(len=1024) :: line, upper_line
        character(len=64) :: upper_group
        integer :: header_length, read_status

        found = .false.
        upper_group = ascii_upper(trim(group_name))
        header_length = 1 + len_trim(upper_group)
        rewind(unit_number)
        do
            read(unit_number, '(A)', iostat=read_status) line
            if (read_status /= 0) exit
            upper_line = adjustl(ascii_upper(line))
            if (len_trim(upper_line) < header_length) cycle
            if (upper_line(1:1) /= '&' .and. upper_line(1:1) /= '$') cycle
            if (upper_line(2:header_length) /= &
                    upper_group(1:header_length - 1)) cycle
            if (len_trim(upper_line) == header_length) then
                found = .true.
                return
            end if
            if (index(' '//achar(9)//',/!', &
                    upper_line(header_length + 1:header_length + 1)) > 0) then
                found = .true.
                return
            end if
        end do
    end function namelist_header_present

    pure function ascii_upper(input) result(output)
        character(*), intent(in) :: input
        character(len=len(input)) :: output
        integer :: code, i

        output = input
        do i = 1, len(input)
            code = iachar(output(i:i))
            if (code >= iachar('a') .and. code <= iachar('z')) then
                output(i:i) = achar(code - iachar('a') + iachar('A'))
            end if
        end do
    end function ascii_upper

end subroutine kim_read_config

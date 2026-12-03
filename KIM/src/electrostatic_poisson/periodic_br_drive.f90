module periodic_br_drive_m
    !> Radial-field drive of the forced-periodicity solver given as a profile Br(r).
    !>
    !> The constant drive (type_br_field = 12) has the Fourier coefficients
    !> Br_m = Br_const * delta_{m,0}. A host code (MEPHIT) that resolves the outer
    !> solution can instead pass its own Br(r) across the window. The profile is
    !> periodized with the same make_periodic localizer as the plasma profiles
    !> (as-is core of half-width dx_asis, transition bands of width dx_tr) and
    !> transformed with the convention of reconstruct_delta_phi,
    !>
    !>   Br(r) = sum_{m=-M}^{M} Br_m exp(i k_m r),   k_m = 2 pi m / L,
    !>   Br_m  = (1/N) sum_j Br(r_j) exp(-i k_m r_j)  on the N window nodes r_j.
    !>
    !> Profile file: three columns r [cm], Re Br [G], Im Br [G], increasing r,
    !> '#' comment lines. Outside the tabulated range the end values are held.

    use KIM_kinds_m, only: dp
    implicit none
    private

    public :: read_br_profile, br_profile_loaded, periodic_br_nodes, br_spectrum
    public :: set_br_profile

    real(dp), allocatable :: r_tab(:), br_re_tab(:), br_im_tab(:)

contains

    subroutine read_br_profile(path)
        character(len=*), intent(in) :: path
        integer :: unit, ios, n
        character(len=512) :: line
        real(dp) :: values(3)
        real(dp), allocatable :: r(:), re(:), im(:)

        open(newunit=unit, file=trim(path), status='old', action='read', iostat=ios)
        if (ios /= 0) then
            print *, "Error (periodic_br_drive): cannot open ", trim(path)
            error stop "periodic_br_drive: Br profile file not readable"
        end if
        allocate(r(0), re(0), im(0))
        n = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            read(line, *, iostat=ios) values
            if (ios /= 0) error stop "periodic_br_drive: malformed line in Br profile"
            r = [r, values(1)]
            re = [re, values(2)]
            im = [im, values(3)]
            n = n + 1
        end do
        close(unit)
        call set_br_profile(r, re, im)
    end subroutine read_br_profile

    subroutine set_br_profile(r, re, im)
        real(dp), intent(in) :: r(:), re(:), im(:)

        if (size(r) < 2 .or. size(re) /= size(r) .or. size(im) /= size(r)) then
            error stop "periodic_br_drive: Br profile needs >= 2 points of r, Re Br, Im Br"
        end if
        if (any(r(2:) <= r(:size(r) - 1))) then
            error stop "periodic_br_drive: Br profile radii must increase strictly"
        end if
        r_tab = r
        br_re_tab = re
        br_im_tab = im
    end subroutine set_br_profile

    logical function br_profile_loaded()
        br_profile_loaded = allocated(r_tab)
    end function br_profile_loaded

    !> Aperiodic Br(x) for make_periodic: funs = [Re Br, Im Br], linear interpolation.
    subroutine br_aperfuns(nfuns, x, funs)
        integer, intent(in) :: nfuns
        real(dp), intent(in) :: x
        real(dp), intent(out) :: funs(nfuns)
        integer :: i, n
        real(dp) :: t

        n = size(r_tab)
        if (x <= r_tab(1)) then
            funs = [br_re_tab(1), br_im_tab(1)]
        else if (x >= r_tab(n)) then
            funs = [br_re_tab(n), br_im_tab(n)]
        else
            i = count(r_tab <= x)
            t = (x - r_tab(i)) / (r_tab(i + 1) - r_tab(i))
            funs = [(1.0_dp - t) * br_re_tab(i) + t * br_re_tab(i + 1), &
                    (1.0_dp - t) * br_im_tab(i) + t * br_im_tab(i + 1)]
        end if
    end subroutine br_aperfuns

    !> Periodized Br on the window nodes.
    function periodic_br_nodes(rm, dx_asis, dx_tr, r_nodes) result(br)
        use periodization_m, only: make_periodic
        real(dp), intent(in) :: rm, dx_asis, dx_tr, r_nodes(:)
        complex(dp) :: br(size(r_nodes))
        real(dp) :: funs(2)
        integer :: j

        if (.not. br_profile_loaded()) error stop "periodic_br_drive: no Br profile loaded"
        do j = 1, size(r_nodes)
            call make_periodic(br_aperfuns, 2, rm, dx_asis, dx_tr, r_nodes(j), funs)
            br(j) = cmplx(funs(1), funs(2), dp)
        end do
    end function periodic_br_nodes

    !> Fourier coefficients Br_m, m = -M..M at index m + M + 1, of node values on
    !> an L-periodic grid (reconstruct_delta_phi convention).
    function br_spectrum(br_nodes, r_nodes, L, M) result(br_m)
        use constants_m, only: pi
        complex(dp), intent(in) :: br_nodes(:)
        real(dp), intent(in) :: r_nodes(:), L
        integer, intent(in) :: M
        complex(dp) :: br_m(2*M + 1)
        integer :: mm

        if (size(br_nodes) < 2*M + 1) then
            error stop "periodic_br_drive: fewer window nodes than Fourier modes"
        end if
        do mm = -M, M
            br_m(mm + M + 1) = sum(br_nodes * exp(cmplx(0.0_dp, &
                -2.0_dp * pi * real(mm, dp) / L * r_nodes, dp))) / real(size(br_nodes), dp)
        end do
    end function br_spectrum

end module periodic_br_drive_m

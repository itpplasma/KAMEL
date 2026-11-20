!> Contract of the eigenmode region search (kilca_eigmode_region_m):
!> every zero of an analytic function inside the rectangle is returned once,
!> with its multiplicity, and nothing outside the rectangle is reported.
!>
!> f(z) = A exp(z/L) (z - z1)(z - z2)(z - z3)^2 (z - z4)(z - z5)(z - z6)
!> with z1..z4 inside the rectangle (z3 double, z4 at 1e-3 of the width from
!> the right edge) and z5, z6 outside. A = 1e20 checks that the residual
!> tolerance is relative to the function magnitude. The same function runs
!> on a unit box and on a frequency-sized box (L = 1e4), plus a zero-free box.
module region_zeros_test_fn
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

    real(dp), parameter :: amplitude = 1.0e20_dp
    complex(dp), parameter :: unit_zeros(6) = [ &
        (0.3_dp, 0.4_dp), (-0.5_dp, -0.2_dp), (0.1_dp, -0.6_dp), &
        (0.999_dp, 0.2_dp), (1.5_dp, 0.0_dp), (0.0_dp, -1.2_dp)]
    integer, parameter :: unit_mult(6) = [1, 1, 2, 1, 1, 1]
    integer, parameter :: n_inside = 4
    integer :: n_calls = 0

    type :: box_scale_t
        real(dp) :: length = 1.0_dp
    end type box_scale_t

contains

    subroutine analytic_f(z, fz, ctx)
        complex(dp), intent(in) :: z
        complex(dp), intent(out) :: fz
        class(*), intent(in), optional :: ctx
        complex(dp) :: u
        real(dp) :: length
        integer :: k

        length = 1.0_dp
        if (present(ctx)) then
            select type (ctx)
            type is (box_scale_t)
                length = ctx%length
            end select
        end if

        n_calls = n_calls + 1
        u = z/length
        fz = amplitude*exp(u)
        do k = 1, size(unit_zeros)
            fz = fz*(u - unit_zeros(k))**unit_mult(k)
        end do
    end subroutine analytic_f

end module region_zeros_test_fn

program test_eigmode_region_zeros
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use kilca_eigmode_region_m, only: find_region_zeros
    use region_zeros_test_fn, only: analytic_f, box_scale_t, unit_zeros, &
        unit_mult, n_inside, n_calls
    implicit none

    integer :: nfail

    nfail = 0
    call check_box(1.0_dp, nfail)
    call check_box(1.0e4_dp, nfail)
    call check_zero_free_box(nfail)

    if (nfail > 0) then
        write (error_unit, '(i0,a)') nfail, ' region-zeros check(s) failed'
        error stop 1
    end if
    write (*, '(a)') 'PASS'

contains

    subroutine check_box(length, nfail)
        real(dp), intent(in) :: length
        integer, intent(inout) :: nfail

        type(box_scale_t), target :: scale
        complex(dp), allocatable :: zeros(:), fvals(:)
        integer, allocatable :: mult(:)
        integer :: nfound, k, j, hit
        type(fortnum_status_t) :: status
        real(dp) :: tol

        scale%length = length
        n_calls = 0
        call find_region_zeros(analytic_f, scale, cmplx(-length, -length, dp), &
            cmplx(length, length, dp), 1.0e-10_dp, 1.0e-10_dp, 1.0e-12_dp, &
            zeros, fvals, mult, nfound, status)

        write (*, '(a,es9.2,a,i0,a,i0,a,a)') 'box half-width ', length, ': ', nfound, &
            ' zeros, ', n_calls, ' evaluations, status: ', trim(status%msg)
        do k = 1, nfound
            write (*, '(2x,2es24.15,a,i0,a,es10.3)') real(zeros(k)), aimag(zeros(k)), &
                '  mult ', mult(k), '  |f| ', abs(fvals(k))
        end do

        if (status%code /= FORTNUM_OK) then
            call fail(nfail, 'search status not OK: '//trim(status%msg))
        end if
        if (nfound /= n_inside) call fail(nfail, 'wrong number of distinct zeros')

        do j = 1, n_inside
            tol = merge(1.0e-5_dp, 1.0e-8_dp, unit_mult(j) > 1)*length
            hit = 0
            do k = 1, nfound
                if (abs(zeros(k) - unit_zeros(j)*length) <= tol) hit = hit + 1
            end do
            if (hit /= 1) then
                call fail(nfail, 'expected zero not found exactly once')
                cycle
            end if
            do k = 1, nfound
                if (abs(zeros(k) - unit_zeros(j)*length) > tol) cycle
                if (mult(k) /= unit_mult(j)) call fail(nfail, 'wrong multiplicity')
            end do
        end do

        do k = 1, nfound
            if (abs(real(zeros(k))) > length .or. abs(aimag(zeros(k))) > length) &
                call fail(nfail, 'zero reported outside the rectangle')
        end do
    end subroutine check_box

    subroutine check_zero_free_box(nfail)
        integer, intent(inout) :: nfail

        type(box_scale_t), target :: scale
        complex(dp), allocatable :: zeros(:), fvals(:)
        integer, allocatable :: mult(:)
        integer :: nfound
        type(fortnum_status_t) :: status

        call find_region_zeros(analytic_f, scale, (-2.0_dp, 1.0_dp), &
            (-1.0_dp, 2.0_dp), 1.0e-10_dp, 1.0e-10_dp, 1.0e-12_dp, &
            zeros, fvals, mult, nfound, status)
        if (status%code /= FORTNUM_OK) call fail(nfail, 'zero-free box status not OK')
        if (nfound /= 0) call fail(nfail, 'zero-free box reported zeros')
    end subroutine check_zero_free_box

    subroutine fail(nfail, message)
        integer, intent(inout) :: nfail
        character(len=*), intent(in) :: message

        nfail = nfail + 1
        write (error_unit, '(a,a)') 'FAIL: ', message
    end subroutine fail

end program test_eigmode_region_zeros

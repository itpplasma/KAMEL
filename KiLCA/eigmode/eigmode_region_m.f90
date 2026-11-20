!> All zeros of an analytic function inside a rectangle of the complex plane,
!> used by KiLCA's eigenmode search (search_flag = -1, find_eigmodes).
!>
!> Thin adapter over fortnum's complex_region_roots: the zero count of every
!> (sub)rectangle comes from the argument principle, rectangles holding too
!> many zeros are bisected, the zeros of each cell are recovered from the
!> contour moments and polished by Newton, and multiplicities are returned.
!>
!> The adapter makes the search independent of the units of z and f:
!>   - it runs in w = (z - c)/s, with c the rectangle centre and s half its
!>     longer side, because the contour moments sum_k m_k z_k^p behind
!>     complex_region_roots are badly scaled for |z| >> 1 (frequencies in Hz);
!>   - it divides f by the mean |f| at the rectangle corners, so the residual
!>     tolerance is relative and determinants of any magnitude share it;
!>   - the step tolerance on z is max(abs_eps_z, rel_eps_z * max(|ll|, |ur|)).
!> Zeros and multiplicities are invariant under both maps; the returned zeros
!> and function values are mapped back to z and to the unscaled f.
!>
!> rel_eps_f is the relative accuracy of f (a determinant from ODE solutions
!> carries noise at that level). It sets the accepted residual |f|/f_ref at a
!> zero and, in the scaled variable w, the contour options of the
!> single-pass search: the central-difference step of f' is rel_eps_f^(1/3)
!> and the moment tolerance is rel_eps_f^(2/3), the balance of difference
!> noise rel_eps_f/h against truncation h^2. contour_tol is capped at 1e-3 so
!> the zero count (needs an error well below 1/2) stays safe.
module kilca_eigmode_region_m
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_roots_complex, only: complex_root_fn_t, complex_region_roots
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_DOMAIN_ERROR
    implicit none
    private

    public :: find_region_zeros

    type :: normalized_function_t
        procedure(complex_root_fn_t), pointer, nopass :: f => null()
        class(*), pointer :: user_ctx => null()
        complex(dp) :: center = (0.0_dp, 0.0_dp)
        real(dp) :: half_size = 1.0_dp
        real(dp) :: inv_f_ref = 1.0_dp
    end type normalized_function_t

contains

    !> f            analytic function, evaluated as f(z, fz, ctx).
    !> ctx          parameters forwarded unchanged to f.
    !> lower_left, upper_right  rectangle corners.
    !> abs_eps_z, rel_eps_z     Newton step tolerance on z.
    !> rel_eps_f    residual tolerance relative to the corner mean of |f|.
    !> zeros, fvals, mult       distinct zeros, f at them, multiplicities.
    !> nfound       number of distinct zeros returned.
    !> status       FORTNUM_OK, or the failure reported by the region search;
    !>              zeros resolved before a failure are still returned.
    subroutine find_region_zeros(f, ctx, lower_left, upper_right, abs_eps_z, &
            rel_eps_z, rel_eps_f, zeros, fvals, mult, nfound, status)
        procedure(complex_root_fn_t) :: f
        class(*), intent(in), target :: ctx
        complex(dp), intent(in) :: lower_left, upper_right
        real(dp), intent(in) :: abs_eps_z, rel_eps_z, rel_eps_f
        complex(dp), allocatable, intent(out) :: zeros(:), fvals(:)
        integer, allocatable, intent(out) :: mult(:)
        integer, intent(out) :: nfound
        type(fortnum_status_t), intent(out) :: status

        type(normalized_function_t), target :: g
        complex(dp) :: w_lower_left, w_upper_right
        real(dp) :: f_ref, step_tol, fd_step, contour_tol

        nfound = 0
        allocate (zeros(0), fvals(0), mult(0))

        if (real(upper_right) <= real(lower_left) .or. &
            aimag(upper_right) <= aimag(lower_left)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "find_region_zeros: empty rectangle (upper_right must exceed lower_left)")
            return
        end if

        f_ref = corner_mean_magnitude(f, ctx, lower_left, upper_right)
        if (.not. ieee_is_finite(f_ref) .or. f_ref <= 0.0_dp) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "find_region_zeros: f is zero or not finite at the rectangle corners")
            return
        end if

        g%f => f
        g%user_ctx => ctx
        g%center = 0.5_dp*(lower_left + upper_right)
        g%half_size = 0.5_dp*max(real(upper_right) - real(lower_left), &
            aimag(upper_right) - aimag(lower_left))
        g%inv_f_ref = 1.0_dp/f_ref

        w_lower_left = (lower_left - g%center)/g%half_size
        w_upper_right = (upper_right - g%center)/g%half_size
        step_tol = max(abs_eps_z, rel_eps_z*max(abs(lower_left), abs(upper_right))) &
            /g%half_size
        fd_step = rel_eps_f**(1.0_dp/3.0_dp)
        contour_tol = min(rel_eps_f**(2.0_dp/3.0_dp), 1.0e-3_dp)

        call complex_region_roots(evaluate_normalized, w_lower_left, w_upper_right, &
            zeros, fvals, mult, nfound, status, newtonz=step_tol, newtonf=rel_eps_f, &
            ctx=g, contour_tol=contour_tol, fd_step=fd_step)
        zeros = g%center + g%half_size*zeros
        fvals = fvals*f_ref
    end subroutine find_region_zeros

    function corner_mean_magnitude(f, ctx, lower_left, upper_right) result(f_ref)
        procedure(complex_root_fn_t) :: f
        class(*), intent(in) :: ctx
        complex(dp), intent(in) :: lower_left, upper_right
        real(dp) :: f_ref
        complex(dp) :: corner(4), fz
        integer :: k

        corner(1) = lower_left
        corner(2) = cmplx(real(upper_right), aimag(lower_left), dp)
        corner(3) = upper_right
        corner(4) = cmplx(real(lower_left), aimag(upper_right), dp)

        f_ref = 0.0_dp
        do k = 1, size(corner)
            call f(corner(k), fz, ctx)
            f_ref = f_ref + abs(fz)
        end do
        f_ref = f_ref/size(corner)
    end function corner_mean_magnitude

    subroutine evaluate_normalized(w, gw, ctx)
        complex(dp), intent(in) :: w
        complex(dp), intent(out) :: gw
        class(*), intent(in), optional :: ctx

        gw = (0.0_dp, 0.0_dp)
        if (.not. present(ctx)) return
        select type (ctx)
        type is (normalized_function_t)
            call ctx%f(ctx%center + ctx%half_size*w, gw, ctx%user_ctx)
            gw = gw*ctx%inv_f_ref
        end select
    end subroutine evaluate_normalized

end module kilca_eigmode_region_m

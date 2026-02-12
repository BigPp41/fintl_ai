!> Boys function evaluation: F_n(x) = int_0^1 t^{2n} exp(-x*t^2) dt.
!>
!> Uses series expansion for small x and asymptotic form for large x,
!> with stable downward recurrence to fill all orders.
module boys_function
  use precision, only: dp, pi, sqrt_pi
  implicit none
  private
  public :: boys_array

  !> Threshold for switching from series to asymptotic
  real(dp), parameter :: x_switch = 25.0_dp

  !> Number of extra orders for downward recurrence seeding
  integer, parameter :: n_extra = 25

contains

  !> Compute Boys function F_m(x) for m = 0, 1, ..., mmax.
  !>
  !> Result is stored in F(0:mmax).
  subroutine boys_array(x, mmax, F)
    real(dp), intent(in)  :: x
    integer,  intent(in)  :: mmax
    real(dp), intent(out) :: F(0:mmax)

    integer  :: m, n_start
    real(dp) :: F_work(0:mmax + n_extra)

    if (x < 1.0e-14_dp) then
      ! F_m(0) = 1/(2m+1)
      do m = 0, mmax
        F(m) = 1.0_dp / real(2*m + 1, dp)
      end do
      return
    end if

    if (x > x_switch) then
      ! Asymptotic: F_m(x) ~ (2m-1)!! * sqrt(pi) / (2^{m+1} * x^{m+0.5})
      call boys_asymptotic(x, mmax, F)
    else
      ! Series for top order, then downward recurrence
      n_start = mmax + n_extra
      call boys_series(x, n_start, F_work(n_start))
      call boys_downward(x, n_start, F_work)
      F(0:mmax) = F_work(0:mmax)
    end if
  end subroutine boys_array

  !> Series expansion: F_n(x) = sum_{k=0}^inf (-x)^k / (k! * (2n+2k+1))
  subroutine boys_series(x, n, Fn)
    real(dp), intent(in)  :: x
    integer,  intent(in)  :: n
    real(dp), intent(out) :: Fn

    real(dp) :: term, total
    integer  :: k

    total = 1.0_dp / real(2*n + 1, dp)
    term  = 1.0_dp
    do k = 1, 200
      term = term * (-x) / real(k, dp)
      total = total + term / real(2*n + 2*k + 1, dp)
      if (abs(term / real(2*n + 2*k + 1, dp)) < 1.0e-16_dp * abs(total)) exit
    end do
    Fn = total
  end subroutine boys_series

  !> Asymptotic form: F_m(x) ~ (2m-1)!! * sqrt(pi) / (2^{m+1} * x^{m+0.5})
  subroutine boys_asymptotic(x, mmax, F)
    real(dp), intent(in)  :: x
    integer,  intent(in)  :: mmax
    real(dp), intent(out) :: F(0:mmax)

    integer  :: m
    real(dp) :: inv_2x

    ! F_0(x) = sqrt(pi) / (2*sqrt(x)) * erf(sqrt(x))
    ! For large x, erf(sqrt(x)) ~ 1
    F(0) = 0.5_dp * sqrt_pi / sqrt(x)

    if (mmax == 0) return

    ! Upward recurrence is OK from the asymptotic regime
    ! F_{m+1}(x) = [(2m+1)*F_m(x) - exp(-x)] / (2x)
    inv_2x = 0.5_dp / x
    do m = 0, mmax - 1
      F(m+1) = (real(2*m + 1, dp) * F(m) - exp(-x)) * inv_2x
    end do
  end subroutine boys_asymptotic

  !> Stable downward recurrence: F_n(x) = [2x*F_{n+1}(x) + exp(-x)] / (2n+1)
  subroutine boys_downward(x, n_top, F)
    real(dp), intent(in)    :: x
    integer,  intent(in)    :: n_top
    real(dp), intent(inout) :: F(0:n_top)

    integer  :: m
    real(dp) :: expx

    expx = exp(-x)
    do m = n_top - 1, 0, -1
      F(m) = (2.0_dp * x * F(m+1) + expx) / real(2*m + 1, dp)
    end do
  end subroutine boys_downward

end module boys_function

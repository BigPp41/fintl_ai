!> Basis set data structures and utilities.
!>
!> Defines types for shells and primitives, normalization constants,
!> Gaussian product theorem quantities, and multi-index enumeration.
module basis
  use precision, only: dp, pi, max_L, max_cart
  implicit none
  private
  public :: shell_t, gpt_data_t
  public :: normalization_constant, double_factorial
  public :: n_cart, cart_components, shell_pair_gpt
  public :: normalize_shell

  !> Maximum number of primitives per contracted shell
  integer, parameter, public :: max_prim = 20

  !> A contracted Gaussian shell.
  type :: shell_t
    real(dp) :: center(3)                  !< Nuclear centre (A_x, A_y, A_z)
    integer  :: L                          !< Total angular momentum
    integer  :: nprim                      !< Number of primitives
    real(dp) :: exponents(max_prim)        !< Primitive exponents alpha_k
    real(dp) :: coefficients(max_prim)     !< Contraction coefficients d_k
    !< Note: primitive normalization N_k is applied separately
  end type shell_t

  !> Pre-computed Gaussian Product Theorem data for a primitive pair.
  type :: gpt_data_t
    real(dp) :: p_exp          !< Composite exponent: alpha + beta
    real(dp) :: mu             !< Reduced exponent: alpha*beta/p
    real(dp) :: P_center(3)    !< Product centre: (alpha*A + beta*B)/p
    real(dp) :: K_AB           !< Pre-exponential: exp(-mu*|A-B|^2)
    real(dp) :: X_PA(3)        !< P - A
    real(dp) :: X_PB(3)        !< P - B
    real(dp) :: X_AB(3)        !< A - B
    real(dp) :: AB_sq          !< |A - B|^2
  end type gpt_data_t

contains

  !> Number of Cartesian components for angular momentum L: (L+1)(L+2)/2
  pure integer function n_cart(L)
    integer, intent(in) :: L
    n_cart = (L + 1) * (L + 2) / 2
  end function n_cart

  !> Generate all Cartesian multi-indices (ax, ay, az) for a given L.
  !> Output: idx(1:3, 1:n_cart(L)), stored in canonical order.
  !> Canonical order: descending ax, then descending ay.
  !>   L=0: (0,0,0)
  !>   L=1: (1,0,0), (0,1,0), (0,0,1)
  !>   L=2: (2,0,0), (1,1,0), (1,0,1), (0,2,0), (0,1,1), (0,0,2)
  subroutine cart_components(L, idx, ncomp)
    integer, intent(in)  :: L
    integer, intent(out) :: idx(3, max_cart)
    integer, intent(out) :: ncomp

    integer :: ax, ay, az, k

    ncomp = n_cart(L)
    k = 0
    do ax = L, 0, -1
      do ay = L - ax, 0, -1
        az = L - ax - ay
        k = k + 1
        idx(1, k) = ax
        idx(2, k) = ay
        idx(3, k) = az
      end do
    end do
  end subroutine cart_components

  !> Double factorial n!! with (-1)!! = 1 by convention.
  pure real(dp) function double_factorial(n)
    integer, intent(in) :: n
    integer :: i

    double_factorial = 1.0_dp
    if (n <= 0) return
    do i = n, 1, -2
      double_factorial = double_factorial * real(i, dp)
    end do
  end function double_factorial

  !> Normalization constant N(alpha, a) for a primitive Cartesian GTO.
  !>
  !> N(alpha, a) = (2/pi)^{3/4} * (2*alpha)^{(2L+3)/4}
  !>             / sqrt((2*ax-1)!! * (2*ay-1)!! * (2*az-1)!!)
  pure real(dp) function normalization_constant(alpha, ax, ay, az)
    real(dp), intent(in) :: alpha
    integer,  intent(in) :: ax, ay, az

    integer  :: L
    real(dp) :: prefactor, denom

    L = ax + ay + az
    prefactor = (2.0_dp / pi)**0.75_dp * (2.0_dp * alpha)**((2*L + 3) * 0.25_dp)
    denom = sqrt(double_factorial(2*ax - 1) * &
                 double_factorial(2*ay - 1) * &
                 double_factorial(2*az - 1))
    normalization_constant = prefactor / denom
  end function normalization_constant

  !> Compute Gaussian Product Theorem data for a primitive pair.
  pure subroutine shell_pair_gpt(alpha, A, beta, B, gpt)
    real(dp), intent(in)       :: alpha, beta
    real(dp), intent(in)       :: A(3), B(3)
    type(gpt_data_t), intent(out) :: gpt

    gpt%p_exp    = alpha + beta
    gpt%mu       = alpha * beta / gpt%p_exp
    gpt%P_center = (alpha * A + beta * B) / gpt%p_exp
    gpt%X_PA     = gpt%P_center - A
    gpt%X_PB     = gpt%P_center - B
    gpt%X_AB = A - B
    gpt%AB_sq = sum((A - B)**2)
    gpt%K_AB = exp(-gpt%mu * gpt%AB_sq)
  end subroutine shell_pair_gpt

  !> Pre-normalize a shell's contraction coefficients so that
  !> the contracted self-overlap (chi|chi) = 1 for the first
  !> Cartesian component (e.g. s, p_x, d_xx).
  !>
  !> After calling this, overlap_shell_pair will give S_ii = 1
  !> for same-centre shells.
  !>
  !> This modifies shell%coefficients in place.
  subroutine normalize_shell(shell)
    type(shell_t), intent(inout) :: shell

    integer  :: p, q
    real(dp) :: alpha_p, alpha_q, dp_val, dq_val, Np, Nq
    real(dp) :: p_exp, mu, K_AB, S_prim, S_self, norm_factor
    ! Use the first Cartesian component (ax=L, ay=0, az=0)
    integer  :: ax, ay, az

    ax = shell%L; ay = 0; az = 0

    S_self = 0.0_dp
    do p = 1, shell%nprim
      alpha_p = shell%exponents(p)
      dp_val  = shell%coefficients(p)
      Np      = normalization_constant(alpha_p, ax, ay, az)
      do q = 1, shell%nprim
        alpha_q = shell%exponents(q)
        dq_val  = shell%coefficients(q)
        Nq      = normalization_constant(alpha_q, ax, ay, az)
        ! Same centre: K_AB = 1, |A-B|^2 = 0
        p_exp   = alpha_p + alpha_q
        S_prim  = (pi / p_exp)**1.5_dp
        ! For non-s shells, need polynomial prefactor from VRR
        ! But for the first component (ax,0,0) with same centre,
        ! the self-overlap simplifies. For a general approach,
        ! we just compute the raw self-overlap integral using the
        ! full VRR machinery... but that would create a circular
        ! dependency. Instead, use the known formula:
        ! For same-centre primitives:
        ! (a|a)_prim = (pi/p)^{3/2} * prod_i (2*a_i-1)!! / (2*p)^{a_i}
        ! where p = alpha_p + alpha_q
        S_prim  = same_centre_overlap(alpha_p, alpha_q, ax, ay, az)
        S_self  = S_self + dp_val * dq_val * Np * Nq * S_prim
      end do
    end do

    norm_factor = 1.0_dp / sqrt(S_self)
    shell%coefficients(1:shell%nprim) = shell%coefficients(1:shell%nprim) * norm_factor
  end subroutine normalize_shell

  !> Same-centre overlap integral for two primitives with angular momentum (ax,ay,az).
  !>
  !> Uses the known analytic result:
  !>   S = (pi/p)^{3/2} * prod_i (2*a_i-1)!! / (2*p)^{a_i}
  !> where p = alpha + beta.
  pure real(dp) function same_centre_overlap(alpha, beta, ax, ay, az)
    real(dp), intent(in) :: alpha, beta
    integer,  intent(in) :: ax, ay, az

    real(dp) :: p_val, inv_2p
    integer  :: L

    p_val  = alpha + beta
    inv_2p = 0.5_dp / p_val
    L = ax + ay + az

    same_centre_overlap = (pi / p_val)**1.5_dp * &
      double_factorial(2*ax - 1) * inv_2p**ax * &
      double_factorial(2*ay - 1) * inv_2p**ay * &
      double_factorial(2*az - 1) * inv_2p**az
  end function same_centre_overlap

end module basis

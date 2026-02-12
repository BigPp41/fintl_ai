!> High-level driver module for computing molecular integrals.
!>
!> This module provides a unified interface for computing all types of
!> one-electron and two-electron integrals over contracted Gaussian shells.
!> It also exposes C-compatible entry points via iso_c_binding for FFI.
module integrals
  use precision, only: dp, max_cart
  use basis,     only: shell_t, n_cart
  use overlap,   only: overlap_shell_pair
  use kinetic,   only: kinetic_shell_pair
  use nuclear,   only: nuclear_shell_pair
  use eri,       only: eri_shell_quartet
  use iso_c_binding, only: c_double, c_int
  implicit none
  private
  public :: compute_overlap, compute_kinetic, compute_nuclear, compute_eri
  public :: compute_overlap_c, compute_kinetic_c, compute_nuclear_c

contains

  !> Compute overlap matrix for a shell pair.
  subroutine compute_overlap(shell_a, shell_b, S, n_a, n_b)
    type(shell_t), intent(in)  :: shell_a, shell_b
    integer,       intent(out) :: n_a, n_b
    real(dp),      intent(out) :: S(max_cart, max_cart)

    real(dp) :: S_tmp(n_cart(shell_a%L), n_cart(shell_b%L))

    n_a = n_cart(shell_a%L)
    n_b = n_cart(shell_b%L)
    call overlap_shell_pair(shell_a, shell_b, S_tmp)
    S(1:n_a, 1:n_b) = S_tmp
  end subroutine compute_overlap

  !> Compute kinetic energy matrix for a shell pair.
  subroutine compute_kinetic(shell_a, shell_b, T, S, n_a, n_b)
    type(shell_t), intent(in)  :: shell_a, shell_b
    integer,       intent(out) :: n_a, n_b
    real(dp),      intent(out) :: T(max_cart, max_cart)
    real(dp),      intent(out), optional :: S(max_cart, max_cart)

    real(dp) :: T_tmp(n_cart(shell_a%L), n_cart(shell_b%L))
    real(dp) :: S_tmp(n_cart(shell_a%L), n_cart(shell_b%L))

    n_a = n_cart(shell_a%L)
    n_b = n_cart(shell_b%L)

    if (present(S)) then
      call kinetic_shell_pair(shell_a, shell_b, T_tmp, S_tmp)
      T(1:n_a, 1:n_b) = T_tmp
      S(1:n_a, 1:n_b) = S_tmp
    else
      call kinetic_shell_pair(shell_a, shell_b, T_tmp)
      T(1:n_a, 1:n_b) = T_tmp
    end if
  end subroutine compute_kinetic

  !> Compute nuclear attraction matrix for a shell pair + one nucleus.
  subroutine compute_nuclear(shell_a, shell_b, C, V, n_a, n_b)
    type(shell_t), intent(in)  :: shell_a, shell_b
    real(dp),      intent(in)  :: C(3)
    integer,       intent(out) :: n_a, n_b
    real(dp),      intent(out) :: V(max_cart, max_cart)

    real(dp) :: V_tmp(n_cart(shell_a%L), n_cart(shell_b%L))

    n_a = n_cart(shell_a%L)
    n_b = n_cart(shell_b%L)
    call nuclear_shell_pair(shell_a, shell_b, C, V_tmp)
    V(1:n_a, 1:n_b) = V_tmp
  end subroutine compute_nuclear

  !> Compute ERIs for a shell quartet.
  subroutine compute_eri(shell_a, shell_b, shell_c, shell_d, ERI, na, nb, nc, nd)
    type(shell_t), intent(in) :: shell_a, shell_b, shell_c, shell_d
    integer,       intent(out) :: na, nb, nc, nd
    real(dp),      intent(out) :: ERI(max_cart, max_cart, max_cart, max_cart)

    real(dp) :: ERI_tmp(n_cart(shell_a%L), n_cart(shell_b%L), &
                        n_cart(shell_c%L), n_cart(shell_d%L))

    na = n_cart(shell_a%L)
    nb = n_cart(shell_b%L)
    nc = n_cart(shell_c%L)
    nd = n_cart(shell_d%L)
    call eri_shell_quartet(shell_a, shell_b, shell_c, shell_d, ERI_tmp)
    ERI(1:na, 1:nb, 1:nc, 1:nd) = ERI_tmp
  end subroutine compute_eri

  ! ================================================================
  ! C-compatible entry points for FFI (Python ctypes, Java JNA, etc.)
  ! ================================================================

  !> C-compatible overlap integral for two s-type primitives.
  !> Returns the (s|s) overlap integral.
  subroutine compute_overlap_c(alpha, Ax, Ay, Az, beta, Bx, By, Bz, result) &
      bind(c, name="rhf_overlap_ss")
    real(c_double), intent(in), value :: alpha, Ax, Ay, Az
    real(c_double), intent(in), value :: beta, Bx, By, Bz
    real(c_double), intent(out) :: result

    type(shell_t) :: sa, sb
    real(dp) :: S(1,1)

    sa%center = [Ax, Ay, Az]
    sa%L = 0; sa%nprim = 1
    sa%exponents(1) = alpha; sa%coefficients(1) = 1.0_dp

    sb%center = [Bx, By, Bz]
    sb%L = 0; sb%nprim = 1
    sb%exponents(1) = beta; sb%coefficients(1) = 1.0_dp

    call overlap_shell_pair(sa, sb, S)
    result = S(1, 1)
  end subroutine compute_overlap_c

  !> C-compatible kinetic integral for two s-type primitives.
  subroutine compute_kinetic_c(alpha, Ax, Ay, Az, beta, Bx, By, Bz, result) &
      bind(c, name="rhf_kinetic_ss")
    real(c_double), intent(in), value :: alpha, Ax, Ay, Az
    real(c_double), intent(in), value :: beta, Bx, By, Bz
    real(c_double), intent(out) :: result

    type(shell_t) :: sa, sb
    real(dp) :: T(1,1)

    sa%center = [Ax, Ay, Az]
    sa%L = 0; sa%nprim = 1
    sa%exponents(1) = alpha; sa%coefficients(1) = 1.0_dp

    sb%center = [Bx, By, Bz]
    sb%L = 0; sb%nprim = 1
    sb%exponents(1) = beta; sb%coefficients(1) = 1.0_dp

    call kinetic_shell_pair(sa, sb, T)
    result = T(1, 1)
  end subroutine compute_kinetic_c

  !> C-compatible nuclear attraction integral for two s-type primitives.
  subroutine compute_nuclear_c(alpha, Ax, Ay, Az, beta, Bx, By, Bz, &
                                Cx, Cy, Cz, result) &
      bind(c, name="rhf_nuclear_ss")
    real(c_double), intent(in), value :: alpha, Ax, Ay, Az
    real(c_double), intent(in), value :: beta, Bx, By, Bz
    real(c_double), intent(in), value :: Cx, Cy, Cz
    real(c_double), intent(out) :: result

    type(shell_t) :: sa, sb
    real(dp) :: V(1,1), C(3)

    sa%center = [Ax, Ay, Az]
    sa%L = 0; sa%nprim = 1
    sa%exponents(1) = alpha; sa%coefficients(1) = 1.0_dp

    sb%center = [Bx, By, Bz]
    sb%L = 0; sb%nprim = 1
    sb%exponents(1) = beta; sb%coefficients(1) = 1.0_dp

    C = [Cx, Cy, Cz]
    call nuclear_shell_pair(sa, sb, C, V)
    result = V(1, 1)
  end subroutine compute_nuclear_c

end module integrals

!> Kinetic energy integrals using the Obara-Saika recurrence scheme.
!>
!> HGP strategy: compute T alongside S in the VRR phase.
!>
!> Base case:
!>   T(s|s) = mu * (3 - 2*mu*|A-B|^2) * S(s|s)
!>
!> VRR (ket = s):
!>   T(a+1_i|s) = X_PA_i * T(a|s) + a_i/(2p) * T(a-1_i|s)
!>              + (beta/p) * [2*alpha * S(a+1_i|s) - a_i * S(a-1_i|s)]
!>
!> HRR uses T-in-terms-of-S formula after building extended overlap via HRR.
module kinetic
  use precision, only: dp, pi, max_L, max_cart
  use basis,     only: shell_t, gpt_data_t, shell_pair_gpt, &
                        normalization_constant, n_cart, cart_components
  use overlap,   only: overlap_primitive
  implicit none
  private
  public :: kinetic_shell_pair

  integer, parameter :: L_max_total = 2 * max_L

contains

  !> Compute all kinetic energy integrals between two contracted shells.
  !>
  !> Also computes overlap integrals as a by-product (needed for T anyway).
  !> Returns T_out(i,j) and optionally S_out(i,j).
  subroutine kinetic_shell_pair(shell_a, shell_b, T_out, S_out)
    type(shell_t), intent(in)  :: shell_a, shell_b
    real(dp),      intent(out) :: T_out(n_cart(shell_a%L), n_cart(shell_b%L))
    real(dp),      intent(out), optional :: S_out(n_cart(shell_a%L), n_cart(shell_b%L))

    integer  :: La, Lb, L_total
    integer  :: ipa, ipb, ic_a, ic_b, nc_a, nc_b
    integer  :: idx_a(3, max_cart), idx_b(3, max_cart)
    integer  :: ax, ay, az, bx, by, bz
    real(dp) :: alpha, beta, da, db, Na, Nb, weight
    type(gpt_data_t) :: gpt

    ! VRR workspace
    real(dp) :: S_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    real(dp) :: T_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)

    La = shell_a%L
    Lb = shell_b%L
    L_total = La + Lb

    call cart_components(La, idx_a, nc_a)
    call cart_components(Lb, idx_b, nc_b)

    T_out = 0.0_dp
    if (present(S_out)) S_out = 0.0_dp

    do ipa = 1, shell_a%nprim
      alpha = shell_a%exponents(ipa)
      da    = shell_a%coefficients(ipa)

      do ipb = 1, shell_b%nprim
        beta = shell_b%exponents(ipb)
        db   = shell_b%coefficients(ipb)

        call shell_pair_gpt(alpha, shell_a%center, beta, shell_b%center, gpt)

        ! VRR: build S and T for all (e|s)
        call kinetic_vrr(gpt, alpha, beta, L_total, S_vrr, T_vrr)

        ! Contract + HRR per target (a, b)
        do ic_b = 1, nc_b
          bx = idx_b(1, ic_b); by = idx_b(2, ic_b); bz = idx_b(3, ic_b)
          Nb = normalization_constant(beta, bx, by, bz)
          do ic_a = 1, nc_a
            ax = idx_a(1, ic_a); ay = idx_a(2, ic_a); az = idx_a(3, ic_a)
            Na = normalization_constant(alpha, ax, ay, az)
            weight = da * db * Na * Nb

            ! HRR to get (a|b) from (e|s)
            T_out(ic_a, ic_b) = T_out(ic_a, ic_b) + weight * &
              kinetic_hrr_element(S_vrr, T_vrr, ax, ay, az, bx, by, bz, &
                                  gpt%X_AB, beta)

            if (present(S_out)) then
              S_out(ic_a, ic_b) = S_out(ic_a, ic_b) + weight * &
                overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by, bz, gpt%X_AB)
            end if
          end do
        end do
      end do
    end do
  end subroutine kinetic_shell_pair

  !> VRR for kinetic + overlap, ket = s.
  !>
  !> S(a+1_i|s) = X_PA_i * S(a|s) + a_i/(2p) * S(a-1_i|s)
  !> T(a+1_i|s) = X_PA_i * T(a|s) + a_i/(2p) * T(a-1_i|s)
  !>            + (beta/p) * [2*alpha * S(a+1_i|s) - a_i * S(a-1_i|s)]
  subroutine kinetic_vrr(gpt, alpha, beta, L_total, S, T)
    type(gpt_data_t), intent(in)  :: gpt
    real(dp),         intent(in)  :: alpha, beta
    integer,          intent(in)  :: L_total
    real(dp),         intent(out) :: S(0:L_max_total, 0:L_max_total, 0:L_max_total)
    real(dp),         intent(out) :: T(0:L_max_total, 0:L_max_total, 0:L_max_total)

    integer  :: ax, ay, az, L_e
    real(dp) :: inv_2p, beta_over_p, two_alpha

    S = 0.0_dp
    T = 0.0_dp
    inv_2p = 0.5_dp / gpt%p_exp
    beta_over_p = beta / gpt%p_exp
    two_alpha = 2.0_dp * alpha

    ! Base cases
    S(0, 0, 0) = gpt%K_AB * (pi / gpt%p_exp)**1.5_dp
    T(0, 0, 0) = gpt%mu * (3.0_dp - 2.0_dp * gpt%mu * gpt%AB_sq) * S(0, 0, 0)

    do L_e = 0, L_total - 1
      do ax = L_e, 0, -1
        do ay = L_e - ax, 0, -1
          az = L_e - ax - ay

          ! --- Increment x ---
          ! Overlap
          S(ax+1, ay, az) = gpt%X_PA(1) * S(ax, ay, az)
          if (ax > 0) S(ax+1, ay, az) = S(ax+1, ay, az) + &
                                          real(ax, dp) * inv_2p * S(ax-1, ay, az)
          ! Kinetic (uses just-computed S(ax+1,...))
          T(ax+1, ay, az) = gpt%X_PA(1) * T(ax, ay, az) + &
                             beta_over_p * (two_alpha * S(ax+1, ay, az))
          if (ax > 0) T(ax+1, ay, az) = T(ax+1, ay, az) + &
                                          real(ax, dp) * inv_2p * T(ax-1, ay, az) - &
                                          beta_over_p * real(ax, dp) * S(ax-1, ay, az)

          ! --- Increment y ---
          S(ax, ay+1, az) = gpt%X_PA(2) * S(ax, ay, az)
          if (ay > 0) S(ax, ay+1, az) = S(ax, ay+1, az) + &
                                          real(ay, dp) * inv_2p * S(ax, ay-1, az)
          T(ax, ay+1, az) = gpt%X_PA(2) * T(ax, ay, az) + &
                             beta_over_p * (two_alpha * S(ax, ay+1, az))
          if (ay > 0) T(ax, ay+1, az) = T(ax, ay+1, az) + &
                                          real(ay, dp) * inv_2p * T(ax, ay-1, az) - &
                                          beta_over_p * real(ay, dp) * S(ax, ay-1, az)

          ! --- Increment z ---
          S(ax, ay, az+1) = gpt%X_PA(3) * S(ax, ay, az)
          if (az > 0) S(ax, ay, az+1) = S(ax, ay, az+1) + &
                                          real(az, dp) * inv_2p * S(ax, ay, az-1)
          T(ax, ay, az+1) = gpt%X_PA(3) * T(ax, ay, az) + &
                             beta_over_p * (two_alpha * S(ax, ay, az+1))
          if (az > 0) T(ax, ay, az+1) = T(ax, ay, az+1) + &
                                          real(az, dp) * inv_2p * T(ax, ay, az-1) - &
                                          beta_over_p * real(az, dp) * S(ax, ay, az-1)
        end do
      end do
    end do
  end subroutine kinetic_vrr

  !> HRR for kinetic energy: modified HRR with S correction.
  !>
  !> T(a|b+1_i) = T(a+1_i|b) + X_AB_i * T(a|b)
  !>            + 2*beta * S(a|b+1_i) - b_i * S(a|b-1_i)
  !>
  !> For b_i = 0 (first step from s-ket):
  !> T(a|1_i) = T(a+1_i|s) + X_AB_i * T(a|s) + 2*beta * S(a|1_i)
  recursive function kinetic_hrr_element(S_vrr, T_vrr, ax, ay, az, bx, by, bz, &
                                          X_AB, beta) result(val)
    real(dp), intent(in) :: S_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    real(dp), intent(in) :: T_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    integer,  intent(in) :: ax, ay, az, bx, by, bz
    real(dp), intent(in) :: X_AB(3), beta
    real(dp) :: val

    real(dp) :: S_plus, S_minus

    ! Base case: b = (0,0,0)
    if (bx == 0 .and. by == 0 .and. bz == 0) then
      val = T_vrr(ax, ay, az)
      return
    end if

    ! Choose direction with b_i > 0
    if (bx > 0) then
      val = kinetic_hrr_element(S_vrr, T_vrr, ax+1, ay, az, bx-1, by, bz, X_AB, beta) &
          + X_AB(1) * kinetic_hrr_element(S_vrr, T_vrr, ax, ay, az, bx-1, by, bz, X_AB, beta)
      ! S correction terms
      S_plus = overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by, bz, X_AB)
      val = val + 2.0_dp * beta * S_plus
      if (bx - 1 > 0) then
        S_minus = overlap_hrr_element_local(S_vrr, ax, ay, az, bx-2, by, bz, X_AB)
        val = val - real(bx - 1, dp) * S_minus
      end if
    else if (by > 0) then
      val = kinetic_hrr_element(S_vrr, T_vrr, ax, ay+1, az, bx, by-1, bz, X_AB, beta) &
          + X_AB(2) * kinetic_hrr_element(S_vrr, T_vrr, ax, ay, az, bx, by-1, bz, X_AB, beta)
      S_plus = overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by, bz, X_AB)
      val = val + 2.0_dp * beta * S_plus
      if (by - 1 > 0) then
        S_minus = overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by-2, bz, X_AB)
        val = val - real(by - 1, dp) * S_minus
      end if
    else
      val = kinetic_hrr_element(S_vrr, T_vrr, ax, ay, az+1, bx, by, bz-1, X_AB, beta) &
          + X_AB(3) * kinetic_hrr_element(S_vrr, T_vrr, ax, ay, az, bx, by, bz-1, X_AB, beta)
      S_plus = overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by, bz, X_AB)
      val = val + 2.0_dp * beta * S_plus
      if (bz - 1 > 0) then
        S_minus = overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by, bz-2, X_AB)
        val = val - real(bz - 1, dp) * S_minus
      end if
    end if
  end function kinetic_hrr_element

  !> Local copy of overlap HRR element (to avoid circular dependency).
  recursive function overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by, bz, X_AB) result(val)
    real(dp), intent(in) :: S_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    integer,  intent(in) :: ax, ay, az, bx, by, bz
    real(dp), intent(in) :: X_AB(3)
    real(dp) :: val

    if (bx == 0 .and. by == 0 .and. bz == 0) then
      val = S_vrr(ax, ay, az)
      return
    end if

    if (bx > 0) then
      val = overlap_hrr_element_local(S_vrr, ax+1, ay, az, bx-1, by, bz, X_AB) &
          + X_AB(1) * overlap_hrr_element_local(S_vrr, ax, ay, az, bx-1, by, bz, X_AB)
    else if (by > 0) then
      val = overlap_hrr_element_local(S_vrr, ax, ay+1, az, bx, by-1, bz, X_AB) &
          + X_AB(2) * overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by-1, bz, X_AB)
    else
      val = overlap_hrr_element_local(S_vrr, ax, ay, az+1, bx, by, bz-1, X_AB) &
          + X_AB(3) * overlap_hrr_element_local(S_vrr, ax, ay, az, bx, by, bz-1, X_AB)
    end if
  end function overlap_hrr_element_local

end module kinetic

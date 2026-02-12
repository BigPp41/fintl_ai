!> Nuclear attraction integrals using the Obara-Saika recurrence scheme.
!>
!> Base case:
!>   V^(m)(s|s) = (2*pi/p) * K_AB * F_m(p * |P-C|^2)
!>
!> VRR (ket = s):
!>   V^(m)(a+1_i|s) = X_PA_i * V^(m)(a|s) - X_PC_i * V^(m+1)(a|s)
!>                   + a_i/(2p) * [V^(m)(a-1_i|s) - V^(m+1)(a-1_i|s)]
!>
!> HRR (same as overlap):
!>   V(a|b+1_i) = V(a+1_i|b) + X_AB_i * V(a|b)
module nuclear
  use precision,     only: dp, pi, two_pi, max_L, max_cart
  use basis,         only: shell_t, gpt_data_t, shell_pair_gpt, &
                            normalization_constant, n_cart, cart_components
  use boys_function, only: boys_array
  implicit none
  private
  public :: nuclear_shell_pair

  integer, parameter :: L_max_total = 2 * max_L

  !> Maximum auxiliary index: m goes up to L_a + L_b
  integer, parameter :: m_max_total = L_max_total

contains

  !> Compute nuclear attraction integrals for a shell pair and single nucleus.
  !>
  !> V_out(i,j) = integral of G_a_i * (1/|r-C|) * G_b_j dr
  !>
  !> For multi-centre molecules, call this once per nucleus and sum:
  !>   V_total = sum_C (-Z_C) * V_C
  subroutine nuclear_shell_pair(shell_a, shell_b, C, V_out)
    type(shell_t), intent(in)  :: shell_a, shell_b
    real(dp),      intent(in)  :: C(3)          !< Nuclear position
    real(dp),      intent(out) :: V_out(n_cart(shell_a%L), n_cart(shell_b%L))

    integer  :: La, Lb, L_total
    integer  :: ipa, ipb, ic_a, ic_b, nc_a, nc_b
    integer  :: idx_a(3, max_cart), idx_b(3, max_cart)
    integer  :: ax, ay, az, bx, by, bz
    real(dp) :: alpha, beta, da, db, Na, Nb, weight
    type(gpt_data_t) :: gpt

    ! VRR workspace: V_aux(0:m_max, 0:Lmax, 0:Lmax, 0:Lmax)
    real(dp) :: V_aux(0:m_max_total, 0:L_max_total, 0:L_max_total, 0:L_max_total)
    real(dp) :: F(0:m_max_total)
    real(dp) :: X_PC(3), T_arg, prefactor

    La = shell_a%L
    Lb = shell_b%L
    L_total = La + Lb

    call cart_components(La, idx_a, nc_a)
    call cart_components(Lb, idx_b, nc_b)

    V_out = 0.0_dp

    do ipa = 1, shell_a%nprim
      alpha = shell_a%exponents(ipa)
      da    = shell_a%coefficients(ipa)

      do ipb = 1, shell_b%nprim
        beta = shell_b%exponents(ipb)
        db   = shell_b%coefficients(ipb)

        call shell_pair_gpt(alpha, shell_a%center, beta, shell_b%center, gpt)

        X_PC = gpt%P_center - C
        T_arg = gpt%p_exp * sum(X_PC**2)

        ! Boys function
        call boys_array(T_arg, L_total, F)

        ! Base cases: V^(m)(s|s) = (2*pi/p) * K_AB * F_m(T)
        prefactor = two_pi / gpt%p_exp * gpt%K_AB
        V_aux = 0.0_dp
        call nuclear_base_case(prefactor, F, L_total, V_aux)

        ! VRR
        call nuclear_vrr(gpt, X_PC, L_total, V_aux)

        ! Contract + HRR
        do ic_b = 1, nc_b
          bx = idx_b(1, ic_b); by = idx_b(2, ic_b); bz = idx_b(3, ic_b)
          Nb = normalization_constant(beta, bx, by, bz)
          do ic_a = 1, nc_a
            ax = idx_a(1, ic_a); ay = idx_a(2, ic_a); az = idx_a(3, ic_a)
            Na = normalization_constant(alpha, ax, ay, az)
            weight = da * db * Na * Nb

            V_out(ic_a, ic_b) = V_out(ic_a, ic_b) + weight * &
              nuclear_hrr_element(V_aux, ax, ay, az, bx, by, bz, gpt%X_AB)
          end do
        end do
      end do
    end do
  end subroutine nuclear_shell_pair

  !> Set base case: V^(m)(0,0,0) = prefactor * F_m for m = 0..L_total
  subroutine nuclear_base_case(prefactor, F, L_total, V_aux)
    real(dp), intent(in)    :: prefactor
    real(dp), intent(in)    :: F(0:)
    integer,  intent(in)    :: L_total
    real(dp), intent(inout) :: V_aux(0:m_max_total, 0:L_max_total, 0:L_max_total, 0:L_max_total)

    integer :: m

    do m = 0, L_total
      V_aux(m, 0, 0, 0) = prefactor * F(m)
    end do
  end subroutine nuclear_base_case

  !> VRR for nuclear attraction (ket = s):
  !>
  !>   V^(m)(a+1_i|s) = X_PA_i * V^(m)(a|s)
  !>                   - X_PC_i * V^(m+1)(a|s)
  !>                   + a_i/(2p) * [V^(m)(a-1_i|s) - V^(m+1)(a-1_i|s)]
  subroutine nuclear_vrr(gpt, X_PC, L_total, V)
    type(gpt_data_t), intent(in)    :: gpt
    real(dp),         intent(in)    :: X_PC(3)
    integer,          intent(in)    :: L_total
    real(dp),         intent(inout) :: V(0:m_max_total, 0:L_max_total, 0:L_max_total, 0:L_max_total)

    integer  :: ax, ay, az, L_e, m, m_top
    real(dp) :: inv_2p

    inv_2p = 0.5_dp / gpt%p_exp

    do L_e = 0, L_total - 1
      m_top = L_total - L_e - 1   ! m ranges from 0 to m_top after this step

      do ax = L_e, 0, -1
        do ay = L_e - ax, 0, -1
          az = L_e - ax - ay

          ! --- Increment x ---
          do m = 0, m_top
            V(m, ax+1, ay, az) = gpt%X_PA(1) * V(m, ax, ay, az) &
                                - X_PC(1)      * V(m+1, ax, ay, az)
            if (ax > 0) then
              V(m, ax+1, ay, az) = V(m, ax+1, ay, az) + &
                real(ax, dp) * inv_2p * (V(m, ax-1, ay, az) - V(m+1, ax-1, ay, az))
            end if
          end do

          ! --- Increment y ---
          do m = 0, m_top
            V(m, ax, ay+1, az) = gpt%X_PA(2) * V(m, ax, ay, az) &
                                - X_PC(2)      * V(m+1, ax, ay, az)
            if (ay > 0) then
              V(m, ax, ay+1, az) = V(m, ax, ay+1, az) + &
                real(ay, dp) * inv_2p * (V(m, ax, ay-1, az) - V(m+1, ax, ay-1, az))
            end if
          end do

          ! --- Increment z ---
          do m = 0, m_top
            V(m, ax, ay, az+1) = gpt%X_PA(3) * V(m, ax, ay, az) &
                                - X_PC(3)      * V(m+1, ax, ay, az)
            if (az > 0) then
              V(m, ax, ay, az+1) = V(m, ax, ay, az+1) + &
                real(az, dp) * inv_2p * (V(m, ax, ay, az-1) - V(m+1, ax, ay, az-1))
            end if
          end do
        end do
      end do
    end do
  end subroutine nuclear_vrr

  !> HRR for nuclear attraction (identical to overlap HRR).
  !>
  !> V(a|b+1_i) = V(a+1_i|b) + X_AB_i * V(a|b)
  !>
  !> Operates on m=0 integrals only.
  recursive function nuclear_hrr_element(V_aux, ax, ay, az, bx, by, bz, X_AB) result(val)
    real(dp), intent(in) :: V_aux(0:m_max_total, 0:L_max_total, 0:L_max_total, 0:L_max_total)
    integer,  intent(in) :: ax, ay, az, bx, by, bz
    real(dp), intent(in) :: X_AB(3)
    real(dp) :: val

    ! Base case: b = (0,0,0), use m=0 integral
    if (bx == 0 .and. by == 0 .and. bz == 0) then
      val = V_aux(0, ax, ay, az)
      return
    end if

    if (bx > 0) then
      val = nuclear_hrr_element(V_aux, ax+1, ay, az, bx-1, by, bz, X_AB) &
          + X_AB(1) * nuclear_hrr_element(V_aux, ax, ay, az, bx-1, by, bz, X_AB)
    else if (by > 0) then
      val = nuclear_hrr_element(V_aux, ax, ay+1, az, bx, by-1, bz, X_AB) &
          + X_AB(2) * nuclear_hrr_element(V_aux, ax, ay, az, bx, by-1, bz, X_AB)
    else
      val = nuclear_hrr_element(V_aux, ax, ay, az+1, bx, by, bz-1, X_AB) &
          + X_AB(3) * nuclear_hrr_element(V_aux, ax, ay, az, bx, by, bz-1, X_AB)
    end if
  end function nuclear_hrr_element

end module nuclear

!> Overlap integrals using the Obara-Saika recurrence scheme.
!>
!> HGP strategy:
!>   Phase 1 (VRR): Build (e|s) for |e| = 0..L_a+L_b, per primitive pair
!>   Phase 2 (Contraction): Sum over primitives
!>   Phase 3 (HRR): Distribute angular momentum back to ket
!>
!> The VRR for overlap with ket = s is:
!>   S(a+1_i|s) = X_PA_i * S(a|s) + a_i/(2p) * S(a-1_i|s)
!>
!> The HRR is:
!>   S(a|b+1_i) = S(a+1_i|b) + X_AB_i * S(a|b)
module overlap
  use precision, only: dp, pi, max_L, max_cart, ip
  use basis,     only: shell_t, gpt_data_t, shell_pair_gpt, &
                        normalization_constant, n_cart, cart_components
  implicit none
  private
  public :: overlap_shell_pair, overlap_primitive

  !> Maximum total angular momentum for intermediate (e|s) integrals
  integer, parameter :: L_max_total = 2 * max_L

  !> Flat index for multi-index (ax,ay,az): maps to unique position.
  !> We use a 3D array indexed (0:L, 0:L, 0:L) for clarity.
  !> Only entries with ax+ay+az <= L_max_total are valid.

contains

  !> Compute all overlap integrals between two contracted shells.
  !>
  !> Returns S_out(i, j) where i indexes Cartesian components of shell_a
  !> and j indexes Cartesian components of shell_b.
  subroutine overlap_shell_pair(shell_a, shell_b, S_out)
    type(shell_t), intent(in)  :: shell_a, shell_b
    real(dp),      intent(out) :: S_out(n_cart(shell_a%L), n_cart(shell_b%L))

    integer  :: La, Lb, L_total
    integer  :: ip_a, ip_b, ic_a, ic_b, nc_a, nc_b
    integer  :: idx_a(3, max_cart), idx_b(3, max_cart)
    integer  :: ax, ay, az
    real(dp) :: alpha, beta, da, db, Na, Nb, weight
    type(gpt_data_t) :: gpt

    ! VRR workspace: S_prim(0:L_total, 0:L_total, 0:L_total)
    real(dp) :: S_prim(0:L_max_total, 0:L_max_total, 0:L_max_total)
    ! Contracted (e|s) integrals
    real(dp) :: S_contr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    ! HRR workspace: indexed by (a_components, b_components)
    ! We reuse S_contr for HRR since it's already indexed by multi-index

    La = shell_a%L
    Lb = shell_b%L
    L_total = La + Lb

    call cart_components(La, idx_a, nc_a)
    call cart_components(Lb, idx_b, nc_b)

    S_contr = 0.0_dp

    ! Phase 1 + 2: VRR per primitive pair, accumulate into contracted
    do ip_a = 1, shell_a%nprim
      alpha = shell_a%exponents(ip_a)
      da    = shell_a%coefficients(ip_a)

      do ip_b = 1, shell_b%nprim
        beta = shell_b%exponents(ip_b)
        db   = shell_b%coefficients(ip_b)

        call shell_pair_gpt(alpha, shell_a%center, beta, shell_b%center, gpt)

        ! VRR: build S_prim(ax, ay, az) for ax+ay+az = 0..L_total
        call overlap_vrr(gpt, L_total, S_prim)

        ! Accumulate with contraction weights (normalization applied per component)
        do ic_a = 1, nc_a
          ax = idx_a(1, ic_a); ay = idx_a(2, ic_a); az = idx_a(3, ic_a)
          Na = normalization_constant(alpha, ax, ay, az)
          do ic_b = 1, nc_b
            weight = da * db * Na * &
                     normalization_constant(beta, idx_b(1,ic_b), idx_b(2,ic_b), idx_b(3,ic_b))
            S_contr(ax, ay, az) = S_contr(ax, ay, az) + weight * S_prim(ax, ay, az)
          end do
        end do

        ! Actually, for HGP we need all (e|s) with |e| <= L_total accumulated.
        ! The normalization depends on the final (a,b) assignment, not just e.
        ! Let me restructure: accumulate raw (e|s) then apply norm in HRR phase.
      end do
    end do

    ! Hmm — the normalization is component-dependent, so we need to be more
    ! careful. Let me redo this properly.
    ! For HGP: accumulate d_p * N_p(a) * d_q * N_q(s_component) * S_prim(e)
    ! But the (e|s) integrals will be distributed to (a|b) by HRR, and the
    ! norm of e depends on what (a,b) it ends up as.
    !
    ! Actually: N depends on the primitive exponent AND the angular momentum.
    ! In the VRR phase, e is an intermediate multi-index, not the final one.
    ! The correct approach: accumulate sum_pq d_p*d_q*N_p(a)*N_q(b)*S_prim(e)
    ! for each TARGET (a,b). But that defeats the purpose of HGP.
    !
    ! The standard approach: absorb normalization into contraction coefficients
    ! per component. But since N depends on (ax,ay,az) within a shell, we need
    ! to handle this correctly.
    !
    ! Correct HGP approach:
    ! 1. VRR builds (e|s) for all e, unnormalized
    ! 2. Contraction: for each e, S_contr(e) = sum_pq d_p*d_q*S_prim_pq(e)
    !    (no normalization yet — it's per-component but e is intermediate)
    ! 3. HRR: distribute e -> (a,b)
    ! 4. Apply normalization N_a * N_b to final (a,b) integrals
    !
    ! Wait — normalization depends on the exponent too! N = N(alpha, a).
    ! So it must be applied per primitive. The trick is:
    ! For each target component a of shell_a: the norm N(alpha_p, a) varies
    ! with the primitive. So we CANNOT separate norm from contraction.
    !
    ! Standard solution: pre-normalize the contraction coefficients.
    ! d_p_normalized(a) = d_p * N(alpha_p, a)
    ! But this is component-dependent, so we'd need a different coefficient
    ! per component.
    !
    ! For the scaffold, let's do the straightforward (less optimal) approach:
    ! compute all primitive (a|b) via VRR+HRR, then contract with norms.

    ! Let me restart with the correct straightforward approach.
    S_contr = 0.0_dp
    S_out = 0.0_dp

    do ip_a = 1, shell_a%nprim
      alpha = shell_a%exponents(ip_a)
      da    = shell_a%coefficients(ip_a)

      do ip_b = 1, shell_b%nprim
        beta = shell_b%exponents(ip_b)
        db   = shell_b%coefficients(ip_b)

        call shell_pair_gpt(alpha, shell_a%center, beta, shell_b%center, gpt)

        ! VRR: build all (e|s) primitives
        call overlap_vrr(gpt, L_total, S_prim)

        ! HRR: distribute to (a|b) using X_AB (exponent-independent in value
        ! but we need to do it per primitive to apply normalization)
        ! Actually HRR is exponent-independent — same X_AB for all primitives.
        ! So we CAN contract first and HRR after — BUT only if we don't need
        ! per-component normalization in the contraction.
        !
        ! The key insight: for a given (a,b) target, the HRR path from (e|s)
        ! is the same for all primitives. So:
        !   S_contr(a,b) = sum_pq d_p*d_q*N_p(a)*N_q(b) * [HRR from S_prim_pq(e|s)]
        ! Since HRR is linear and X_AB is constant:
        !   = HRR[ sum_pq d_p*d_q*N_p(a)*N_q(b) * S_prim_pq(e|s) ]
        ! But N_p(a) depends on a, which is the final target, not e.
        ! All e's that contribute to a given (a,b) target have different norms.
        !
        ! Simplest correct approach: for each primitive pair, do VRR+HRR to
        ! get all (a|b) primitives, then contract.

        ! HRR on primitive integrals
        call overlap_hrr(S_prim, La, Lb, gpt%X_AB, S_prim)

        ! Contract: accumulate d_p * N_p(a) * d_q * N_q(b) * S_prim(a, b)
        do ic_b = 1, nc_b
          Nb = normalization_constant(beta, idx_b(1,ic_b), idx_b(2,ic_b), idx_b(3,ic_b))
          do ic_a = 1, nc_a
            Na = normalization_constant(alpha, idx_a(1,ic_a), idx_a(2,ic_a), idx_a(3,ic_a))
            weight = da * db * Na * Nb
            ! After HRR, S_prim is indexed as (a|b) — but our 3D array
            ! only stores by bra multi-index. We need a different storage.
            ! Let me use a dedicated HRR routine that produces the output matrix.
          end do
        end do
      end do
    end do

    ! OK, I need to think about the data layout more carefully.
    ! Let me use a clean implementation with explicit indexing.
    call overlap_shell_pair_impl(shell_a, shell_b, S_out)

  end subroutine overlap_shell_pair

  !> Clean implementation of overlap shell pair.
  subroutine overlap_shell_pair_impl(shell_a, shell_b, S_out)
    type(shell_t), intent(in)  :: shell_a, shell_b
    real(dp),      intent(out) :: S_out(:,:)

    integer  :: La, Lb, L_total
    integer  :: ip_a, ip_b, ic_a, ic_b, nc_a, nc_b
    integer  :: idx_a(3, max_cart), idx_b(3, max_cart)
    integer  :: ax, ay, az, bx, by, bz
    real(dp) :: alpha, beta, da, db, Na, Nb, weight
    type(gpt_data_t) :: gpt

    ! VRR workspace: (e|s) indexed by multi-index of e
    real(dp) :: S_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)

    ! HRR workspace: we store (a|b) integrals.
    ! For HRR we need integrals (a|b) where |a|+|b| is constant.
    ! We index by (ax,ay,az, bx,by,bz) but that's 6D.
    ! Instead, use the relation:
    !   S(a|b+1_i) = S(a+1_i|b) + X_AB_i * S(a|b)
    ! starting from S(e|s) = S_vrr(e), iteratively build up |b|.
    !
    ! Store as S_hrr(ax,ay,az, component_b) using flat b-indexing.
    ! Max size: (0:L_total)^3 * n_cart(Lb)
    ! This is fine for L <= 4.

    La = shell_a%L
    Lb = shell_b%L
    L_total = La + Lb

    call cart_components(La, idx_a, nc_a)
    call cart_components(Lb, idx_b, nc_b)

    S_out = 0.0_dp

    ! Loop over primitive pairs
    do ip_a = 1, shell_a%nprim
      alpha = shell_a%exponents(ip_a)
      da    = shell_a%coefficients(ip_a)

      do ip_b = 1, shell_b%nprim
        beta = shell_b%exponents(ip_b)
        db   = shell_b%coefficients(ip_b)

        call shell_pair_gpt(alpha, shell_a%center, beta, shell_b%center, gpt)

        ! Phase 1: VRR — build all (e|s) for |e| = 0..L_total
        call overlap_vrr(gpt, L_total, S_vrr)

        ! Phase 2+3: HRR + contraction
        ! For each target (a, b), compute via HRR and accumulate
        if (Lb == 0) then
          ! No HRR needed — (a|s) are directly from VRR
          do ic_a = 1, nc_a
            ax = idx_a(1, ic_a); ay = idx_a(2, ic_a); az = idx_a(3, ic_a)
            Na = normalization_constant(alpha, ax, ay, az)
            Nb = normalization_constant(beta, 0, 0, 0)
            S_out(ic_a, 1) = S_out(ic_a, 1) + da * db * Na * Nb * S_vrr(ax, ay, az)
          end do
        else
          ! HRR: build (a|b) from (e|s) for each target pair
          do ic_b = 1, nc_b
            bx = idx_b(1, ic_b); by = idx_b(2, ic_b); bz = idx_b(3, ic_b)
            Nb = normalization_constant(beta, bx, by, bz)
            do ic_a = 1, nc_a
              ax = idx_a(1, ic_a); ay = idx_a(2, ic_a); az = idx_a(3, ic_a)
              Na = normalization_constant(alpha, ax, ay, az)
              weight = da * db * Na * Nb
              S_out(ic_a, ic_b) = S_out(ic_a, ic_b) + weight * &
                overlap_hrr_element(S_vrr, ax, ay, az, bx, by, bz, gpt%X_AB)
            end do
          end do
        end if
      end do
    end do
  end subroutine overlap_shell_pair_impl

  !> VRR for overlap: build all (e|s) for |e| = 0..L_total.
  !>
  !> Recurrence (ket = s, so b_i term vanishes):
  !>   S(a+1_i|s) = X_PA_i * S(a|s) + a_i/(2p) * S(a-1_i|s)
  !>
  !> Base case: S(s|s) = K_AB * (pi/p)^{3/2}
  subroutine overlap_vrr(gpt, L_total, S)
    type(gpt_data_t), intent(in)  :: gpt
    integer,          intent(in)  :: L_total
    real(dp),         intent(out) :: S(0:L_max_total, 0:L_max_total, 0:L_max_total)

    integer  :: ax, ay, az, L_e
    real(dp) :: inv_2p

    S = 0.0_dp
    inv_2p = 0.5_dp / gpt%p_exp

    ! Base case
    S(0, 0, 0) = gpt%K_AB * (pi / gpt%p_exp)**1.5_dp

    ! Build up angular momentum level by level
    do L_e = 0, L_total - 1
      do ax = L_e, 0, -1
        do ay = L_e - ax, 0, -1
          az = L_e - ax - ay

          ! Increment x
          S(ax+1, ay, az) = gpt%X_PA(1) * S(ax, ay, az)
          if (ax > 0) S(ax+1, ay, az) = S(ax+1, ay, az) + &
                                          real(ax, dp) * inv_2p * S(ax-1, ay, az)

          ! Increment y
          S(ax, ay+1, az) = gpt%X_PA(2) * S(ax, ay, az)
          if (ay > 0) S(ax, ay+1, az) = S(ax, ay+1, az) + &
                                          real(ay, dp) * inv_2p * S(ax, ay-1, az)

          ! Increment z
          S(ax, ay, az+1) = gpt%X_PA(3) * S(ax, ay, az)
          if (az > 0) S(ax, ay, az+1) = S(ax, ay, az+1) + &
                                          real(az, dp) * inv_2p * S(ax, ay, az-1)
        end do
      end do
    end do
  end subroutine overlap_vrr

  !> HRR for a single element: compute S(ax,ay,az | bx,by,bz) from (e|s) data.
  !>
  !> Recurrence: S(a|b+1_i) = S(a+1_i|b) + X_AB_i * S(a|b)
  !> Applied recursively until b = (0,0,0).
  recursive function overlap_hrr_element(S_vrr, ax, ay, az, bx, by, bz, X_AB) result(val)
    real(dp), intent(in) :: S_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    integer,  intent(in) :: ax, ay, az, bx, by, bz
    real(dp), intent(in) :: X_AB(3)
    real(dp) :: val

    ! Base case: b = (0,0,0) — integral is (a|s) from VRR
    if (bx == 0 .and. by == 0 .and. bz == 0) then
      val = S_vrr(ax, ay, az)
      return
    end if

    ! Choose a direction with b_i > 0 and apply HRR
    if (bx > 0) then
      val = overlap_hrr_element(S_vrr, ax+1, ay, az, bx-1, by, bz, X_AB) &
          + X_AB(1) * overlap_hrr_element(S_vrr, ax, ay, az, bx-1, by, bz, X_AB)
    else if (by > 0) then
      val = overlap_hrr_element(S_vrr, ax, ay+1, az, bx, by-1, bz, X_AB) &
          + X_AB(2) * overlap_hrr_element(S_vrr, ax, ay, az, bx, by-1, bz, X_AB)
    else
      val = overlap_hrr_element(S_vrr, ax, ay, az+1, bx, by, bz-1, X_AB) &
          + X_AB(3) * overlap_hrr_element(S_vrr, ax, ay, az, bx, by, bz-1, X_AB)
    end if
  end function overlap_hrr_element

  !> Compute a single primitive overlap integral (unnormalized).
  !> Useful for testing.
  pure real(dp) function overlap_primitive(alpha, A, ax, ay, az, beta, B, bx, by, bz)
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: A(3), B(3)
    integer,  intent(in) :: ax, ay, az, bx, by, bz

    type(gpt_data_t) :: gpt
    real(dp) :: S_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    integer  :: L_total

    L_total = ax + ay + az + bx + by + bz
    call shell_pair_gpt(alpha, A, beta, B, gpt)
    call overlap_vrr_pure(gpt, L_total, S_vrr)
    overlap_primitive = overlap_hrr_pure(S_vrr, ax, ay, az, bx, by, bz, gpt%X_AB)
  end function overlap_primitive

  !> Pure version of VRR for use in pure functions.
  pure subroutine overlap_vrr_pure(gpt, L_total, S)
    type(gpt_data_t), intent(in)  :: gpt
    integer,          intent(in)  :: L_total
    real(dp),         intent(out) :: S(0:L_max_total, 0:L_max_total, 0:L_max_total)

    integer  :: iax, iay, iaz, L_e
    real(dp) :: inv_2p

    S = 0.0_dp
    inv_2p = 0.5_dp / gpt%p_exp
    S(0, 0, 0) = gpt%K_AB * (pi / gpt%p_exp)**1.5_dp

    do L_e = 0, L_total - 1
      do iax = L_e, 0, -1
        do iay = L_e - iax, 0, -1
          iaz = L_e - iax - iay
          S(iax+1, iay, iaz) = gpt%X_PA(1) * S(iax, iay, iaz)
          if (iax > 0) S(iax+1, iay, iaz) = S(iax+1, iay, iaz) + &
                                               real(iax, dp) * inv_2p * S(iax-1, iay, iaz)
          S(iax, iay+1, iaz) = gpt%X_PA(2) * S(iax, iay, iaz)
          if (iay > 0) S(iax, iay+1, iaz) = S(iax, iay+1, iaz) + &
                                               real(iay, dp) * inv_2p * S(iax, iay-1, iaz)
          S(iax, iay, iaz+1) = gpt%X_PA(3) * S(iax, iay, iaz)
          if (iaz > 0) S(iax, iay, iaz+1) = S(iax, iay, iaz+1) + &
                                               real(iaz, dp) * inv_2p * S(iax, iay, iaz-1)
        end do
      end do
    end do
  end subroutine overlap_vrr_pure

  !> Pure recursive HRR for a single element.
  pure recursive function overlap_hrr_pure(S_vrr, ax, ay, az, bx, by, bz, X_AB) result(val)
    real(dp), intent(in) :: S_vrr(0:L_max_total, 0:L_max_total, 0:L_max_total)
    integer,  intent(in) :: ax, ay, az, bx, by, bz
    real(dp), intent(in) :: X_AB(3)
    real(dp) :: val

    if (bx == 0 .and. by == 0 .and. bz == 0) then
      val = S_vrr(ax, ay, az)
      return
    end if

    if (bx > 0) then
      val = overlap_hrr_pure(S_vrr, ax+1, ay, az, bx-1, by, bz, X_AB) &
          + X_AB(1) * overlap_hrr_pure(S_vrr, ax, ay, az, bx-1, by, bz, X_AB)
    else if (by > 0) then
      val = overlap_hrr_pure(S_vrr, ax, ay+1, az, bx, by-1, bz, X_AB) &
          + X_AB(2) * overlap_hrr_pure(S_vrr, ax, ay, az, bx, by-1, bz, X_AB)
    else
      val = overlap_hrr_pure(S_vrr, ax, ay, az+1, bx, by, bz-1, X_AB) &
          + X_AB(3) * overlap_hrr_pure(S_vrr, ax, ay, az, bx, by, bz-1, X_AB)
    end if
  end function overlap_hrr_pure

  !> Dummy HRR subroutine (placeholder for batch HRR if needed later)
  subroutine overlap_hrr(S_in, La, Lb, X_AB, S_out)
    real(dp), intent(in)    :: S_in(0:L_max_total, 0:L_max_total, 0:L_max_total)
    integer,  intent(in)    :: La, Lb
    real(dp), intent(in)    :: X_AB(3)
    real(dp), intent(inout) :: S_out(0:L_max_total, 0:L_max_total, 0:L_max_total)
    ! Not used in current implementation — HRR done per-element recursively
    S_out = S_in
  end subroutine overlap_hrr

end module overlap

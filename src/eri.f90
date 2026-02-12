!> Electron repulsion integrals (ERIs) using the Obara-Saika scheme.
!>
!> Notation: (ab|cd) = integral G_a(r1)*G_b(r1) * (1/r12) * G_c(r2)*G_d(r2)
!>
!> Base case:
!>   [ss|ss]^(m) = (2*pi^{5/2}) / (p*q*sqrt(p+q)) * K_AB * K_CD * F_m(T)
!>   where T = eta * |P-Q|^2, eta = p*q/(p+q)
!>
!> Bra VRR (ket = s on both sides):
!>   [a+1_i,0|f,0]^(m) = X_PA_i * V^(m) + X_WP_i * V^(m+1)
!>       + a_i/(2p) * [V^(m)(a-1) - (eta/p)*V^(m+1)(a-1)]
!>       + f_i/(2(p+q)) * V^(m+1)(a, f-1)
!>
!> Ket VRR:
!>   [e,0|f+1_i,0]^(m) = X_QC_i * V^(m) + X_WQ_i * V^(m+1)
!>       + f_i/(2q) * [V^(m)(f-1) - (eta/q)*V^(m+1)(f-1)]
!>       + e_i/(2(p+q)) * V^(m+1)(e-1, f)
!>
!> HRR (bra): (a,b+1_i|c,d) = (a+1_i,b|c,d) + X_AB_i * (a,b|c,d)
!> HRR (ket): (a,b|c,d+1_i) = (a,b|c+1_i,d) + X_CD_i * (a,b|c,d)
module eri
  use precision,     only: dp, pi, max_L, max_cart
  use basis,         only: shell_t, gpt_data_t, shell_pair_gpt, &
                            normalization_constant, n_cart, cart_components
  use boys_function, only: boys_array
  implicit none
  private
  public :: eri_shell_quartet

  integer, parameter :: L_max_total = 4 * max_L   ! max total ang. mom. across 4 centres
  integer, parameter :: L_max_pair  = 2 * max_L    ! max per bra or ket pair
  integer, parameter :: m_max_total = L_max_total

contains

  !> Compute all ERIs for a shell quartet (a, b | c, d).
  !>
  !> Returns ERI_out(ia, ib, ic, id) for all Cartesian components.
  subroutine eri_shell_quartet(shell_a, shell_b, shell_c, shell_d, ERI_out)
    type(shell_t), intent(in) :: shell_a, shell_b, shell_c, shell_d
    real(dp), intent(out) :: ERI_out(n_cart(shell_a%L), n_cart(shell_b%L), &
                                      n_cart(shell_c%L), n_cart(shell_d%L))

    integer  :: La, Lb, Lc, Ld, L_bra, L_ket, L_all
    integer  :: ipa, ipb, ipc, ipd
    integer  :: ic_a, ic_b, ic_c, ic_d, nc_a, nc_b, nc_c, nc_d
    integer  :: idx_a(3, max_cart), idx_b(3, max_cart)
    integer  :: idx_c(3, max_cart), idx_d(3, max_cart)
    integer  :: ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz
    real(dp) :: alpha, beta, gamma_val, delta_val
    real(dp) :: da, db, dc, dd, Na, Nb, Nc, Nd, weight
    type(gpt_data_t) :: gpt_ab, gpt_cd
    real(dp) :: p, q, eta, T_arg, prefactor
    real(dp) :: P_cen(3), Q_cen(3), W(3), X_WP(3), X_WQ(3), X_AB(3), X_CD(3)
    real(dp) :: PQ(3)

    ! VRR workspace: V(m, ex,ey,ez, fx,fy,fz)
    ! For simplicity, use flattened (e|f) with m-auxiliary
    real(dp) :: V_vrr(0:m_max_total, 0:L_max_pair, 0:L_max_pair, 0:L_max_pair, &
                                      0:L_max_pair, 0:L_max_pair, 0:L_max_pair)

    real(dp) :: F(0:m_max_total)

    La = shell_a%L; Lb = shell_b%L; Lc = shell_c%L; Ld = shell_d%L
    L_bra = La + Lb; L_ket = Lc + Ld; L_all = L_bra + L_ket

    call cart_components(La, idx_a, nc_a)
    call cart_components(Lb, idx_b, nc_b)
    call cart_components(Lc, idx_c, nc_c)
    call cart_components(Ld, idx_d, nc_d)

    X_AB = shell_a%center - shell_b%center
    X_CD = shell_c%center - shell_d%center

    ERI_out = 0.0_dp

    ! Loop over bra primitive pairs
    do ipa = 1, shell_a%nprim
      alpha = shell_a%exponents(ipa)
      da    = shell_a%coefficients(ipa)
      do ipb = 1, shell_b%nprim
        beta = shell_b%exponents(ipb)
        db   = shell_b%coefficients(ipb)

        call shell_pair_gpt(alpha, shell_a%center, beta, shell_b%center, gpt_ab)
        p = gpt_ab%p_exp
        P_cen = gpt_ab%P_center

        ! Loop over ket primitive pairs
        do ipc = 1, shell_c%nprim
          gamma_val = shell_c%exponents(ipc)
          dc        = shell_c%coefficients(ipc)
          do ipd = 1, shell_d%nprim
            delta_val = shell_d%exponents(ipd)
            dd        = shell_d%coefficients(ipd)

            call shell_pair_gpt(gamma_val, shell_c%center, delta_val, shell_d%center, gpt_cd)
            q = gpt_cd%p_exp
            Q_cen = gpt_cd%P_center

            ! Combined quantities
            eta = p * q / (p + q)
            PQ = P_cen - Q_cen
            T_arg = eta * sum(PQ**2)
            W = (p * P_cen + q * Q_cen) / (p + q)
            X_WP = W - P_cen
            X_WQ = W - Q_cen

            ! Boys function
            call boys_array(T_arg, L_all, F)

            ! Base case
            prefactor = 2.0_dp * pi**2.5_dp / (p * q * sqrt(p + q)) &
                        * gpt_ab%K_AB * gpt_cd%K_AB

            V_vrr = 0.0_dp
            call eri_base_case(prefactor, F, L_all, V_vrr)

            ! Bra VRR: build [e,0|0,0]^(m) for |e| = 0..L_bra
            call eri_bra_vrr(gpt_ab%X_PA, X_WP, p, eta, L_bra, L_all, V_vrr)

            ! Ket VRR: build [e,0|f,0]^(m) for |f| = 0..L_ket
            call eri_ket_vrr(gpt_cd%X_PA, X_WQ, q, eta, L_bra, L_ket, L_all, V_vrr)

            ! Contract + double HRR
            do ic_d = 1, nc_d
              dx = idx_d(1, ic_d); dy = idx_d(2, ic_d); dz = idx_d(3, ic_d)
              Nd = normalization_constant(delta_val, dx, dy, dz)
              do ic_c = 1, nc_c
                cx = idx_c(1, ic_c); cy = idx_c(2, ic_c); cz = idx_c(3, ic_c)
                Nc = normalization_constant(gamma_val, cx, cy, cz)
                do ic_b = 1, nc_b
                  bx = idx_b(1, ic_b); by = idx_b(2, ic_b); bz = idx_b(3, ic_b)
                  Nb = normalization_constant(beta, bx, by, bz)
                  do ic_a = 1, nc_a
                    ax = idx_a(1, ic_a); ay = idx_a(2, ic_a); az = idx_a(3, ic_a)
                    Na = normalization_constant(alpha, ax, ay, az)
                    weight = da * db * dc * dd * Na * Nb * Nc * Nd

                    ERI_out(ic_a, ic_b, ic_c, ic_d) = &
                      ERI_out(ic_a, ic_b, ic_c, ic_d) + weight * &
                      eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                                      cx, cy, cz, dx, dy, dz, X_AB, X_CD)
                  end do
                end do
              end do
            end do

          end do
        end do
      end do
    end do
  end subroutine eri_shell_quartet

  !> Base case: [ss|ss]^(m) = prefactor * F_m(T)
  subroutine eri_base_case(prefactor, F, m_max, V)
    real(dp), intent(in)    :: prefactor
    real(dp), intent(in)    :: F(0:)
    integer,  intent(in)    :: m_max
    real(dp), intent(inout) :: V(0:m_max_total, 0:L_max_pair, 0:L_max_pair, 0:L_max_pair, &
                                                 0:L_max_pair, 0:L_max_pair, 0:L_max_pair)
    integer :: m

    do m = 0, m_max
      V(m, 0, 0, 0, 0, 0, 0) = prefactor * F(m)
    end do
  end subroutine eri_base_case

  !> Bra VRR: build [e,0|0,0]^(m) for e up to L_bra.
  !> (No ket angular momentum yet, so cross-side terms vanish.)
  !>
  !> [a+1_i,0|0,0]^(m) = X_PA_i * V^(m)(a) + X_WP_i * V^(m+1)(a)
  !>   + a_i/(2p) * [V^(m)(a-1) - (eta/p)*V^(m+1)(a-1)]
  subroutine eri_bra_vrr(X_PA, X_WP, p, eta, L_bra, m_total, V)
    real(dp), intent(in)    :: X_PA(3), X_WP(3), p, eta
    integer,  intent(in)    :: L_bra, m_total
    real(dp), intent(inout) :: V(0:m_max_total, 0:L_max_pair, 0:L_max_pair, 0:L_max_pair, &
                                                 0:L_max_pair, 0:L_max_pair, 0:L_max_pair)
    integer  :: ax, ay, az, L_e, m, m_top
    real(dp) :: inv_2p, eta_over_p

    inv_2p = 0.5_dp / p
    eta_over_p = eta / p

    do L_e = 0, L_bra - 1
      m_top = m_total - L_e - 1

      do ax = L_e, 0, -1
        do ay = L_e - ax, 0, -1
          az = L_e - ax - ay

          ! Increment x
          do m = 0, m_top
            V(m, ax+1, ay, az, 0, 0, 0) = &
              X_PA(1) * V(m, ax, ay, az, 0, 0, 0) + &
              X_WP(1) * V(m+1, ax, ay, az, 0, 0, 0)
            if (ax > 0) then
              V(m, ax+1, ay, az, 0, 0, 0) = V(m, ax+1, ay, az, 0, 0, 0) + &
                real(ax, dp) * inv_2p * (V(m, ax-1, ay, az, 0, 0, 0) - &
                                          eta_over_p * V(m+1, ax-1, ay, az, 0, 0, 0))
            end if
          end do

          ! Increment y
          do m = 0, m_top
            V(m, ax, ay+1, az, 0, 0, 0) = &
              X_PA(2) * V(m, ax, ay, az, 0, 0, 0) + &
              X_WP(2) * V(m+1, ax, ay, az, 0, 0, 0)
            if (ay > 0) then
              V(m, ax, ay+1, az, 0, 0, 0) = V(m, ax, ay+1, az, 0, 0, 0) + &
                real(ay, dp) * inv_2p * (V(m, ax, ay-1, az, 0, 0, 0) - &
                                          eta_over_p * V(m+1, ax, ay-1, az, 0, 0, 0))
            end if
          end do

          ! Increment z
          do m = 0, m_top
            V(m, ax, ay, az+1, 0, 0, 0) = &
              X_PA(3) * V(m, ax, ay, az, 0, 0, 0) + &
              X_WP(3) * V(m+1, ax, ay, az, 0, 0, 0)
            if (az > 0) then
              V(m, ax, ay, az+1, 0, 0, 0) = V(m, ax, ay, az+1, 0, 0, 0) + &
                real(az, dp) * inv_2p * (V(m, ax, ay, az-1, 0, 0, 0) - &
                                          eta_over_p * V(m+1, ax, ay, az-1, 0, 0, 0))
            end if
          end do

        end do
      end do
    end do
  end subroutine eri_bra_vrr

  !> Ket VRR: build [e,0|f,0]^(m) for f up to L_ket.
  !>
  !> [e,0|f+1_i,0]^(m) = X_QC_i * V^(m)(e,f) + X_WQ_i * V^(m+1)(e,f)
  !>   + f_i/(2q) * [V^(m)(e,f-1) - (eta/q)*V^(m+1)(e,f-1)]
  !>   + e_i/(2(p+q)) * V^(m+1)(e-1, f)
  subroutine eri_ket_vrr(X_QC, X_WQ, q, eta, L_bra, L_ket, m_total, V)
    real(dp), intent(in)    :: X_QC(3), X_WQ(3), q, eta
    integer,  intent(in)    :: L_bra, L_ket, m_total
    real(dp), intent(inout) :: V(0:m_max_total, 0:L_max_pair, 0:L_max_pair, 0:L_max_pair, &
                                                 0:L_max_pair, 0:L_max_pair, 0:L_max_pair)
    integer  :: ex, ey, ez, fx, fy, fz, L_e, L_f, m, m_top
    real(dp) :: inv_2q, eta_over_q, inv_2pq

    inv_2q = 0.5_dp / q
    eta_over_q = eta / q
    inv_2pq = 0.5_dp / (q / eta)   ! 1/(2(p+q)) = eta / (2*p*q) ... let me compute correctly
    ! p + q = p*q/eta, so 1/(2(p+q)) = eta/(2*p*q)
    ! Actually: eta = p*q/(p+q), so p+q = p*q/eta
    ! Therefore 1/(2(p+q)) = eta / (2*p*q)
    ! But we don't have p here directly. Let's just compute it:
    ! We know eta = p*q/(p+q), so p+q = p*q/eta
    ! inv_2pq = 0.5_dp * eta / (... ) — we need p.
    ! Let me pass p+q as argument. For now, compute from eta and q:
    ! eta = p*q/(p+q) => p+q = p*q/eta. But we need p.
    ! Actually, eta/q = p/(p+q), so inv_2pq = eta / (2*p*q) = 1/(2*(p+q))
    ! From eta and q: p+q = p*q/eta => we need p = eta*q/(q-eta)... messy.
    ! Let me just compute it as: 1/(2(p+q)) where p+q can be obtained from
    ! the fact that eta_over_q = p/(p+q), so p+q = p/eta_over_q = (eta*q/(q-eta))/eta_over_q
    ! This is getting circular. Let me just receive p+q as parameter.
    ! For now: p/(p+q) = eta/q, so (p+q) = p*q/eta = q / (eta/q) ... no.
    ! eta = p*q/(p+q) => p+q = p*q/eta => 1/(2(p+q)) = eta/(2*p*q)
    ! But I have eta and q. I need p. From eta_over_q = p/(p+q) and p+q = p*q/eta:
    ! p/(p*q/eta) = eta/q = eta_over_q. So p = eta_over_q * p*q/eta = q * eta_over_q * p/eta
    ! This is circular. Let me just pass p+q.

    ! Actually simpler: 1/(2(p+q)) = eta/(2*p*q). We can compute p from eta_over_q * (p+q) = p.
    ! But also: eta/q = p/(p+q). And we know eta and q. So p/(p+q) = eta/q.
    ! Also: 1/(p+q) = eta/(p*q). And 1/(2(p+q)) = eta/(2pq).
    ! We can get p from: p = eta * (p+q) / q. And p+q = pq/eta. So p = (pq/eta)*eta/q = p. Circular.
    !
    ! Let me just use: 1/(2(p+q)) = (eta/q) * 1/(2p) = eta_over_q * inv_2p... but we don't have p here.
    ! OK let me restructure to pass p+q directly.
    ! For now, compute p+q = q * (1.0_dp / eta_over_q) ... nope, eta_over_q is not 1/(p+q).
    ! eta/q = p/(p+q). So p+q = p * q / eta. And p = p+q - q.
    ! From eta = p*q/(p+q): p+q = p*q/eta.
    ! p = eta * (p+q) / q = eta * p * q / (eta * q) = p. Still circular.
    !
    ! The simplest fix: 1/(2(p+q)) from eta/q (= p/(p+q)) and 1/(2q):
    ! 1/(2(p+q)) = (eta/q) * (1/(2p)). But we need p.
    ! OR: 1/(2(p+q)) = eta / (2*p*q). We know eta and q. If we knew p we'd be done.
    !
    ! Let me just receive p as a parameter to this subroutine.
    ! For now, use: p = eta * q / (q - eta)  (derived from eta = p*q/(p+q) => eta*(p+q) = p*q => eta*p + eta*q = p*q => p*(q-eta) = eta*q)

    block
      real(dp) :: p_val, pq_sum
      p_val = eta * q / (q - eta)
      pq_sum = p_val + q
      inv_2pq = 0.5_dp / pq_sum
    end block

    do L_f = 0, L_ket - 1
      do L_e = 0, L_bra
        m_top = m_total - L_e - L_f - 1

        do ex = L_e, 0, -1
          do ey = L_e - ex, 0, -1
            ez = L_e - ex - ey

            do fx = L_f, 0, -1
              do fy = L_f - fx, 0, -1
                fz = L_f - fx - fy

                ! Increment fx
                do m = 0, m_top
                  V(m, ex, ey, ez, fx+1, fy, fz) = &
                    X_QC(1) * V(m, ex, ey, ez, fx, fy, fz) + &
                    X_WQ(1) * V(m+1, ex, ey, ez, fx, fy, fz)
                  if (fx > 0) then
                    V(m, ex, ey, ez, fx+1, fy, fz) = V(m, ex, ey, ez, fx+1, fy, fz) + &
                      real(fx, dp) * inv_2q * (V(m, ex, ey, ez, fx-1, fy, fz) - &
                                                eta_over_q * V(m+1, ex, ey, ez, fx-1, fy, fz))
                  end if
                  if (ex > 0) then
                    V(m, ex, ey, ez, fx+1, fy, fz) = V(m, ex, ey, ez, fx+1, fy, fz) + &
                      real(ex, dp) * inv_2pq * V(m+1, ex-1, ey, ez, fx, fy, fz)
                  end if
                end do

                ! Increment fy
                do m = 0, m_top
                  V(m, ex, ey, ez, fx, fy+1, fz) = &
                    X_QC(2) * V(m, ex, ey, ez, fx, fy, fz) + &
                    X_WQ(2) * V(m+1, ex, ey, ez, fx, fy, fz)
                  if (fy > 0) then
                    V(m, ex, ey, ez, fx, fy+1, fz) = V(m, ex, ey, ez, fx, fy+1, fz) + &
                      real(fy, dp) * inv_2q * (V(m, ex, ey, ez, fx, fy-1, fz) - &
                                                eta_over_q * V(m+1, ex, ey, ez, fx, fy-1, fz))
                  end if
                  if (ey > 0) then
                    V(m, ex, ey, ez, fx, fy+1, fz) = V(m, ex, ey, ez, fx, fy+1, fz) + &
                      real(ey, dp) * inv_2pq * V(m+1, ex, ey-1, ez, fx, fy, fz)
                  end if
                end do

                ! Increment fz
                do m = 0, m_top
                  V(m, ex, ey, ez, fx, fy, fz+1) = &
                    X_QC(3) * V(m, ex, ey, ez, fx, fy, fz) + &
                    X_WQ(3) * V(m+1, ex, ey, ez, fx, fy, fz)
                  if (fz > 0) then
                    V(m, ex, ey, ez, fx, fy, fz+1) = V(m, ex, ey, ez, fx, fy, fz+1) + &
                      real(fz, dp) * inv_2q * (V(m, ex, ey, ez, fx, fy, fz-1) - &
                                                eta_over_q * V(m+1, ex, ey, ez, fx, fy, fz-1))
                  end if
                  if (ez > 0) then
                    V(m, ex, ey, ez, fx, fy, fz+1) = V(m, ex, ey, ez, fx, fy, fz+1) + &
                      real(ez, dp) * inv_2pq * V(m+1, ex, ey, ez-1, fx, fy, fz)
                  end if
                end do

              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine eri_ket_vrr

  !> Double HRR: bra HRR then ket HRR, applied recursively per element.
  !>
  !> Bra: (a,b+1_i|c,d) = (a+1_i,b|c,d) + X_AB_i * (a,b|c,d)
  !> Ket: (a,b|c,d+1_i) = (a,b|c+1_i,d) + X_CD_i * (a,b|c,d)
  recursive function eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                                      cx, cy, cz, dx, dy, dz, X_AB, X_CD) result(val)
    real(dp), intent(in) :: V_vrr(0:m_max_total, 0:L_max_pair, 0:L_max_pair, 0:L_max_pair, &
                                                   0:L_max_pair, 0:L_max_pair, 0:L_max_pair)
    integer,  intent(in) :: ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz
    real(dp), intent(in) :: X_AB(3), X_CD(3)
    real(dp) :: val

    ! First reduce b to zero (bra HRR), then reduce d to zero (ket HRR)

    ! Ket HRR: reduce d
    if (dx > 0) then
      val = eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                            cx+1, cy, cz, dx-1, dy, dz, X_AB, X_CD) &
          + X_CD(1) * eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                                       cx, cy, cz, dx-1, dy, dz, X_AB, X_CD)
      return
    else if (dy > 0) then
      val = eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                            cx, cy+1, cz, dx, dy-1, dz, X_AB, X_CD) &
          + X_CD(2) * eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                                       cx, cy, cz, dx, dy-1, dz, X_AB, X_CD)
      return
    else if (dz > 0) then
      val = eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                            cx, cy, cz+1, dx, dy, dz-1, X_AB, X_CD) &
          + X_CD(3) * eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz, &
                                       cx, cy, cz, dx, dy, dz-1, X_AB, X_CD)
      return
    end if

    ! d = (0,0,0). Now bra HRR: reduce b
    if (bx > 0) then
      val = eri_hrr_element(V_vrr, ax+1, ay, az, bx-1, by, bz, &
                            cx, cy, cz, 0, 0, 0, X_AB, X_CD) &
          + X_AB(1) * eri_hrr_element(V_vrr, ax, ay, az, bx-1, by, bz, &
                                       cx, cy, cz, 0, 0, 0, X_AB, X_CD)
      return
    else if (by > 0) then
      val = eri_hrr_element(V_vrr, ax, ay+1, az, bx, by-1, bz, &
                            cx, cy, cz, 0, 0, 0, X_AB, X_CD) &
          + X_AB(2) * eri_hrr_element(V_vrr, ax, ay, az, bx, by-1, bz, &
                                       cx, cy, cz, 0, 0, 0, X_AB, X_CD)
      return
    else if (bz > 0) then
      val = eri_hrr_element(V_vrr, ax, ay, az+1, bx, by, bz-1, &
                            cx, cy, cz, 0, 0, 0, X_AB, X_CD) &
          + X_AB(3) * eri_hrr_element(V_vrr, ax, ay, az, bx, by, bz-1, &
                                       cx, cy, cz, 0, 0, 0, X_AB, X_CD)
      return
    end if

    ! b = d = (0,0,0): base case — directly from VRR, m=0
    val = V_vrr(0, ax, ay, az, cx, cy, cz)
  end function eri_hrr_element

end module eri

!> Test harness for rhf-lib.
!>
!> Runs the numerical test cases from the reference document to verify
!> the integral implementations.
program rhf_test
  use precision,  only: dp, pi
  use basis,      only: shell_t, normalization_constant, n_cart, normalize_shell
  use overlap,    only: overlap_shell_pair
  use kinetic,    only: kinetic_shell_pair
  use nuclear,    only: nuclear_shell_pair
  use eri,        only: eri_shell_quartet
  implicit none

  integer :: n_pass, n_fail

  n_pass = 0
  n_fail = 0

  write(*,'(A)') '=================================================='
  write(*,'(A)') ' rhf-lib test suite'
  write(*,'(A)') '=================================================='
  write(*,*)

  call test_normalization()
  call test_overlap_primitive()
  call test_overlap_contracted()
  call test_kinetic_primitive()
  call test_kinetic_contracted()
  call test_nuclear_primitive()
  call test_nuclear_contracted()
  call test_eri_primitive()
  call test_eri_contracted()

  write(*,*)
  write(*,'(A)') '=================================================='
  write(*,'(A,I3,A,I3,A)') ' Results: ', n_pass, ' passed, ', n_fail, ' failed'
  write(*,'(A)') '=================================================='

  if (n_fail > 0) stop 1

contains

  subroutine check(name, computed, expected, tol)
    character(len=*), intent(in) :: name
    real(dp),         intent(in) :: computed, expected, tol
    real(dp) :: err

    err = abs(computed - expected)
    if (err < tol) then
      write(*,'(A,A,A,ES12.5,A,ES12.5)') '  PASS: ', name, '  got=', computed, '  exp=', expected
      n_pass = n_pass + 1
    else
      write(*,'(A,A,A,ES12.5,A,ES12.5,A,ES8.1)') &
        '  FAIL: ', name, '  got=', computed, '  exp=', expected, '  err=', err
      n_fail = n_fail + 1
    end if
  end subroutine check

  ! ================================================================
  ! Test: Normalization constants
  ! ================================================================
  subroutine test_normalization()
    real(dp) :: N_s, N_dxx, N_dxy, ratio

    write(*,'(A)') 'Normalization constants:'

    ! s-type: N(alpha=1, s) = (2/pi)^{3/4} * (2*alpha)^{3/4}
    N_s = normalization_constant(1.0_dp, 0, 0, 0)
    call check('N(1.0, s)', N_s, (2.0_dp / pi)**0.75_dp * 2.0_dp**0.75_dp, 1e-10_dp)

    ! d_xx vs d_xy: N(d_xy) = sqrt(3) * N(d_xx)
    N_dxx = normalization_constant(1.0_dp, 2, 0, 0)
    N_dxy = normalization_constant(1.0_dp, 1, 1, 0)
    ratio = N_dxy / N_dxx
    call check('N(dxy)/N(dxx) = sqrt(3)', ratio, sqrt(3.0_dp), 1e-10_dp)

    write(*,*)
  end subroutine test_normalization

  ! ================================================================
  ! Test: Primitive overlap integrals
  ! ================================================================
  subroutine test_overlap_primitive()
    type(shell_t) :: sa, sb
    real(dp) :: S(6, 6)  ! up to d-shell
    real(dp) :: A(3), B(3)

    write(*,'(A)') 'Primitive overlap integrals (A=(0,0,0), B=(1,0,0), alpha=1.0, beta=0.5):'

    A = [0.0_dp, 0.0_dp, 0.0_dp]
    B = [1.0_dp, 0.0_dp, 0.0_dp]

    ! (s|s) test
    sa = make_primitive_shell(A, 0, 1.0_dp)
    sb = make_primitive_shell(B, 0, 0.5_dp)
    call overlap_shell_pair(sa, sb, S(1:1, 1:1))
    call check('(s|s) unnorm', S(1,1) / &
      (normalization_constant(1.0_dp, 0,0,0) * normalization_constant(0.5_dp, 0,0,0)), &
      2.1718_dp, 0.001_dp)

    ! (p_x|s) test
    sa = make_primitive_shell(A, 1, 1.0_dp)
    sb = make_primitive_shell(B, 0, 0.5_dp)
    call overlap_shell_pair(sa, sb, S(1:3, 1:1))
    call check('(px|s) unnorm', S(1,1) / &
      (normalization_constant(1.0_dp, 1,0,0) * normalization_constant(0.5_dp, 0,0,0)), &
      0.7239_dp, 0.001_dp)

    ! (p_x|p_x) test
    sa = make_primitive_shell(A, 1, 1.0_dp)
    sb = make_primitive_shell(B, 1, 0.5_dp)
    call overlap_shell_pair(sa, sb, S(1:3, 1:3))
    call check('(px|px) unnorm', S(1,1) / &
      (normalization_constant(1.0_dp, 1,0,0) * normalization_constant(0.5_dp, 1,0,0)), &
      0.2413_dp, 0.001_dp)

    write(*,*)
  end subroutine test_overlap_primitive

  ! ================================================================
  ! Test: Contracted overlap (STO-3G H2)
  ! ================================================================
  subroutine test_overlap_contracted()
    type(shell_t) :: sa, sb
    real(dp) :: S(1, 1)

    write(*,'(A)') 'Contracted overlap (STO-3G H2, R=1.4 bohr):'

    sa = make_sto3g_h1s([0.0_dp, 0.0_dp, 0.0_dp])
    sb = make_sto3g_h1s([0.0_dp, 0.0_dp, 1.4_dp])
    call overlap_shell_pair(sa, sb, S)
    call check('S_12 (STO-3G H2)', S(1,1), 0.6595_dp, 0.001_dp)

    write(*,*)
  end subroutine test_overlap_contracted

  ! ================================================================
  ! Test: Primitive kinetic integrals
  ! ================================================================
  subroutine test_kinetic_primitive()
    type(shell_t) :: sa, sb
    real(dp) :: T(3, 3)
    real(dp) :: Na, Nb

    write(*,'(A)') 'Primitive kinetic integrals (A=(0,0,0), B=(1,0,0), alpha=1.0, beta=0.5):'

    ! T(s|s) test
    sa = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 0, 1.0_dp)
    sb = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 0, 0.5_dp)
    call kinetic_shell_pair(sa, sb, T(1:1, 1:1))
    Na = normalization_constant(1.0_dp, 0, 0, 0)
    Nb = normalization_constant(0.5_dp, 0, 0, 0)
    call check('T(s|s) unnorm', T(1,1) / (Na * Nb), 1.6892_dp, 0.001_dp)

    ! T(p_x|s) test
    sa = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 1, 1.0_dp)
    sb = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 0, 0.5_dp)
    call kinetic_shell_pair(sa, sb, T(1:3, 1:1))
    Na = normalization_constant(1.0_dp, 1, 0, 0)
    Nb = normalization_constant(0.5_dp, 0, 0, 0)
    call check('T(px|s) unnorm', T(1,1) / (Na * Nb), 1.0457_dp, 0.001_dp)

    ! T(p_x|p_x) test
    sa = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 1, 1.0_dp)
    sb = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 1, 0.5_dp)
    call kinetic_shell_pair(sa, sb, T(1:3, 1:3))
    Na = normalization_constant(1.0_dp, 1, 0, 0)
    Nb = normalization_constant(0.5_dp, 1, 0, 0)
    call check('T(px|px) unnorm', T(1,1) / (Na * Nb), 0.0268_dp, 0.001_dp)

    write(*,*)
  end subroutine test_kinetic_primitive

  ! ================================================================
  ! Test: Contracted kinetic (STO-3G H2)
  ! ================================================================
  subroutine test_kinetic_contracted()
    type(shell_t) :: sa, sb
    real(dp) :: T(1, 1)

    write(*,'(A)') 'Contracted kinetic (STO-3G H2, R=1.4 bohr):'

    sa = make_sto3g_h1s([0.0_dp, 0.0_dp, 0.0_dp])
    sb = make_sto3g_h1s([0.0_dp, 0.0_dp, 1.4_dp])
    call kinetic_shell_pair(sa, sb, T)
    call check('T_12 (STO-3G H2)', T(1,1), 0.2365_dp, 0.001_dp)

    write(*,*)
  end subroutine test_kinetic_contracted

  ! ================================================================
  ! Test: Primitive nuclear integrals
  ! ================================================================
  subroutine test_nuclear_primitive()
    type(shell_t) :: sa, sb
    real(dp) :: V(3, 3)
    real(dp) :: C(3), Na, Nb

    write(*,'(A)') 'Primitive nuclear integrals (A=(0,0,0), B=(1,0,0), C=A, alpha=1.0, beta=0.5):'

    C = [0.0_dp, 0.0_dp, 0.0_dp]

    ! V(s|s) test
    sa = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 0, 1.0_dp)
    sb = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 0, 0.5_dp)
    call nuclear_shell_pair(sa, sb, C, V(1:1, 1:1))
    Na = normalization_constant(1.0_dp, 0, 0, 0)
    Nb = normalization_constant(0.5_dp, 0, 0, 0)
    call check('V(s|s) unnorm', V(1,1) / (Na * Nb), 2.8427_dp, 0.001_dp)

    ! V(p_x|s) test
    sa = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 1, 1.0_dp)
    sb = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 0, 0.5_dp)
    call nuclear_shell_pair(sa, sb, C, V(1:3, 1:1))
    Na = normalization_constant(1.0_dp, 1, 0, 0)
    Nb = normalization_constant(0.5_dp, 0, 0, 0)
    call check('V(px|s) unnorm', V(1,1) / (Na * Nb), 0.6455_dp, 0.001_dp)

    ! V(p_x|p_x) via HRR
    sa = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 1, 1.0_dp)
    sb = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 1, 0.5_dp)
    call nuclear_shell_pair(sa, sb, C, V(1:3, 1:3))
    Na = normalization_constant(1.0_dp, 1, 0, 0)
    Nb = normalization_constant(0.5_dp, 1, 0, 0)
    call check('V(px|px) unnorm', V(1,1) / (Na * Nb), 0.1737_dp, 0.001_dp)

    write(*,*)
  end subroutine test_nuclear_primitive

  ! ================================================================
  ! Test: Contracted nuclear (STO-3G H2)
  ! ================================================================
  subroutine test_nuclear_contracted()
    type(shell_t) :: sa, sb
    real(dp) :: V_A(1, 1), V_B(1, 1), V_total(1, 1)
    real(dp) :: A(3), B(3)

    write(*,'(A)') 'Contracted nuclear attraction (STO-3G H2, R=1.4 bohr):'

    A = [0.0_dp, 0.0_dp, 0.0_dp]
    B = [0.0_dp, 0.0_dp, 1.4_dp]

    sa = make_sto3g_h1s(A)
    sb = make_sto3g_h1s(B)

    ! V_12 = -(1|V_A|2) - (1|V_B|2)
    call nuclear_shell_pair(sa, sb, A, V_A)
    call nuclear_shell_pair(sa, sb, B, V_B)
    V_total(1,1) = -(V_A(1,1) + V_B(1,1))
    call check('V_12 (STO-3G H2)', V_total(1,1), -1.1950_dp, 0.001_dp)

    ! V_11 = -(1|V_A|1) - (1|V_B|1)
    call nuclear_shell_pair(sa, sa, A, V_A)
    call nuclear_shell_pair(sa, sa, B, V_B)
    V_total(1,1) = -(V_A(1,1) + V_B(1,1))
    call check('V_11 (STO-3G H2)', V_total(1,1), -1.8803_dp, 0.001_dp)

    write(*,*)
  end subroutine test_nuclear_contracted

  ! ================================================================
  ! Test: Primitive ERI
  ! ================================================================
  subroutine test_eri_primitive()
    type(shell_t) :: sa, sb, sc, sd
    real(dp) :: ERI(1, 1, 1, 1)
    real(dp) :: Na, Nb, Nc, Nd

    write(*,'(A)') 'Primitive ERI (A=B=(0,0,0), C=D=(1,0,0)):'
    write(*,'(A)') '  alpha=1.0, beta=0.5, gamma=0.8, delta=0.6'

    sa = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 0, 1.0_dp)
    sb = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 0, 0.5_dp)
    sc = make_primitive_shell([0.0_dp, 0.0_dp, 0.0_dp], 0, 0.8_dp)
    sd = make_primitive_shell([1.0_dp, 0.0_dp, 0.0_dp], 0, 0.6_dp)

    call eri_shell_quartet(sa, sb, sc, sd, ERI)
    Na = normalization_constant(1.0_dp, 0, 0, 0)
    Nb = normalization_constant(0.5_dp, 0, 0, 0)
    Nc = normalization_constant(0.8_dp, 0, 0, 0)
    Nd = normalization_constant(0.6_dp, 0, 0, 0)
    call check('[ss|ss]^0 unnorm', ERI(1,1,1,1) / (Na * Nb * Nc * Nd), 4.9644_dp, 0.01_dp)

    write(*,*)
  end subroutine test_eri_primitive

  ! ================================================================
  ! Test: Contracted ERI (STO-3G H2)
  ! ================================================================
  subroutine test_eri_contracted()
    type(shell_t) :: sa, sb
    real(dp) :: ERI_11_11(1,1,1,1), ERI_11_22(1,1,1,1)
    real(dp) :: ERI_11_12(1,1,1,1), ERI_12_12(1,1,1,1)

    write(*,'(A)') 'Contracted ERI (STO-3G H2, R=1.4 bohr):'

    sa = make_sto3g_h1s([0.0_dp, 0.0_dp, 0.0_dp])
    sb = make_sto3g_h1s([0.0_dp, 0.0_dp, 1.4_dp])

    call eri_shell_quartet(sa, sa, sa, sa, ERI_11_11)
    call check('(11|11)', ERI_11_11(1,1,1,1), 0.7746_dp, 0.001_dp)

    call eri_shell_quartet(sa, sa, sb, sb, ERI_11_22)
    call check('(11|22)', ERI_11_22(1,1,1,1), 0.5697_dp, 0.001_dp)

    call eri_shell_quartet(sa, sa, sa, sb, ERI_11_12)
    call check('(11|12)', ERI_11_12(1,1,1,1), 0.4441_dp, 0.001_dp)

    call eri_shell_quartet(sa, sb, sa, sb, ERI_12_12)
    call check('(12|12)', ERI_12_12(1,1,1,1), 0.2971_dp, 0.001_dp)

    write(*,*)
  end subroutine test_eri_contracted

  ! ================================================================
  ! Helper: Create a shell with a single primitive
  ! ================================================================
  function make_primitive_shell(center, L, alpha) result(s)
    real(dp), intent(in) :: center(3), alpha
    integer,  intent(in) :: L
    type(shell_t) :: s

    s%center = center
    s%L = L
    s%nprim = 1
    s%exponents(1) = alpha
    s%coefficients(1) = 1.0_dp
  end function make_primitive_shell

  ! ================================================================
  ! Helper: STO-3G hydrogen 1s shell
  ! ================================================================
  function make_sto3g_h1s(center) result(s)
    real(dp), intent(in) :: center(3)
    type(shell_t) :: s

    s%center = center
    s%L = 0
    s%nprim = 3
    s%exponents(1) = 3.42525091_dp
    s%exponents(2) = 0.62353014_dp
    s%exponents(3) = 0.16885540_dp
    s%coefficients(1) = 0.15432897_dp
    s%coefficients(2) = 0.53532814_dp
    s%coefficients(3) = 0.44463454_dp
    call normalize_shell(s)
  end function make_sto3g_h1s

end program rhf_test

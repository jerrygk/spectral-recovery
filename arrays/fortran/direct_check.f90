! Independent check of the decorated-energy collisions by direct diagonalisation.
!
! For each graph we build the full adjacency matrix of the decorated graph,
! take every eigenvalue with LAPACK (dsyev, eigenvalues only) and add up their
! absolute values. No energy formula is used to get these numbers. The formula
! values are printed next to them only as a cross-check.
!
! A disjoint union is diagonalised one component at a time, because its spectrum
! is the union of the spectra of its components. Each distinct component is
! diagonalised once and its energy is multiplied by the number of copies.
!
! Decorations, for a graph G on n vertices:
!   pendant : G o K_r-bar, every vertex gets r new leaves         (n(r+1) vertices)
!   ring    : G o C_r, every vertex is joined to all vertices of
!             its own new r-cycle                                   (n(r+1) vertices)
!
! Build and run:
!   gfortran -O2 direct_check.f90 -framework Accelerate -o direct_check
!   ./direct_check | tee direct_check.txt
program direct_check
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
  integer :: r
  real(dp) :: eg, eh, fg, fh
  ! Edge lists of the eight-vertex pair (vertex 4 of H is isolated).
  integer, parameter :: g8(2, 12) = reshape([1, 4, 2, 5, 3, 5, 2, 6, 3, 6, 5, 6, &
                                             1, 7, 2, 7, 4, 7, 1, 8, 3, 8, 4, 8], [2, 12])
  integer, parameter :: h8(2, 14) = reshape([1, 5, 2, 5, 3, 5, 1, 6, 2, 6, 3, 6, 1, 7, &
                                             2, 7, 3, 7, 5, 7, 1, 8, 2, 8, 3, 8, 6, 8], [2, 14])

  write (*, '(a)') 'Direct diagonalisation of decorated graphs (LAPACK dsyev, eigenvalues only)'

  ! ---------------------------------------------------------------- 1
  write (*, '(/a)') '1. Benzene C6 versus two triangles 2K3 (n = 6)'
  write (*, '(a)') '   Base spectra:'
  call print_spectrum('   C6 ', cycle_graph(6))
  call print_spectrum('   2K3', two_triangles())
  write (*, '(a)') '   Pendant probe at r = 1..11 (2n - 1 samples): equal at every r'
  write (*, '(a)') '     r        E(C6 o Kr)          E(2K3 o Kr)         difference   formula error'
  do r = 1, 11
    eg = energy(decorate(cycle_graph(6), r, .false.))
    eh = energy(decorate(two_triangles(), r, .false.))
    fg = pendant_formula([2.0_dp, 1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp, -2.0_dp], r)
    write (*, '(i6, 2f20.12, es14.3, es14.3)') r, eg, eh, eg - eh, max(abs(eg - fg), abs(eh - fg))
  end do
  write (*, '(a)') '   Ring probe at r = 10..20 (r >= max(3, 2n - 2)): different at every r'
  write (*, '(a)') '     r        E(C6 o Cr)          E(2K3 o Cr)         difference   formula error'
  do r = 10, 20
    eg = energy(decorate(cycle_graph(6), r, .true.))
    eh = energy(decorate(two_triangles(), r, .true.))
    fg = ring_formula([2.0_dp, 1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp, -2.0_dp], r)
    fh = ring_formula([2.0_dp, 2.0_dp, -1.0_dp, -1.0_dp, -1.0_dp, -1.0_dp], r)
    write (*, '(i6, 2f20.12, es14.3, es14.3)') r, eg, eh, eg - eh, max(abs(eg - fg), abs(eh - fh))
  end do

  ! ---------------------------------------------------------------- 2
  write (*, '(/a)') '2. One-sample collision: G = K_{3,4} + 2K_2 versus H = K_{2,8} + K_1 (n = 11)'
  write (*, '(a)') '   Sample r = 1, where both energies should equal 18 + 4 sqrt(5); r = 2..4 are off-sample'
  write (*, '(a)') '     r        E(G o Kr)           E(H o Kr)           difference   formula error'
  do r = 1, 4
    eg = energy(decorate(kpq(3, 4), r, .false.)) + 2 * energy(decorate(kpq(1, 1), r, .false.))
    eh = energy(decorate(kpq(2, 8), r, .false.)) + energy(decorate(kpq(0, 1), r, .false.))
    fg = 2 * sqrt(12.0_dp + 4 * r) + 4 * sqrt(1.0_dp + 4 * r) + 5 * sqrt(4.0_dp * r)
    fh = 2 * sqrt(16.0_dp + 4 * r) + 9 * sqrt(4.0_dp * r)
    write (*, '(i6, 2f20.12, es14.3, es14.3)') r, eg, eh, eg - eh, max(abs(eg - fg), abs(eh - fh))
  end do
  write (*, '(a, f20.12)') '   18 + 4 sqrt(5) =', 18 + 4 * sqrt(5.0_dp)

  ! ---------------------------------------------------------------- 3
  write (*, '(/a)') '3. Two-sample collision: G = 5 K_{1,33} + K_{1,273} versus H = 4 K_{1,105} + 20 K_1 (n = 444)'
  write (*, '(a)') '   Samples r = 4 and r = 64; r = 5 is off-sample'
  write (*, '(a)') '     r        E(G o Kr)           E(H o Kr)           difference   formula error'
  do r = 4, 5
    call two_sample_row(r)
  end do
  call two_sample_row(64)

  ! ---------------------------------------------------------------- 4
  write (*, '(/a)') '4. One-sample collision on eight vertices: G = two diamonds joined by two edges'
  write (*, '(a)') '   versus H = K_{3,4} with a perfect matching on its four-vertex side, plus K_1'
  write (*, '(a)') '   Sample r = 1, where both energies should equal 6 + sqrt(13) + 5 sqrt(5); r = 2..4 are off-sample'
  write (*, '(a)') '   Base spectra:'
  call print_spectrum('   G  ', from_edges(8, g8))
  call print_spectrum('   H  ', from_edges(8, h8))
  write (*, '(a)') '     r        E(G o Kr)           E(H o Kr)           difference   formula error'
  do r = 1, 4
    eg = energy(decorate(from_edges(8, g8), r, .false.))
    eh = energy(decorate(from_edges(8, h8), r, .false.))
    fg = sqrt(9.0_dp + 4 * r) + 2 * sqrt(5.0_dp + 4 * r) + 5 * sqrt(1.0_dp + 4 * r)
    fh = sqrt(16.0_dp + 4 * r) + sqrt(9.0_dp + 4 * r) + 3 * sqrt(1.0_dp + 4 * r) + 3 * sqrt(4.0_dp * r)
    write (*, '(i6, 2f20.12, es14.3, es14.3)') r, eg, eh, eg - eh, max(abs(eg - fg), abs(eh - fh))
  end do
  write (*, '(a, f20.12)') '   6 + sqrt(13) + 5 sqrt(5) =', 6 + sqrt(13.0_dp) + 5 * sqrt(5.0_dp)

contains

  subroutine two_sample_row(r)
    integer, intent(in) :: r
    real(dp) :: eg, eh, fg, fh
    eg = 5 * energy(decorate(kpq(1, 33), r, .false.)) + energy(decorate(kpq(1, 273), r, .false.))
    eh = 4 * energy(decorate(kpq(1, 105), r, .false.)) + 20 * energy(decorate(kpq(0, 1), r, .false.))
    fg = 5 * star_formula(33, r) + star_formula(273, r)
    fh = 4 * star_formula(105, r) + 20 * star_formula(0, r)
    write (*, '(i6, 2f20.10, es14.3, es14.3)') r, eg, eh, eg - eh, max(abs(eg - fg), abs(eh - fh))
  end subroutine two_sample_row

  ! Sum of absolute eigenvalues of a symmetric matrix, by LAPACK dsyev.
  real(dp) function energy(a) result(e)
    real(dp), intent(in) :: a(:, :)
    real(dp), allocatable :: m(:, :), w(:), work(:)
    real(dp) :: query(1)
    integer :: n, info, lwork
    n = size(a, 1)
    m = a
    allocate (w(n))
    call dsyev('N', 'U', n, m, n, w, query, -1, info)
    lwork = int(query(1))
    allocate (work(lwork))
    call dsyev('N', 'U', n, m, n, w, work, lwork, info)
    if (info /= 0) error stop 'dsyev failed'
    e = sum(abs(w))
  end function energy

  ! Decorate every vertex: r pendant leaves, or (ring) a new r-cycle joined to it.
  function decorate(a, r, ring) result(b)
    real(dp), intent(in) :: a(:, :)
    integer, intent(in) :: r
    logical, intent(in) :: ring
    real(dp), allocatable :: b(:, :)
    integer :: n, i, k, base, x, y
    n = size(a, 1)
    allocate (b(n * (r + 1), n * (r + 1)))
    b = 0
    b(1:n, 1:n) = a
    do i = 1, n
      base = n + (i - 1) * r
      do k = 1, r
        b(i, base + k) = 1
        b(base + k, i) = 1
        if (ring) then
          x = base + k
          y = base + mod(k, r) + 1
          b(x, y) = 1
          b(y, x) = 1
        end if
      end do
    end do
  end function decorate

  ! Complete bipartite graph K_{p,q}. K_{0,1} is a single vertex K_1, K_{1,m} a star.
  function kpq(p, q) result(a)
    integer, intent(in) :: p, q
    real(dp), allocatable :: a(:, :)
    integer :: i, j
    allocate (a(p + q, p + q))
    a = 0
    do i = 1, p
      do j = p + 1, p + q
        a(i, j) = 1
        a(j, i) = 1
      end do
    end do
  end function kpq

  ! Graph on n vertices from a list of edges, one edge per column.
  function from_edges(n, e) result(a)
    integer, intent(in) :: n, e(:, :)
    real(dp), allocatable :: a(:, :)
    integer :: k
    allocate (a(n, n))
    a = 0
    do k = 1, size(e, 2)
      a(e(1, k), e(2, k)) = 1
      a(e(2, k), e(1, k)) = 1
    end do
  end function from_edges

  function cycle_graph(n) result(a)
    integer, intent(in) :: n
    real(dp), allocatable :: a(:, :)
    integer :: i, j
    allocate (a(n, n))
    a = 0
    do i = 1, n
      j = mod(i, n) + 1
      a(i, j) = 1
      a(j, i) = 1
    end do
  end function cycle_graph

  function two_triangles() result(a)
    real(dp), allocatable :: a(:, :)
    allocate (a(6, 6))
    a = 0
    a(1:3, 1:3) = 1
    a(4:6, 4:6) = 1
    a(1, 1) = 0; a(2, 2) = 0; a(3, 3) = 0
    a(4, 4) = 0; a(5, 5) = 0; a(6, 6) = 0
  end function two_triangles

  subroutine print_spectrum(label, a)
    character(*), intent(in) :: label
    real(dp), intent(in) :: a(:, :)
    real(dp), allocatable :: m(:, :), w(:), work(:)
    integer :: n, info
    n = size(a, 1)
    m = a
    allocate (w(n), work(3 * n))
    call dsyev('N', 'U', n, m, n, w, work, 3 * n, info)
    write (*, '(a, " :", *(f9.4))') label, w
  end subroutine print_spectrum

  ! Formula values, used only to cross-check the direct results.
  real(dp) function pendant_formula(mu, r)
    real(dp), intent(in) :: mu(:)
    integer, intent(in) :: r
    pendant_formula = sum(sqrt(mu**2 + 4 * r))
  end function pendant_formula

  real(dp) function ring_formula(mu, r)
    real(dp), intent(in) :: mu(:)
    integer, intent(in) :: r
    integer :: j
    real(dp) :: ec
    ec = 0
    do j = 0, r - 1
      ec = ec + abs(2 * cos(2 * pi * j / r))
    end do
    ring_formula = sum(sqrt((mu - 2)**2 + 4 * r)) + size(mu) * (ec - 2)
  end function ring_formula

  real(dp) function star_formula(m, r)
    integer, intent(in) :: m, r
    if (m == 0) then
      star_formula = 2 * sqrt(real(r, dp))
    else
      star_formula = 2 * sqrt(real(m + 4 * r, dp)) + 2 * (m - 1) * sqrt(real(r, dp))
    end if
  end function star_formula

end program direct_check

module rovib_calcs
   use mod_log
   use mod_spline
   use read_data
   implicit none
   private
   public :: precomp_rot_factor, precomp_bk_mat

contains

   integer function kronecker(i, j)
      implicit none
      integer, intent(in) :: i, j
      kronecker = 1
      if (i /= j) kronecker = 0
   end function

   integer function fact(i)
      implicit none
      integer, intent(inout) :: i
      fact = 1
      do while (i > 1)
         fact = fact*i
         i = i - 1
      end do
   end function

   subroutine W3_exp_bckup(J1, J2, J3, m1, m2, m3, w3)
      implicit none
      real(8), intent(in)    :: J1, J2, J3, m1, m2, m3
      real(8), intent(out)   :: w3
      integer                :: K, N, i
      integer                :: deltaK, m1pf
      integer                :: r11, r12, r13, r14
      real(8)                :: first_root
      integer                :: r21, r22, r23, r24, r25, r26
      real(8)                :: second_root
      integer                :: r31, r32, r33, r34, r35, m1pk, kf
      real(8)                :: third_root, coeff

      K = int(max(0, int(J2 - J3 - m1), int(J1 - J3 + m2)))
      N = int(min(int(J1 + J2 - J3), int(J1 - m1), int(J2 + m2)))

      deltaK = kronecker(int(m1 + m2 + m3), 0)
      m1pf = (-1)**nint(J1 - J2 - m3)

      r11 = int(J1 + J2 - J3); r11 = fact(r11)
      r12 = int(J1 - J2 + J3); r12 = fact(r12)
      r13 = int(-J1 + J2 + J3); r13 = fact(r13)
      r14 = int(J1 + J2 + J3 + 1); r14 = fact(r14)

      first_root = sqrt((real(r11, 8)*real(r12, 8)*real(r13, 8))/(real(r14, 8)))

      r21 = int(J1 - m1); r21 = fact(r21)
      r22 = int(J1 + m1); r22 = fact(r22)
      r23 = int(J2 - m2); r23 = fact(r23)
      r24 = int(J2 + m2); r24 = fact(r24)
      r25 = int(J3 - m3); r25 = fact(r25)
      r26 = int(J3 + m3); r26 = fact(r26)

      second_root = sqrt((real(r21, 8)*real(r22, 8)*real(r23, 8)* &
                          real(r24, 8)*real(r25, 8)*real(r26, 8)))

      third_root = 0.d0
      do i = K, N + 1
         m1pk = (-1)**i
         kf = int(i); kf = fact(kf)
         r31 = int(J1 + J2 - J3 - i); r31 = fact(r31)
         r32 = int(J1 - m1 - i); r32 = fact(r32)
         r33 = int(J2 + m2 - i); r33 = fact(r33)
         r34 = int(J3 - J2 + m1 + i); r34 = fact(r34)
         r35 = int(J3 - J1 - m2 + i); r35 = fact(r35)
         coeff = real(m1pk, 8)/((real(kf, 8)*real(r31, 8)* &
                                 real(r32, 8)*real(r33, 8)*real(r34, 8)*real(r35, 8)))
         third_root = third_root + coeff
      end do

      w3 = deltaK*m1pf*first_root*second_root*third_root
   end subroutine W3_exp_bckup

   subroutine W3_exp(J1, J2, J3, m1, m2, m3, w3)
      implicit none
      real(8), intent(in)              :: J1, J2, J3, m1, m2, m3
      real(8), intent(out)             :: w3

      integer                          :: i, dK, K, N, m1pf, m1pk
      integer                          :: r11, r12, r13, r14
      integer                          :: r21, r22, r23, r24, r25, r26
      integer                          :: r31, r32, r33, r34, r35

      real(8)                          :: lr11, lr12, lr13, lr14, first_root
      real(8)                          :: lr21, lr22, lr23, lr24, lr25, lr26, second_root
      real(8)                          :: kp, lr31, lr32, lr33, lr34, lr35, third_root, coeff

      K = int(max(0, int(J2 - J3 - m1), int(J1 - J3 + m2)))
      N = int(min(int(J1 + J2 - J3), int(J1 - m1), int(J2 + m2)))
      dK = kronecker(int(m1 + m2 + m3), 0)
      m1pf = (-1)**nint(J1 - J2 - m3)

      r11 = int(J1 + J2 - J3); lr11 = log_fact(r11)
      r12 = int(J1 - J2 + J3); lr12 = log_fact(r12)
      r13 = int(J2 - J1 + J3); lr13 = log_fact(r13)
      r14 = int(J1 + J2 + J3 + 1); lr14 = log_fact(r14)

      first_root = 0.5d0*(lr11 + lr12 + lr13 - lr14)

      r21 = int(J1 - m1); lr21 = log_fact(r21)
      r22 = int(J1 + m1); lr22 = log_fact(r22)
      r23 = int(J2 - m2); lr23 = log_fact(r23)
      r24 = int(J2 + m2); lr24 = log_fact(r24)
      r25 = int(J3 - m3); lr25 = log_fact(r25)
      r26 = int(J3 + m3); lr26 = log_fact(r26)

      second_root = 0.5d0*(lr21 + lr22 + lr23 + lr24 + lr25 + lr26)

      third_root = 0.d0
      do i = K, N
         m1pk = (-1)**i
         kp = log_fact(i)
         r31 = int(J1 + J2 - J3 - i); lr31 = log_fact(r31)
         r32 = int(J1 - m1 - i); lr32 = log_fact(r32)
         r33 = int(J2 + m2 - i); lr33 = log_fact(r33)
         r34 = int(J3 - J2 + m1 + i); lr34 = log_fact(r34)
         r35 = int(J3 - J1 - m2 + i); lr35 = log_fact(r35)
!         coeff = m1pk/exp(kp + lr31 + lr32 + lr33 + lr34 + lr35)
         coeff = m1pk*exp(first_root + second_root - (kp + lr31 + lr32 + lr33 + lr34 + lr35))
         third_root = third_root + coeff
      end do

      w3 = dK*m1pf*third_root

   contains
      elemental function log_fact(num) result(value)
         implicit none
         integer, intent(in) :: num
         real(8)             :: value

         value = log_gamma(real(n, 8) + 1.d0)
      end function log_fact
   end subroutine W3_exp

   subroutine rot_factor(Ji, Jf, Omi, Omf, dJmax, total)
      implicit none
      real(8), intent(in)       :: Ji, Jf, Omi, Omf, dJmax
      real(8), intent(out)      :: total
      real(8), parameter        :: tol = 1.d-8
      real(8)                   :: dOm, K, w3, suma_J
      real(8), allocatable      :: K_vals(:)
      integer                   :: ik, n_K, iom

      character(256)            :: db_gen

      n_K = max(0, floor(dJmax - 0.5d0) + 1)
      allocate (K_vals(n_K))
      K_vals = [(0.5d0 + real(ik - 1), ik=1, n_K)]

      write (db_gen, '(A, F0.1, A, I0)') "dJmax rec: ", dJmax, " | n_k = ", n_K
      call log_debug(trim(db_gen))

      total = 0.d0
      do ik = 1, size(K_vals)
         K = K_vals(ik)

         write (db_gen, '(I0, F0.1)') ik, K_vals(ik)
         call log_debug(trim(db_gen))

         if ((K < abs(Ji - Jf)) .or. K > (Ji + Jf)) cycle
         suma_J = Ji + Jf + K

         write (db_gen, '(A, F0.1)') "Suma J: ", suma_J
         call log_debug(trim(db_gen))

         if (abs(suma_J - real(anint(suma_J))) > tol) cycle
         do iom = 0, nint(2.0*K)
            dOm = -K + real(iom)
            if (abs(Omi + dOm - Omf) > tol) cycle

            write (db_gen, '(A, F0.1)') "DOm: ", dOm
            call log_debug(trim(db_gen))

            call W3_exp(Ji, K, Jf, Omi, dOm, -Omf, w3)
            total = total + w3

            write (db_gen, '(A, F0.1)') "W3: ", w3
            call log_debug(trim(db_gen))
         end do
      end do
   end subroutine rot_factor

   !Precomputation of the whole rot_factor tensor
   subroutine precomp_rot_factor(nJN, nJC, JNi, JCi, dJmax, &
                                 nOmN, nOmC, OmN, OmC, pre_rotf)
      implicit none
      integer, intent(in)               :: nJN, nJC, nOmN, nOmC
      real(8), intent(in)               :: JNi, JCi
      real(8), intent(in)               :: dJmax
      real(8), intent(in)               :: OmN(nOmN), OmC(nOmC)
      real(8), intent(out)              :: pre_rotf(nJN, nJC, nOmN, nOmC)

      integer                           :: ij, fj, iom, fom
      real(8)                           :: Ji, Jf

      pre_rotf = 0.d0

      Ji = JNi; Jf = JCi
      do fom = 1, nOmC
         do iom = 1, nOmN
            do fj = 1, nJC
               Jf = JCi + dble(fj - 1)
               do ij = 1, nJN
                  Ji = JNi + dble(ij - 1)
                  call rot_factor(Ji, Jf, OmN(iom), OmC(fom), &
                                  dJmax, pre_rotf(ij, fj, iom, fom))
               end do
            end do
         end do
      end do

   end subroutine precomp_rot_factor

   !Vibrational BraKet computation
   real(8) function bra_ket(npnts, vib_i, vib_f, dymat)
      implicit none
      integer, intent(in)          :: npnts
      real(8), intent(in)          :: vib_i(npnts), vib_f(npnts)
      real(8), intent(in)          :: dymat(npnts, npnts)

      bra_ket = DOT_PRODUCT(vib_i, MATMUL(dymat, vib_f))
   end function bra_ket

   subroutine precomp_bk_mat(npnts, r_vals, maxvi, maxvf, &
                             vib_i, vib_f, dyspl, vib_bk_mat)
      implicit none
      integer, intent(in)            :: npnts, maxvi, maxvf
      real(8), intent(in)            :: r_vals(npnts), vib_i(maxvi, npnts), vib_f(maxvf, npnts)
      type(spline1d), intent(in)     :: dyspl
      real(8), intent(out)           :: vib_bk_mat(maxvf, maxvi)

      integer                        :: i, vi, vf
      real(8)                        :: dys_r(npnts), dys_mat(npnts, npnts)

      character(256)                 :: db_msg

      call eval_spline(dyspl, r_vals, dys_r)
      do i = 1, npnts
         dys_mat(i, i) = dys_r(i)
      end do

      do vi = 1, maxvi
         do vf = 1, maxvf
            write (db_msg, '(A,I0,A,I0,A)') "vi = ", vi, " ; vf = ", vf
            call log_debug(db_msg)
            vib_bk_mat(vf, vi) = bra_ket(npnts, vib_i(:, vi), vib_f(:, vf), dys_mat)
         end do
      end do
   end subroutine precomp_bk_mat

end module rovib_calcs

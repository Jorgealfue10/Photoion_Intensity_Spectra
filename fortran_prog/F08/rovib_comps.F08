module rovib_calcs
   use mod_spline, only: spline1d, init_spline, eval_spline
   use intCalcs, only: RvbLvl, CoeffDict
   implicit none

contains

   integer function kronecker(i, j)
      implicit none
      integer, intent(in) :: i, j
      kronecher = 1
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

   subroutine W3_exp(J1, J2, J3, m1, m2, m3, w3)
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
      m1pf = int((-1)**(J1 - J2 - m3))

      r11 = int(J1 + J2 - J3); r11 = fact(r11)
      r12 = int(J1 - J2 + J3); r12 = fact(r12)
      r13 = int(-J1 + J2 + J3); r13 = fact(r13)
      r14 = int(J1 + J2 + J3 + 1); r14 = fact(r14)

      first_root = sqrt(float((r11*r12*r13)/r14))

      r21 = int(J1 - m1); r21 = fact(r21)
      r22 = int(J1 + m1); r22 = fact(r22)
      r23 = int(J2 - m2); r23 = fact(r23)
      r24 = int(J2 + m2); r24 = fact(r24)
      r25 = int(J3 - m3); r25 = fact(r25)
      r26 = int(J3 + m3); r26 = fact(r26)

      second_root = sqrt(float(r21*r22*r23*r24*r25*r26))

      third_root = 0.d0
      do i = K, N + 1
         m1pk = (-1)**k
         kf = int(i); kf = fact(kf)
         r31 = int(J1 + J2 - J3 - i); r31 = fact(r31)
         r32 = int(J1 - m1 - i); r32 = fact(r32)
         r33 = int(J2 + m2 - i); r33 = fact(r33)
         r34 = int(J3 - J1 + m1 + i); r34 = fact(r34)
         r35 = int(J3 - J1 - m2 + i); r35 = fact(r35)
         coeff = m1pk/(kf*r31*r32*r33*r34*r35)
         third_root = third_root + coeff
      end do

      w3 = deltaK*m1pf*first_root*second_root*third_root
   end subroutine W3_exp

   subroutine rot_factor(Ji, Jf, Omi, Omf, dJmax, total):
   implicit none
   real(8), intent(in)       :: Ji, Jf, Omi, Omf, dJmax
   real(8), intent(out)      :: total
   real(8), parameter        :: tol = 1.d-8
   real(8)                   :: dOm, K, w3, suma_J
   real(8), allocatable      :: K_vals(:)
   integer                   :: ik, n_K

   n_K = max(0, floor(dJmax - 0.5d0) + 1)
   allocate (K_vals(n_K))
   K_vals = [(0.5d0 + real(ik - 1), ik=1, n_K)]

   total = 0.d0
   do ik = 1, size(K_vals)
      K = K_vals(ik)
      if ((K < abs(Ji - Jf)) .or. K > (Ji + Jf)) cycle
      suma_J = J_i + J_f + K
      if (abs(suma_J - real(nint(suma_J), real)) > tol) cycle
      do iom = 0, nint(2.0*K)
         dOm = -K + real(iom)
         if (abs(Omi + dOm - Omf) > tol) cycle

         call W3_exp(Ji, K, Jf, Omi, dOm, -Omf, w3)
         total = total + wf
      end do
   end do
   end subroutine rot_factor

   subroutine trans_amp_coherentROT(lvli, lvlf, vib_bk_mat, coeffsi, coeffsf, dJmax, mat_abs, mat_coh)
      implicit none
      type(RvbLvl), intent(in)       :: lvli, lvlf
      type(CoeffDict), intent(in)    :: coeffsi, coeffsf
      complex(8), intent(in)         :: vib_bk_mat(0:, 0:)
      real(8), intent(in)            :: dJmax
      real(8), intent(out)           :: mat_abs
      complex(8), intent(out)        :: mat_coh

      real(8), parameter             :: pi = acos(-1.d0)
      integer                        :: cf_i, cf_f
      real(8)                        :: rotf
      complex(8)                     :: cf_factor, phase, coherent_term

      mat_abs = 0.d0; mat_coh = (0.d0, 0.d0)

      if (.not. allocated(coeffsi%entries)) error stop "Bad i coeffs"
      if (.not. allocated(coeffsf%entries)) error stop "Bad f coeffs"

      do cf_i = 1, size(coeffsi%entries)

         associate (key_i => coeffsi%entries(cf_i)%key &
                    comp_i => coeffsi%entries(cf_i)%val)

            if (nint(2.d0*key_i%J) /= nint(2.d0*lvli%J) .or. &
                key_i%parity /= lvli%parity .or. &
                key_i%int_indx /= lvli%int_indx) cycle

            phase = (-1)**(-comp_i%Om)

            do cf_f = 1, size(coeffsf%entries)

               associate (key_f => coeffsf%entries(cf_f)%key &
                          comp_f => coeffsf%entries(cf_f)%val)

                  if (nint(2.d0*key_f%J) /= nint(2.d0*lvlf%J) .or. &
                      key_f%parity /= lvlf%parity .or. &
                      key_f%int_indx /= lvlf%int_indx) cycle

                  cf_factor = conjg(comp_f%coeff)*comp_i%coeff
                  call rot_factor(lvli%J, lvlf%J, comp_i%Om, comp_f%Om, dJmax, rotf)

                  coherent_term = phase*rotf*cf_factor* &
                                  vib_bk_mat(comp_f%v_basis, comp_i%v_basis)

                  mat_coh = mat_coh + coherent_term
                  mat_abs = mat_abs + abs(coherent_term)
               end associate
            end do
         end associate
      end do
   end subroutine trans_amp_coherentROT

   subroutine trans_energy(Ei, Ef, ZPEi, ZPEf, Esti, Estf, dE)
      implicit none
      real(8), parameter     :: EH_TO_CM = 219474.631363d0
      real(8), intent(in)    :: Ei, Ef, ZPEi, ZPEf, Esti, Estf
      real(8), intent(out)   :: dE
      real(8)                :: Ei_rel, Ef_rel, Ei_abs, Ef_abs

      Ei_rel = (Ei + ZPEi)/EH_TO_CM
      Ef_rel = (Ef + ZPEf)/EH_TO_CM

      Ei_abs = Esti + Ei_rel
      Ef_abs = Estf + Ef_rel

      dE = Ef_abs - Ei_abs
   end subroutine trans_energy

   !Vibrational BraKet computation
   real(8) function bra_ket(npnts, vib_i, vib_f, dymat)
      implicit none
      integer, intent(in)          :: npnts
      real(8), intent(in)          :: vib_i(npnts), vib_f(npnts)
      real(8), intent(in)          :: dymat(npnts, npnts)

      bra_ket = DOT_PRODUCT(vib_i, MATMUL(dymat, vib_f))
   end function bra_ket

   subroutine precomp_bk_mat(npnts, r_vals, maxvi, maxvf, vibs_i, vib_f, &
                             dyspl, vib_bk_mat)
      implicit none
      integer, intent(in)            :: npnts, maxvi, maxvf
      real(8), intent(in)            :: r_vals(npnts), vibs_i(maxvi, npnts), vib_f(maxvf, npnts)
      type(spline1d), intent(in)     :: dyspl
      real(8), intent(out)           :: vib_bk_mat(maxvi, maxvf)

      integer                        :: i, vi, vf
      real(8)                        :: dys_r(npnts), dys_mat(npnts, npnts)

      call eval_spline(dyspl, r_vals, dys_r)
      do i = 1, npnts
         dys_mat(i, i) = dys_r(i)
      end do

      do vi = 1, size(vibs_i)
         do vf = 1, size(vibs_f)
            vib_bk_mat(vi, vf) = bra_ket(npnts, vibs_i(vi, :), vibs_f(vf, :), dys_mat)
         end do
      end do
   end subroutine precomp_bk_mat

end module rovib_calcs

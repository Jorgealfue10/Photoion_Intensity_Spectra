module ints_trans
   use mod_spline, only: spline1d, init_spline, eval_spline
   use readData, only: RvbLvl, CoeffDict, Coeffkey, CoeffComp
   use dyson_calc, only: DysonSplineEntry
   use rovib_calcs, only: rot_factor
   implicit none

   type :: TransitionRow
      type(RvbLvl)      :: init_lvl, end_lvl
      real(8)           :: Ei_eV, Ef_eV, DE_eV
      complex(8)        :: mat_coh
      real(8)           :: mat_coh_abs
   end type TransitionRow

contains

   subroutine trans_amp_coherentROT(vmax_i, vmax_f, lvli, lvlf, vib_bk_mat, coeffsi, coeffsf, &
                                    dJmax, mat_abs, mat_coh)
      implicit none
      type(RvbLvl), intent(in)       :: lvli, lvlf
      type(CoeffDict), intent(in)    :: coeffsi, coeffsf
      integer, intent(in)            :: vmax_i, vmax_f
      real(8), intent(in)            :: vib_bk_mat(vmax_i, vmax_f)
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

         associate (key_i => coeffsi%entries(cf_i)%key, &
                    comp_i => coeffsi%entries(cf_i)%val)

            if (nint(2.d0*key_i%J) /= nint(2.d0*lvli%J) .or. &
                key_i%parity /= lvli%parity .or. &
                key_i%int_indx /= lvli%int_indx) cycle

            phase = (-1)**(-comp_i%Om)

            do cf_f = 1, size(coeffsf%entries)

               associate (key_f => coeffsf%entries(cf_f)%key, &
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

   subroutine append_trans(buffer, nrows, line)
      implicit none
      type(TransitionRow), allocatable, intent(inout) :: buffer(:)
      type(TransitionRow), intent(in)                 :: line
      integer, intent(inout)                          :: nrows
      type(TransitionRow), allocatable                :: amp(:)

      if (.not. allocated(buffer)) allocate (buffer(256))

      if (nrows == size(buffer)) then
         allocate (amp(max(256, 2*size(buffer))))
         amp(:nrows) = buffer(:nrows)
         call move_alloc(amp, buffer)
      end if

      nrows = nrows + 1
      buffer(nrows) = line
   end subroutine append_trans

   subroutine trans_tab(nlvl_i, nlvl_f, nvibmax_i, nvibmax_f, cf_i, cf_f, ncombs, dJmax, &
                        ZPEi, ZPEf, Esti, Estf, &
                        vib_bk_mat, lvl_i, lvl_f, coeff_i, coeff_f, dys_spl, ints_tab)
      implicit none

      real(8), parameter                            :: EH_TO_EV = 219474.641363d0, &
                                                       EV_TO_CM = 8065.543937d0

      integer, intent(in)                           :: nlvl_i, nlvl_f, cf_i, cf_f, ncombs, nvibmax_i, nvibmax_f
      real(8), intent(in)                           :: dJmax, ZPEi, ZPEf, Esti, Estf
      real(8), intent(in)                           :: vib_bk_mat(nvibmax_i, nvibmax_f)
      type(RvbLvl), intent(in)                      :: lvl_i(nlvl_i), lvl_f(nlvl_f)
      type(CoeffDict), intent(in)                   :: coeff_i, coeff_f
      type(DysonSplineEntry), intent(in)            :: dys_spl(ncombs)

      type(TransitionRow), allocatable, intent(out) :: ints_tab(:)

      type(TransitionRow), allocatable              :: buffer(:)
      type(TransitionRow)                           :: line
      type(RvbLvl)                                  :: ilvl, jlvl
      type(CoeffComp)                               :: comp_i, comp_f
      type(CoeffKey)                                :: key_i, key_f

      integer                                       :: nrows, i, j
      real(8)                                       :: dE, mat_abs, mat_coh, sigma_i, sigma_f

      nrows = 0
      do i = 1, nlvl_i
         associate (ilvl => lvl_i(i))
            sigma_i = ilvl%Sigma

            key_i%J = ilvl%J
            key_i%parity = ilvl%parity
            key_i%int_indx = ilvl%int_indx

            do j = 1, nlvl_f
               associate (jlvl => lvl_f(j))
                  sigma_f = jlvl%Sigma

                  key_f%J = jlvl%J
                  key_f%parity = jlvl%parity
                  key_f%int_indx = jlvl%int_indx

                  call trans_energy(ilvl%Eval, jlvl%Eval, ZPEi, ZPEf, &
                                    Esti, Estf, dE)

                  call trans_amp_coherentROT(vmax_i=nvibmax_i, vmax_f=nvibmax_f, &
                                             lvli=ilvl, lvlf=jlvl, vib_bk_mat=vib_bk_mat, coeffsi=coeff_i, coeffsf=coeff_f, &
                                             dJmax=dJmax, mat_abs=mat_abs, mat_coh=mat_coh)

                  line%init_lvl = ilvl; line%end_lvl = jlvl
                  line%Ei_eV = ilvl%Eval/EV_TO_CM; line%Ef_eV = jlvl%Eval/EV_TO_CM
                  line%DE_eV = dE/EV_TO_CM
                  line%mat_coh = mat_coh; line%mat_coh_abs = mat_abs

                  call append_trans(buffer, nrows, line)

               end associate
               nrows = nrows + 1
            end do
         end associate
      end do

      call MOVE_ALLOC(buffer, ints_tab)

   end subroutine trans_tab

end module ints_trans

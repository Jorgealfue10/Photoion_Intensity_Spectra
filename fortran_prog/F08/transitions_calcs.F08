module ints_trans
   use mod_spline, only: spline1d, init_spline, eval_spline
   use readData, only: RvbLvl, CoeffDict, Coeffkey, CoeffComp
   use dyson_calc, only: DysonSplineEntry
   use rovib_calcs, only: rot_factor, precomp_bk_mat
   implicit none

   type :: TransitionRow
      type(RvbLvl)      :: init_lvl, end_lvl
      real(8)           :: Ei_eV, Ef_eV, DE_eV
      complex(8)        :: mat_coh
      real(8)           :: mat_coh_abs
   end type TransitionRow

   type :: VibBKSlot
      real(8), allocatable :: mat(:, :)
   end type VibBKSlot

contains

   subroutine trans_amp_coherentROT(lvli, lvlf, comps_i, comps_f, bk_by_sigma, &
                                    dJmax, mat_abs, mat_coh, found_dyson)
      implicit none
      type(RvbLvl), intent(in)                        :: lvli, lvlf
      type(CoeffComp), intent(in)                     :: comps_i(:), comps_f(:)
      type(VibBKSlot), allocatable, intent(in)        :: bk_by_sigma(:, :)
      real(8), intent(in)                             :: dJmax
      real(8), intent(out)                            :: mat_abs
      complex(8), intent(out)                         :: mat_coh
      logical, intent(out)                            :: found_dyson

      real(8), parameter                              :: pi = acos(-1.d0)
      integer                                         :: i, j, si, sf, vi, vf
      real(8)                                         :: rotf
      complex(8)                                      :: phase, cf_factor, coh_term

      mat_abs = 0.d0; mat_coh = (0.d0, 0.d0); found_dyson = .false.

      if (.not. allocated(bk_by_sigma)) return

      do i = 1, size(comps_i)
         associate (comp_i => comps_i(i))
            si = nint(2.d0*comp_i%Sigma)
            if (si < lbound(bk_by_sigma, 1) .or. &
                si > ubound(bk_by_sigma, 1)) cycle

            vi = comp_i%v_basis
            phase = exp(cmplx(0.d0, -pi*comp_i%Om, kind=8))

            do j = 1, size(comps_f)
               associate (comp_f => comps_f(j))
                  sf = nint(2.d0*comp_f%Sigma)
                  if (sf < lbound(bk_by_sigma, 2) .or. &
                      sf > ubound(bk_by_sigma, 2)) cycle

                  if (.not. allocated(bk_by_sigma(si, sf)%mat)) cycle

                  vf = comp_f%v_basis

                  associate (bk => bk_by_sigma(si, sf)%mat)
                     if (vi < lbound(bk, 2) .or. vi > ubound(bk, 2) .or. &
                         vf < lbound(bk, 1) .or. vf > ubound(bk, 1)) &
                        error stop "v_basis inconsistent"

                     found_dyson = .true.
                     cf_factor = conjg(comp_f%coeff)*comp_i%coeff

                     call rot_factor(lvli%J, lvlf%J, &
                                     comp_i%Om, comp_f%Om, &
                                     dJmax, rotf)

                     coh_term = phase*rotf*cf_factor*bk(vf, vi)
                     mat_coh = mat_coh + coh_term
                     mat_abs = mat_abs + abs(coh_term)
                  end associate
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

   subroutine precomp_bk_by_sigma(r_vals, vibs_i, vibs_f, dys_spl, bk_by_sigma)
      implicit none
      real(8), intent(in)                :: r_vals(:)
      real(8), intent(in)                :: vibs_i(:, :), vibs_f(:, :)
      type(DysonSplineEntry), intent(in) :: dys_spl(:)
      type(VibBKSlot), allocatable, intent(out) :: bk_by_sigma(:, :)

      integer                                   :: npnts, nvibmax_i, nvibmax_f
      integer                                   :: k, si, sf

      npnts = size(r_vals)
      nvibmax_i = size(vibs_i, 2); nvibmax_f = size(vibs_f, 2)

      if (size(vibs_i, 1) /= npnts .or. size(vibs_f, 1) /= npnts) &
         error stop "Radial grid not consistent"

      allocate (bk_by_sigma( &
                minval(dys_spl%sigma_i):maxval(dys_spl%sigma_i), &
                minval(dys_spl%sigma_f):maxval(dys_spl%sigma_f)))

      do k = 1, size(dys_spl)
         si = dys_spl(k)%sigma_i; sf = dys_spl(k)%sigma_f

         if (allocated(bk_by_sigma(si, sf)%mat)) &
            error stop "Sigma pair duplicated"

         allocate (bk_by_sigma(si, sf)%mat(0:nvibmax_f, 0:nvibmax_i))
         call precomp_bk_mat(npnts, r_vals, nvibmax_i, nvibmax_f, &
                             vibs_i, vibs_f, dys_spl(k)%spline, &
                             bk_by_sigma(si, sf)%mat)
      end do
   end subroutine precomp_bk_by_sigma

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

   subroutine trans_tab(lvl_i, lvl_f, coeff_i, coeff_f, r_vals, vibs_i, vibs_f, &
                        dys_spl, dJmax, ZPEi, ZPEf, Esti, Estf, ints_tab, &
                        missing_coeff, missing_dyson)
      implicit none
      type(RvbLvl), intent(in)                           :: lvl_i(:), lvl_f(:)
      type(CoeffDict), intent(in)                        :: coeff_i, coeff_f
      real(8), intent(in)                                :: r_vals(:), vibs_i(:, :), vibs_f(:, :)
      type(DysonSplineEntry), intent(in)                 :: dys_spl(:)
      real(8), intent(in)                                :: dJmax, ZPEi, ZPEf, Esti, Estf
      type(TransitionRow), allocatable, intent(out)      :: ints_tab(:)
      character(*), optional, intent(in)                 :: missing_coeff, missing_dyson

      real(8), parameter                                 :: EV_TO_CM = 8065.543927d0
      real(8), parameter                                 :: EH_TO_EV = 27.2114d0

      type(VibBKSlot), allocatable                       :: bk_by_sigma(:, :)
      type(CoeffComp), allocatable                       :: comps_i(:), comps_f(:)
      type(TransitionRow), allocatable                   :: buffer(:)
      type(TransitionRow)                                :: line
      type(CoeffKey)                                     :: key_i, key_f
      character(:), allocatable                          :: coeff_mode, dyson_mode
      logical                                            :: found_i, found_f, found_dyson
      integer                                            :: i, j, nrows
      real(8)                                            :: dE, mat_abs
      complex(8)                                         :: mat_coh

      coeff_mode = "error"; dyson_mode = "skip"
      if (coeff_mode /= "error" .and. coeff_mode /= "skip") &
         error stop "missing coeff error"
      if (dyson_mode /= "error" .and. dyson_mode /= "skip") &
         error stop "missing dyson error"

      call precomp_bk_by_sigma(r_vals, vibs_i, vibs_f, dys_spl, bk_by_sigma)

      nrows = 0
      do i = 1, size(lvl_i)
         key_i = CoeffKey(lvl_i(i)%J, lvl_i(i)%parity, lvl_i(i)%int_indx)
         call coeff_i%get(key_i, comps_i, found_i)

         if (.not. found_i) then
            if (coeff_mode == "error") then
               error stop "Neutral molecule coeff_mode error"
            else
               cycle
            end if
         end if

         do j = 1, size(lvl_f)
            key_f = CoeffKey(lvl_f(j)%J, lvl_f(j)%parity, lvl_f(j)%int_indx)
            call coeff_f%get(key_f, comps_f, found_f)

            if (.not. found_f) then
               if (coeff_mode == "error") then
                  error stop "Cation molecule coeff_mode error"
               else
                  cycle
               end if
            end if

            call trans_energy(lvl_i(i)%Eval, lvl_f(j)%Eval, &
                              ZPEi, ZPEf, Esti, Estf, dE)

            if (dE <= 0.d0) cycle

            call trans_amp_coherentROT(lvl_i(i), lvl_f(j), &
                                       comps_i, comps_f, bk_by_sigma, &
                                       dJmax, mat_abs, mat_coh, found_dyson)

            if (.not. found_dyson) then
               if (dyson_mode == "error") then
                  error stop 1
               end if
               cycle
            end if

            line%init_lvl = lvl_i(i); line%end_lvl = lvl_f(j)
            line%Ei_eV = (lvl_i(i)%Eval + ZPEi)/EV_TO_CM
            line%Ef_eV = (lvl_f(j)%Eval + ZPEf)/EV_TO_CM
            line%DE_eV = dE*EH_TO_EV
            line%mat_coh = mat_coh; line%mat_coh_abs = mat_abs

            call append_trans(buffer, nrows, line)
         end do
      end do

      if (nrows == 0) error stop "No ints generated"
      ints_tab = buffer(:nrows)
   end subroutine trans_tab

end module ints_trans

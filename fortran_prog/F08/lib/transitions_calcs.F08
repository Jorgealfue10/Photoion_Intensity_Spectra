module ints_trans
   use mod_log
   use mod_spline
   use read_data
   use dyson_calc
   use rovib_calcs
   implicit none
   private
   public :: TransitionRow, trans_tab, write_transition_table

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

   subroutine trans_amp_coherentROT(lvli, lvlf, comps_i, comps_f, bk_by_om, &
                                    nOmi, nOmf, minOmi, minOmf, pre_rotf, &
                                    dJmax, mat_abs, mat_coh, found_dyson)
      implicit none
      type(RvbLvl), intent(in)                        :: lvli, lvlf
      type(CoeffComp), intent(in)                     :: comps_i(:), comps_f(:)
      type(VibBKSlot), allocatable, intent(in)        :: bk_by_om(:, :)
      real(8), intent(in)                             :: dJmax
      integer, intent(in)                             :: nOmi, nOmf
      real(8), intent(in)                             :: minOmi, minOmf
      real(8), intent(in)                             :: pre_rotf(:, :)
      real(8), intent(out)                            :: mat_abs
      complex(8), intent(out)                         :: mat_coh
      logical, intent(out)                            :: found_dyson

      real(8), parameter                              :: pi = acos(-1.d0)
      integer                                         :: i, j, si, sf, vi, vf, ntrans
      integer                                         :: io, jo, si_min, sf_min
      real(8)                                         :: rotf
      complex(8)                                      :: phase, cf_factor, coh_term

      character(256)                                  :: db_gen

      mat_abs = 0.d0; mat_coh = (0.d0, 0.d0); found_dyson = .false.

      if (.not. allocated(bk_by_om)) return

      si_min = nint(2.d0*minOmi); sf_min = nint(2.d0*minOmf)
      ntrans = 1
      do i = 1, size(comps_i)
         associate (comp_i => comps_i(i))
            si = nint(2.d0*comp_i%Om)
            io = (si - si_min)/2 + 1
            if (si < lbound(bk_by_om, 1) .or. &
                si > ubound(bk_by_om, 1)) cycle

            vi = comp_i%v_basis
            phase = exp(cmplx(0.d0, -pi*comp_i%Om, kind=8))

            do j = 1, size(comps_f)
               associate (comp_f => comps_f(j))

                  if (comp_i%coeff == 0.d0 .or. comp_f%coeff == 0.d0) cycle

                  sf = nint(2.d0*comp_f%Om)
                  jo = (sf - sf_min)/2 + 1
                  if (sf < lbound(bk_by_om, 2) .or. &
                      sf > ubound(bk_by_om, 2)) cycle

                  if (.not. allocated(bk_by_om(si, sf)%mat)) cycle

                  vf = comp_f%v_basis

                  associate (bk => bk_by_om(si, sf)%mat)
                     if (vi < lbound(bk, 2) .or. vi > ubound(bk, 2) .or. &
                         vf < lbound(bk, 1) .or. vf > ubound(bk, 1)) &
                        error stop "v_basis inconsistent"

                     found_dyson = .true.
                     cf_factor = comp_f%coeff*comp_i%coeff

                     rotf = pre_rotf(io, jo)

                     coh_term = phase*rotf*cf_factor*bk(vf, vi)
                     mat_coh = mat_coh + coh_term
                     mat_abs = mat_abs + abs(coh_term)

                     ntrans = ntrans + 1

                     if (mod(ntrans, 1000) == 0) then
                        write (db_gen, '(A, F0.1, F0.1, F0.1, F0.1, A, F6.2, A, F0.1)') &
                           "Quantum numbers: ", lvli%J, lvlf%J, comp_i%Om, comp_f%Om, &
                           " | rot_factor: ", rotf, " | dJmax = ", dJmax
                        call log_debug(db_gen)
                     end if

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

   subroutine precomp_bk_by_om(r_vals, vibs_i, vibs_f, dys_spl, bk_by_om)
      implicit none
      real(8), intent(in)                :: r_vals(:)
      real(8), intent(in)                :: vibs_i(:, :), vibs_f(:, :)
      type(DysonSplineEntry), intent(in) :: dys_spl(:)
      type(VibBKSlot), allocatable, intent(out) :: bk_by_om(:, :)

      integer                                   :: npnts, nvibmax_i, nvibmax_f
      integer                                   :: k, si, sf

      npnts = size(r_vals)
      nvibmax_i = size(vibs_i, 2); nvibmax_f = size(vibs_f, 2)

      if (size(vibs_i, 1) /= npnts .or. size(vibs_f, 1) /= npnts) &
         error stop "Radial grid not consistent"

      allocate (bk_by_om( &
                minval(dys_spl%omega_i):maxval(dys_spl%omega_i), &
                minval(dys_spl%omega_f):maxval(dys_spl%omega_f)))

      do k = 1, size(dys_spl)
         si = dys_spl(k)%omega_i; sf = dys_spl(k)%omega_f

         if (allocated(bk_by_om(si, sf)%mat)) &
            error stop "Omega pair duplicated"

         allocate (bk_by_om(si, sf)%mat(0:nvibmax_f - 1, 0:nvibmax_i - 1))
         call precomp_bk_mat(npnts, r_vals, nvibmax_i, nvibmax_f, &
                             vibs_i, vibs_f, dys_spl(k)%spline, &
                             bk_by_om(si, sf)%mat)
      end do
   end subroutine precomp_bk_by_om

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
                        dys_spl, dJmax, ZPEi, ZPEf, Esti, Estf, &
                        nJi, nJf, Jii, Jff, nOmi, nOmf, minOmi, minOmf, pre_rotf, &
                        ints_tab, missing_coeff, missing_dyson)
      implicit none
      type(RvbLvl), intent(in)                           :: lvl_i(:), lvl_f(:)
      type(CoeffDict), intent(in)                        :: coeff_i, coeff_f
      real(8), intent(in)                                :: r_vals(:), vibs_i(:, :), vibs_f(:, :)
      type(DysonSplineEntry), intent(in)                 :: dys_spl(:)
      real(8), intent(in)                                :: ZPEi, ZPEf, Esti, Estf
      integer, intent(in)                                :: nJi, nJf, nOmi, nOmf
      real(8), intent(in)                                :: dJmax, Jii, Jff, minOmi, minOmf
      real(8)                                            :: pre_rotf(nJi, nJf, nOmi, nOmf)

      type(TransitionRow), allocatable, intent(out)      :: ints_tab(:)
      character(*), optional, intent(in)                 :: missing_coeff, missing_dyson

      real(8), parameter                                 :: EV_TO_CM = 8065.543927d0
      real(8), parameter                                 :: EH_TO_EV = 27.2114d0

      type(VibBKSlot), allocatable                       :: bk_by_om(:, :)
      type(CoeffComp), allocatable                       :: comps_i(:), comps_f(:)
      type(TransitionRow), allocatable                   :: buffer(:)
      type(TransitionRow)                                :: line
      type(CoeffKey)                                     :: key_i, key_f
      character(:), allocatable                          :: coeff_mode, dyson_mode
      logical                                            :: found_i, found_f, found_dyson
      integer                                            :: i, j, nrows, ij, jj
      real(8)                                            :: dE, mat_abs
      complex(8)                                         :: mat_coh

      character(256)                                     :: gen_msg

      coeff_mode = "error"; dyson_mode = "skip"
      if (coeff_mode /= "error" .and. coeff_mode /= "skip") &
         error stop "missing coeff error"
      if (dyson_mode /= "error" .and. dyson_mode /= "skip") &
         error stop "missing dyson error"

      write (gen_msg, '(a,i0,a,i0)') "Initial levels: ", size(lvl_i), &
         " | Final levels: ", size(lvl_f)
      call log_verbose(trim(gen_msg))

      call log_verbose("Precomputing vibrational-dyson blocks")
      call precomp_bk_by_om(r_vals, vibs_i, vibs_f, dys_spl, bk_by_om)
      call log_verbose("Vibrational-dyson block ready")

      nrows = 0
      do i = 1, size(lvl_i)

         ij = nint(lvl_i(i)%J - Jii) + 1

         if (i == 1 .or. mod(i, 1000000) == 0) then
            write (gen_msg, '(A,I0,A,I0,A,I0)') "Initial level ", i, &
               " / ", size(lvl_i), " | Transitions stored so far: ", nrows
            call log_verbose(trim(gen_msg))
         end if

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

            jj = nint(lvl_f(j)%J - Jff) + 1

            if (abs(lvl_f(j)%J - lvl_i(i)%J) > dJmax) cycle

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
                                       comps_i, comps_f, bk_by_om, &
                                       nOmi, nOmf, minOmi, minOmf, pre_rotf(ij, jj, :, :), &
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

      write (gen_msg, '(A,I0)') "Transition table ready. #Transitions: ", size(ints_tab)
      call log_verbose(gen_msg)

   end subroutine trans_tab

   subroutine write_transition_table(fname, rows)
      implicit none
      character(*), intent(in)           :: fname
      type(TransitionRow), intent(in)    :: rows(:)
      integer                            :: unit, ios, k

      open (newunit=unit, file=trim(fname), status="replace", &
            action="write", iostat=ios)
      if (ios /= 0) error stop "Problem with output file"

      write (unit, '(A)', iostat=ios) &
         "v_i, J_i, Om_i, Sigma_i, Lambda_i, parity_i, index_i,"// &
         "v_f, J_f, Om_f, Sigma_f, Lambda_f, parity_f, index_f,"// &
         "Ei_eV, Ef_eV, DE_eV, mat_coh, mat_coh_abs, Dv, DJ, DOm"

      if (ios /= 0) error stop "Could not write transition header"

      do k = 1, size(rows)
         associate (row => rows(k), li => rows(k)%init_lvl, lf => rows(k)%end_lvl)
            write (unit, '(*(g0,:,1x))', iostat=ios) &
               li%v, li%J, li%Om, li%Sigma, li%Lambda, li%parity, li%int_indx, &
               lf%v, lf%J, lf%Om, lf%Sigma, lf%Lambda, lf%parity, lf%int_indx, &
               row%Ei_eV, row%Ef_eV, row%DE_eV, real(row%mat_coh, 8), aimag(row%mat_coh), &
               row%mat_coh_abs, lf%v - li%v, lf%J - li%J, lf%Om - li%Om
         end associate
         if (ios /= 0) error stop "Could not write transition row"
      end do

      close (unit, iostat=ios)
      if (ios /= 0) error stop "Could not close outfile"
   end subroutine write_transition_table

end module ints_trans

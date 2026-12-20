program main_ints
   use mod_spline, only: spline1d, init_spline, eval_spline
   use read_data, only: RvbLvl, CoeffDict, Coeffkey, CoeffComp
   use dyson_calc, only: DysonSplineEntry, DysonEntry
   use rovib_calcs, only: rot_factor, precomp_bk_mat
   use ints_trans, only: TransitionRow
   implicit none

   integer                               :: n, ios, n_states
   character(*)                          :: inp_dys, outfile

   real(8)                               :: ZPEN, ZPEC, EstN, EstC, dJmax, &
                                            nJN, nJC, rmin, rmax, min_int
   integer                               :: nvib, njtot, nvibN, nvibC, npts
   character(256)                          :: gen_path, pathN, pathC, dyspath, &
                                              comb_mode, typ_spl, miss_dys, miss_coeff

   character(:), allocatable             :: fname, vibN_file, vibC_file
   real(8), allocatable                  :: vibmatN(:, :), vibmatC(:, :)

   type(DysonEntry), allocatable         :: dys_entries(:)
   type(RvbLvl), allocatable             :: lvls_N(:), lvls_C(:)
   type(CoeffDict)                       :: coeffsN, coeffsC

   ! Parsing command line argument: input file
   select case (command_argument_count())
   case (0)
      fname = "input.inp"
   case (1)
      call get_command_argument(1, length=n, status=ios)
      if (ios /= 0 .or. n == 0) error stop "Invalid input file"
      allocate (character(len=n) :: fname
      call get_command_argument(1, value=fname, status=ios)
      if (ios /= 0) error stop "Bad input file"
   case default
      error stop "Use: ./main_ints [input.inp]"
   end select

   ! Parsing reading inputs
   call read_gen_inp(trim(fname), ZPEN, ZPEC, EstN, EstC, nvib, njtot, &
                     dJmax, nvibN, nvibC, nJN, nJC, rmin, rmax, npts, &
                     gen_path, pathN, pathC, dyspath, inp_dys, outfile, &
                     comb_mode, typ_spl, miss_dys, miss_coeff, min_int)

   n_states = 2
   allocate (dys_entries(n_states))
   call read_dyson_inp(dys_entries, n_states, inp_dys)

   ! Parsing vibrational eigenfunctions
   allocate (vibmatN(npts, nvibN), vibmatC(npts, nvibC))

   vibN_file = trim(gen_path)//"/"//trim(pathN)//"/vibeigenvect_vib.chk"
   vibC_file = trim(gen_path)//"/"//trim(pathC)//"/vibeigenvect_vib.chk"
   call parse_duo_vib_einfun(vibN_file, npts, nvib, vibmatN)
   call parse_duo_vib_einfun(vibC_file, npts, nvib, vibmatC)

   ! Parsing rovibrational levels (RvbLvl)
   vibN_file = trim(gen_path)//"/"//trim(pathN)//"/rovibronic_energies.dat"
   vibC_file = trim(gen_path)//"/"//trim(pathC)//"/rovibronic_energies.dat"
   call read_J_values(vibN_file, Nsyst, nvibN, nJN, lvls_N)
   call read_J_values(vibC_file, Csyst, nvibC, nJC, lvls_C)

   ! Parsing rovibrational levels' coefficients (CoeffDict)
   vibN_file = trim(gen_path)//"/"//trim(pathN)//"/vibeigenvect_vectors.chk"
   vibC_file = trim(gen_path)//"/"//trim(pathC)//"/vibeigenvect_vectors.chk"
   call read_coeffs(vibN_file, coeffsN)
   call read_coeffs(vibC_file, coeffsC)

end program main_ints

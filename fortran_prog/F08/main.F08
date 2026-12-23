program main_ints
   use mod_log
   use mod_spline
   use readinps
   use read_data
   use dyson_calc
   use rovib_calcs
   use ints_trans
   implicit none

   integer                               :: n, ios, n_states
   character(256)                        :: inp_dys, outfile
   character(:), allocatable             :: rgrid_file
   character(3)                          :: Nsyst, Csyst

   real(8)                               :: ZPEN, ZPEC, EstN, EstC, dJmax, &
                                            rmin, rmax, min_int
   integer                               :: nJN, nJC, nvib, njtot, nvibN, nvibC, npts
   character(256)                        :: gen_path, pathN, pathC, dyspath, &
                                            comb_mode, typ_spl, miss_dys, miss_coeff

   character(:), allocatable             :: fname, vibN_file, vibC_file
   real(8), allocatable                  :: vibmatN(:, :), vibmatC(:, :)

   real(8), allocatable                  :: r_dyson(:)

   real(8), allocatable                  :: rvals(:), r_use(:), vibsN_use(:, :), vibsC_use(:, :)
   logical, allocatable                  :: mask(:)
   integer, allocatable                  :: idx_r(:)
   integer                               :: ir

   integer                               :: nOmN, nOmC
   real(8), allocatable                  :: pre_rotf(:, :, :, :)
   real(8)                               :: minOmN, minOmC, JNi, JCi

   ! Verbose option
   logical                               :: verbose, debug
   integer                               :: nargs, iarg, unit_verb, unit_debug, unit_log
   character(len=16)                     :: opt
   character(256)                        :: gen_msg

   type(DysonEntry), allocatable         :: dys_entries(:)
   type(RvbLvl), allocatable             :: lvls_N(:), lvls_C(:)
   type(CoeffDict)                       :: coeffsN, coeffsC
   type(DysonSplineEntry), allocatable   :: dys_spl(:)
   type(TransitionRow), allocatable      :: ints_tab(:)

   ! Parsing command line argument: input file
   debug = .false.; verbose = .false.
   nargs = command_argument_count()

   select case (nargs)
   case (0)
      fname = "input.inp"
   case (1:3)
      call get_command_argument(1, length=n, status=ios)
      if (ios /= 0 .or. n == 0) error stop "Invalid input file argument"

      allocate (character(n) :: fname)
      call get_command_argument(1, value=fname, status=ios)
      if (ios /= 0) error stop "Could not read input file argument"

      do iarg = 2, nargs
         call get_command_argument(iarg, value=opt, status=ios)
         if (ios /= 0) error stop "Bad command-line option"

         select case (trim(opt))
         case ("--debug")
            debug = .true.
         case ("--verbose")
            verbose = .true.
         case default
            error stop "Use: ./main_ints [input.inp [--debug] [--verbose]]"
         end select
      end do
   case default
      error stop "Use: ./main_ints [input.inp [--debug] [--verbose]]"
   end select

   call init_log(verbose, debug)

   ! Parsing reading inputs
   call log_info("Reading input file. ")
   call read_gen_inp(trim(fname), ZPEN, ZPEC, EstN, EstC, nvib, njtot, &
                     dJmax, nvibN, nvibC, nJN, nJC, JNi, JCi, rmin, rmax, npts, &
                     gen_path, pathN, pathC, dyspath, inp_dys, outfile, &
                     comb_mode, typ_spl, miss_dys, miss_coeff, min_int)

   call log_info("========================================")
   call log_info("Input parameters summary: ")
   write (gen_msg, '(A, F8.2, A, F8.2, A)') "ZPE values [N,C]: ", ZPEN, " ; ", ZPEC, " cm-1"
   call log_info(trim(gen_msg))
   write (gen_msg, '(A, F8.2, A, F8.2, A)') "State Energy values [N,C]: ", EstN, " ; ", EstC, " Eh"
   call log_info(trim(gen_msg))
   write (gen_msg, '(A, I0, A, I0)') "Rovibrational basis (v,J): ", nvib, " ; ", njtot
   call log_info(trim(gen_msg))
   write (gen_msg, '(A, F0.1)') "DJ max: ", dJmax
   call log_info(trim(gen_msg))
   write (gen_msg, '(A, I0, A, I0, A, I0, A, I0, A)') &
      "#(v,J) [N,C]: (", nvibN, ",", nJN, ") ; (", nvibC, ",", nJC, ")"
   call log_info(trim(gen_msg))
   write (gen_msg, '(A, F8.2, A, F8.2, A, I0)') &
      "R-grid params [R-mask,npts]: [", rmin, ",", rmax, ") ; ", npts
   call log_info(trim(gen_msg))
   call log_info("Base data directory: "//trim(gen_path))
   call log_info("Neutral rovib directory: "//trim(pathN))
   call log_info("Cation rovib directory: "//trim(pathC))
   call log_info("Dyson curves directory: "//trim(dyspath))
   call log_info("Output file: "//trim(outfile))

   call log_verbose("========================================")
   call log_verbose("Input parameters summary: ")
   write (gen_msg, '(A, F8.2, A, F8.2, A)') "ZPE values [N,C]: ", ZPEN, " ; ", ZPEC, " cm-1"
   call log_verbose(trim(gen_msg))
   write (gen_msg, '(A, F8.2, A, F8.2, A)') "State Energy values [N,C]: ", EstN, " ; ", EstC, " Eh"
   call log_verbose(trim(gen_msg))
   write (gen_msg, '(A, I0, A, I0)') "Rovibrational basis (v,J): ", nvib, " ; ", njtot
   call log_verbose(trim(gen_msg))
   write (gen_msg, '(A, F0.1)') "DJ max: ", dJmax
   call log_verbose(trim(gen_msg))
   write (gen_msg, '(A, I0, A, I0, A, I0, A, I0, A)') &
      "#(v,J) [N,C]: (", nvibN, ",", nJN, ") ; (", nvibC, ",", nJC, ")"
   call log_verbose(trim(gen_msg))
   write (gen_msg, '(A, F8.2, A, F8.2, A, I0)') &
      "R-grid params [R-mask,npts]: [", rmin, ",", rmax, ") ; ", npts
   call log_verbose(trim(gen_msg))
   call log_verbose("Dyson combination mode: "//comb_mode)
   call log_verbose("Dyson cubic spline: "//typ_spl)
   call log_verbose("Base data directory: "//trim(gen_path))
   call log_verbose("Neutral rovib directory: "//trim(pathN))
   call log_verbose("Cation rovib directory: "//trim(pathC))
   call log_verbose("Dyson curves directory: "//trim(dyspath))
   call log_verbose("Output file: "//trim(outfile))

   n_states = 2
   allocate (dys_entries(n_states))
   call read_dyson_inp(dys_entries, n_states, inp_dys)
   call log_verbose("========================================")
   write (gen_msg, '(A, I0, A, I0)') "Neutral #indexes and #omegas: ", &
      dys_entries(1)%n_indx, " ; ", dys_entries(1)%n_omega
   call log_verbose(gen_msg)
   write (gen_msg, '(A, I0, A, I0)') "Cation #indexes and #omegas: ", &
      dys_entries(2)%n_indx, " ; ", dys_entries(2)%n_omega
   call log_verbose(gen_msg)

   ! Reading r grid file
   rgrid_file = trim(gen_path)//"/Dipole_moment_function.dat"
   call read_r_grid(rgrid_file, npts, rvals)
   call log_info(" ")
   call log_info("========================================")
   call log_info("Reading R grid file: "//rgrid_file)
   call log_verbose(" ")
   call log_verbose("========================================")
   call log_verbose("Reading R grid file: "//rgrid_file)

   mask = (rvals > rmin) .and. (rvals < rmax)
   if (.not. any(mask)) then
      print *, "R range: ", rmin, rmax
      print *, "Available R range: ", minval(rvals), maxval(rvals)
      error stop "Bad R mask"
   end if
   idx_r = pack([(ir, ir=1, npts)], mask)

   ! Parsing vibrational eigenfunctions
   allocate (vibmatN(npts, nvib), vibmatC(npts, nvib))

   vibN_file = trim(gen_path)//"/"//trim(pathN)//"/vibeigenvect_vib.chk"
   vibC_file = trim(gen_path)//"/"//trim(pathC)//"/vibeigenvect_vib.chk"

   call log_info("Reading vibrational eigenfunctions. ")
   call log_verbose("Neutral vibrational eigenfunctions in "//vibN_file)
   call parse_duo_vib_einfun(vibN_file, npts, nvib, vibmatN)
   call log_verbose("Cationic vibrational eigenfunctions in "//vibC_file)
   call parse_duo_vib_einfun(vibC_file, npts, nvib, vibmatC)

   ! Parsing rovibrational levels (RvbLvl)
   call log_info(" ")
   call log_info("========================================")
   call log_info("Reading rovibrational levels.")
   call log_verbose(" ")
   call log_verbose("========================================")
   call log_verbose("Reading rovibrational levels.")

   vibN_file = trim(gen_path)//"/"//trim(pathN)//"/rovibronic_energies.dat"
   vibC_file = trim(gen_path)//"/"//trim(pathC)//"/rovibronic_energies.dat"
   call read_J_values(vibN_file, Nsyst, nvibN, nJN, lvls_N)
   call log_verbose("Neutral rovibrational levels: "//vibN_file)
   call read_J_values(vibC_file, Csyst, nvibC, nJC, lvls_C)
   call log_verbose("Cation rovibrational levels: "//vibC_file)

   ! Parsing rovibrational levels' coefficients (CoeffDict)
   call log_info(" ")
   call log_info("========================================")
   call log_info("Reading rovibrational coefficients.")
   call log_verbose(" ")
   call log_verbose("========================================")
   call log_verbose("Reading rovibrational coefficients.")

   vibN_file = trim(gen_path)//"/"//trim(pathN)//"/vibeigenvect_vectors.chk"
   vibC_file = trim(gen_path)//"/"//trim(pathC)//"/vibeigenvect_vectors.chk"
   call log_verbose("Neutral rovibrational coefficients: "//vibN_file)
   call read_coeffs(vibN_file, coeffsN)
   call log_verbose("Cation rovibrational coefficients: "//vibC_file)
   call read_coeffs(vibC_file, coeffsC)

   ! Parsing and building the Om combs => splines
   call log_info(" ")
   call log_info("========================================")
   call log_info("Reading, combining and fitting Dyson curves to splines")
   call log_verbose(" ")
   call log_verbose("========================================")
   call log_verbose("Reading, combining and fitting Dyson curves to splines")

   call read_dyson_splines(dys_entries(1), dys_entries(2), trim(dyspath), &
                           dys_spl, r_dyson, combine_mode=trim(comb_mode), &
                           spline_type=trim(typ_spl))

   allocate (r_use(size(idx_r)), &
             vibsN_use(size(idx_r), nvib), &
             vibsC_use(size(idx_r), nvib))
   r_use = rvals(idx_r)
   vibsN_use = vibmatN(idx_r, :); vibsC_use = vibmatC(idx_r, :)

   ! Precomputing the rot_factor

   call log_info(" ")
   call log_info("========================================")
   call log_info("Precomputing the rotational factor")
   write (gen_path, *) "#JN: ", nJN, " | #JC: ", nJC, &
      " | #OmN: ", dys_entries(1)%n_omega, &
      " | #OmC: ", dys_entries(2)%n_omega
   call log_verbose(" ")
   call log_verbose("========================================")
   call log_verbose("Precomputing the rotational factor")
   call log_verbose(gen_path)

   nOmN = dys_entries(1)%n_omega; nOmC = dys_entries(2)%n_omega
   allocate (pre_rotf(nJN, nJC, nOmN, nOmC))
   call precomp_rot_factor(nJN, nJC, JNi, JCi, dJmax, &
                           dys_entries(1)%n_omega, dys_entries(2)%n_omega, &
                           dys_entries(1)%omega, dys_entries(2)%omega, pre_rotf)

   ! Building photoionization transitions
   call log_info(" ")
   call log_info("========================================")
   call log_info("Creating transition intensities table: ")
   call log_verbose(" ")
   call log_verbose("========================================")
   call log_verbose("Creating transition intensities table: ")

   minOmN = minval(dys_entries(1)%omega); minOmC = minval(dys_entries(2)%omega)
   call trans_tab(lvls_N, lvls_C, coeffsN, coeffsC, r_use, vibsN_use, vibsC_use, &
                  dys_spl, dJmax, ZPEN, ZPEC, EstN, EstC, &
                  nJN, nJC, JNi, JCi, nOmN, nOmC, minOmN, minOmC, pre_rotf, &
                  ints_tab, miss_coeff, miss_dys)

   call write_transition_table(outfile, ints_tab)

   call close_log(verbose, debug)

end program main_ints

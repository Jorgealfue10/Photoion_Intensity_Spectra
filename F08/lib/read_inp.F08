module readinps
   use mod_log
   use read_data
   use dyson_calc
   implicit none
   private
   public :: read_gen_inp, read_dyson_inp

contains

   subroutine read_gen_inp(inpfile, ZPEN, ZPEC, EstN, EstC, nvib, njtot, &
                           dJmax, nvibN, nvibC, nJN, nJC, JNi, JCi, rmin, rmax, npts, &
                           gen_path, pathN, pathC, dyspath, inp_dys, outfile, &
                           comb_mode, typ_spl, miss_dys, miss_coeff, min_int)
      implicit none
      character(*), intent(in)                           :: inpfile
      real(8), intent(out)                               :: ZPEN, ZPEC, EstN, EstC, dJmax, &
                                                            JNi, JCi, rmin, rmax
      integer, intent(out)                               :: nJN, nJC, nvib, njtot, nvibN, nvibC, npts
      character(*), intent(out)                          :: gen_path, pathN, pathC, dyspath, outfile
      character(*), intent(out)                          :: comb_mode, typ_spl, inp_dys
      character(*), optional, intent(out)                :: miss_dys, miss_coeff
      real(8), optional, intent(out)                     :: min_int

      character(256)                                     :: key, line
      character(3)                                       :: sttN, sttC
      integer                                            :: iuninp, ios

      open (unit=iuninp, file=trim(inpfile), status="old", action="read")

      do
         read (iuninp, '(A)', iostat=ios) line
         if (is_iostat_end(ios)) exit
         if (ios /= 0) error stop "Error reading input file"

         line = adjustl(line)
         if (len_trim(line) == 0) cycle
         if (line(1:1) == "!") cycle

         read (line, *, iostat=ios) key
         if (ios /= 0) cycle

         select case (trim(key))
         case ("ZPE")
            read (line, *, iostat=ios) key, ZPEN, ZPEC
         case ("Etot")
            read (line, *, iostat=ios) key, EstN, EstC
         case ("nVJtot")
            read (line, *, iostat=ios) key, nvib, njtot
         case ("DJmax")
            read (line, *, iostat=ios) key, dJmax
         case ("Nvib")
            read (line, *, iostat=ios) key, nvibN, nvibC
         case ("NJ")
            read (line, *, iostat=ios) key, nJN, nJC
         case ("Ji_vals")
            read (line, *, iostat=ios) key, JNi, JCi
         case ("maskR")
            read (line, *, iostat=ios) key, rmin, rmax
         case ("npts")
            read (line, *, iostat=ios) key, npts
         case ("path")
            read (line, *, iostat=ios) key, gen_path
         case ("dys_inp")
            read (line, *, iostat=ios) key, inp_dys
         case ("dsys")
            read (line, *, iostat=ios) key, pathN, pathC
         case ("dypath")
            read (line, *, iostat=ios) key, dyspath
         case ("states")
            read (line, *, iostat=ios) key, sttN, sttC
         case ("output")
            read (line, *, iostat=ios) key, outfile
         case ("dyson-mode")
            read (line, *, iostat=ios) key, comb_mode
         case ("spline")
            read (line, *, iostat=ios) key, typ_spl
            ! Optional arguments
         case ("missing-dyson")
            read (line, *, iostat=ios) key, miss_dys
         case ("missing-coeff")
            read (line, *, iostat=ios) key, miss_coeff
         case ("min-intensity")
            read (line, *, iostat=ios) key, min_int
         end select
      end do

      close (iuninp)

   end subroutine read_gen_inp

   subroutine read_dyson_inp(entries, n_states, fname)
      implicit none
      integer, intent(in)                  :: n_states
      character(*), intent(in)             :: fname
      type(DysonEntry), intent(out)        :: entries(n_states)

      character(256)                       :: line
      integer                              :: i, ios, iunit

      open (unit=iunit, file=trim(fname), status="old", action="read")

      do i = 1, n_states
         read (iunit, '(A)', iostat=ios) line
         if (ios /= 0) error stop "Problem in Dyson map input"
         associate (entry => entries(i))
            read (line, *, iostat=ios) &
               entry%state, entry%n_indx, entry%n_omega
            if (min(entry%n_indx, entry%n_omega) < 1) &
               error stop "Dyson Map Read: Each index must be non-zero"

            allocate (entry%indx(entry%n_indx))
            allocate (entry%omega(entry%n_omega))

            read (line, *, iostat=ios) &
               entry%state, entry%n_indx, entry%n_omega, &
               entry%indx, entry%omega
            if (ios /= 0) error stop "Bad reading of indexes and omegas"
         end associate
      end do

      close (iunit)

   end subroutine read_dyson_inp

end module readinps

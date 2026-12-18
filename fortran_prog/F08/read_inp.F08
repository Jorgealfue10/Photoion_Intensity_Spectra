module readinps
   use readData, only: RvbLvl, CoeffComp, CoefdDict, DysonEntry
   implicit none

contains

   subroutine read_gen_inp(inpfile, ZPEN, ZPEC, EstN, EstC, nvib, njtot, &
                           dJmax, nvibN, nvibC, nJN, nJC, rmin, rmax, npts, &
                           gen_path, pathN, pathC, dyspath, outfile, &
                           comb_mode, typ_spl, miss_dys, miss_coeff, min_int)
      implicit none
      character(*), intent(in)                           :: inpfile
      real(8), intent(out)                               :: ZPEN, ZPEC, EstN, EstC, dJmax, rmin, rmax
      integer, intent(out)                               :: nvib, njtot, nvibN, nvibC, nJN, nJC, npts
      character(*), intent(out)                          :: gen_path, pathN, pathC, dyspath, outfile
      character(*), intent(out)                          :: comb_mode, typ_spl
      character(*), optional, intent(out)                :: miss_dys, miss_coeff
      real(8), optional, intent(out)                     :: min_int

      character(*)                                       :: key, line
      integer                                            :: iuninp, ios

      do
         read (iuninp, '(A)', iostat=ios) line
         if (ios /= 0) cycle

         read (line, *, iostat=ios) key
         if (ios /= 0) cycle

         if (len_trim(line) == 0) cycle
         if (line(1:1) == "!") cycle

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
         case ("maskR")
            read (line, *, iostat=ios) key, rmin, rmax
         case ("npts")
            read (line, *, iostat=ios) key, npts
         case ("path")
            read (line, *, iostat=ios) key, gen_path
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
   end subroutine read_gen_inp

end module readinps

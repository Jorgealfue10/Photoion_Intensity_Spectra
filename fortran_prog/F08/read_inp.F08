module readinps
   use readData, only: RvbLvl, CoeffComp, CoefdDict, DysonEntry
   implicit none

   subroutine read_gen_inp()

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
            ! Optional arguments
         case ("dyson-mode")
            read (line, *, iostat=ios) key, comb_mode
         case ("spline")
            read (line, *, iostat=ios) key, typ_spl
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

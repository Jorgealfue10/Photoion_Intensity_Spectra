module read_data
   use mod_log
   implicit none
   private
   public :: RvbLvl, CoeffComp, Coeffkey, CoeffDict, &
             parse_duo_vib_einfun, read_J_values, read_coeffs, &
             read_r_grid

   type RvbLvl
      real(8) :: J
      real(8) :: Om
      real(8) :: Sigma
      real(8) :: Lambda
      real(8) :: Eval
      integer :: v
      integer :: parity
      integer :: int_indx
      character(len=3) :: syst
   end type

   type :: CoeffComp
      real(8)    :: coeff
      real(8)    :: lambda
      real(8)    :: Sigma
      real(8)    :: Om
      integer    :: v_basis
   end type

   type :: Coeffkey
      real(8) :: J
      integer :: parity
      integer :: int_indx
   end type

   type, private :: CoeffEntry
      type(Coeffkey) :: key
      type(CoeffComp), allocatable :: val(:)
   end type CoeffEntry

   type, public :: CoeffDict
      private
      type(CoeffEntry), allocatable :: entries(:)
   contains
      procedure :: put => coeff_put
      procedure :: get => coeff_get
   end type CoeffDict

contains

   integer function find_key(self, key) result(pos)
      class(CoeffDict), intent(in) :: self
      type(CoeffKey), intent(in)   :: key
      type(CoeffKey)               :: actual
      integer                      :: i

      pos = 0
      if (.not. allocated(self%entries)) return

      do i = 1, size(self%entries)
         associate (actual => self%entries(i)%key)
            if (nint(2.d0*actual%J) == nint(2.d0*key%J) .and. &
                actual%parity == key%parity .and. &
                actual%int_indx == key%int_indx) then
               pos = i
               return
            end if
         end associate
      end do
   end function find_key

   subroutine coeff_put(self, key, val)
      class(CoeffDict), intent(inout) :: self
      type(CoeffKey), intent(in)      :: key
      type(CoeffComp), intent(in)     :: val
      type(CoeffEntry)                :: new
      integer :: pos

      pos = find_key(self, key)
      if (pos > 0) then
         self%entries(pos)%val = [self%entries(pos)%val, val]
         return
      end if

      new%key = key
      new%val = [val]

      if (.not. allocated(self%entries)) allocate (self%entries(0))
      self%entries = [self%entries, new]
   end subroutine coeff_put

   subroutine coeff_get(self, key, val, found)
      class(CoeffDict), intent(in)              :: self
      type(Coeffkey), intent(in)                :: key
      type(CoeffComp), allocatable, intent(out) :: val(:)
      logical, intent(out)                      :: found
      integer :: pos

      pos = find_key(self, key)
      found = pos > 0
      if (found) val = self%entries(pos)%val
   end subroutine coeff_get

   !---------------------------------------------------------------------------!
   ! Read head of eigenvib vect
   !---------------------------------------------------------------------------!
   logical function is_head_eigenvib(line)
      implicit none

      character(len=256), intent(in) :: line
      integer :: a, c
      real(kind=8) :: b

      read (line, *, err=999) a, b, c

      is_head_eigenvib = .true.
      return

999   is_head_eigenvib = .false.
   end function

   !---------------------------------------------------------------------------!
   ! Parsea el archivo de autofunciones de vibración de DUO
   !---------------------------------------------------------------------------!
   subroutine parse_duo_vib_einfun(fname, npoints, nvib, vibmat)
      implicit none

      character(len=*), intent(in) :: fname
      integer, intent(in) :: npoints, nvib
      real(kind=8), intent(out) :: vibmat(npoints, nvib)

      character(len=256) :: line
      integer :: iunit, ios, ncurrvib, ncurrpoint, auxint
      real(kind=8) :: val, eval

      character(128)       :: gen_msg
      logical              :: v_read(nvib)
      integer              :: iv
      integer, allocatable :: read_levels(:)

      open (newunit=iunit, file=fname, status='old', action='read')

      v_read = .false.

      do
         read (iunit, '(A)', iostat=ios) line
         if (ios /= 0) exit

         if (is_head_eigenvib(line)) then
            ncurrpoint = 1
            read (line, *) auxint, eval, auxint, ncurrvib
            ncurrvib = ncurrvib + 1

            if (ncurrvib > nvib) then
               exit
            end if
         else if (index(line, 'End of contracted basis') /= 0) then
            exit
         else
            read (line, *) val
            vibmat(ncurrpoint, ncurrvib) = val

            if (ncurrpoint == npoints) v_read(ncurrvib) = .true.
            ncurrpoint = ncurrpoint + 1
         end if
      end do

      close (iunit)

      read_levels = pack([(iv - 1, iv=1, nvib)], v_read)
      call log_verbose("Vibrational levels read from "//trim(fname))
      do iv = 1, size(read_levels), 10
         write (gen_msg, '(10(I0,1x))') &
            read_levels(iv:min(iv + 9, size(read_levels)))
         call log_verbose(gen_msg)
      end do
   end subroutine

   !---------------------------------------------------------------------------!
   ! Reading J values E and quantum numbers
   !---------------------------------------------------------------------------!

   subroutine read_J_values(fname, syst, nvib_max, j_max, levels)
      implicit none

      character(len=*), intent(in)            :: fname, syst
      integer, optional, intent(in)           :: nvib_max
      real(8), optional, intent(in)           :: j_max

      type(RvbLvl), intent(out), allocatable  :: levels(:)
      type(RvbLvl), allocatable               :: buffer(:), amp(:)
      type(RvbLvl)                            :: level

      integer                                 :: iunit, ios, ios_cols, num_lin, n
      character(len=4096)                     :: line
      character(len=256)                      :: msg
      character(len=64)                       :: col4, col7, first(3)
      character(len=16)                       :: sign

      character(256)                          :: gen_msg

      open (newunit=iunit, file=fname, status='old', action='read', &
            iostat=ios, iomsg=msg)
      if (ios /= 0) then
         print *, trim(fname), trim(msg)
         stop 1
      end if

      allocate (buffer(256))
      n = 0
      num_lin = 0

      do
         read (iunit, '(A)', iostat=ios, iomsg=msg) line
         if (ios /= 0) exit

         num_lin = num_lin + 1
         if (ios /= 0) then
            print *, trim(fname), trim(msg)
         end if

         line = adjustl(line)
         if (len_trim(line) == 0) cycle
         if (line(1:1) == "#") cycle

         !Cols: J, ind, eval, stt, vibn, lambda, sval, sigma, omega, parity, aux, aux
         read (line, *) level%J, level%int_indx, level%Eval, col4, level%v, &
            level%Lambda, col7, level%Sigma, level%Om, sign

         if (ios /= 0) then
            read (line, *, iostat=ios_cols) first
            if (ios_cols /= 0) cycle
            print *, trim(fname), trim(msg)
            stop 1
         end if

         if (present(nvib_max)) then
            if (level%v >= nvib_max) cycle
         end if
         if (present(j_max)) then
            if (level%J >= j_max) cycle
         end if

         if (level%int_indx <= 0) then
            print *, "Indice no valido"
            stop 1
         end if

         level%parity = merge(1, 0, sign == "-")
         level%syst = syst

         if (n == size(buffer)) then
            allocate (amp(2*size(buffer)))
            amp(1:n) = buffer(1:n)
            call move_alloc(amp, buffer)
         end if

         n = n + 1
         buffer(n) = level

         if (mod(n, 250) == 0) then
            write (gen_msg, '(A,I0,A,F0.1,A,I0,A,I0)') &
               "Saving levels: ", n, " | Last J=", level%J, &
               " | v=", level%v, " | index=", level%int_indx
            call log_verbose(trim(syst)//" | "//trim(gen_msg))
         end if
      end do

      close (iunit)
      allocate (levels(n))
      levels = buffer(1:n)
      write (gen_msg, '(A,I0)') "Total number of saved levels: ", n
      call log_verbose(trim(syst)//" | "//trim(gen_msg))
   end subroutine read_J_values

   !---------------------------------------------------------------------------!
   ! Reading coefficients
   !---------------------------------------------------------------------------!

   subroutine read_coeffs(fname, dic)
      use iso_fortran_env, only: real64, iostat_end, error_unit
      implicit none

      character(*), intent(in)     :: fname
      type(CoeffDict), intent(out) :: dic

      integer, parameter           :: max_lin = 4096
      character(max_lin)           :: line
      character(256)               :: msg
      character(:), allocatable    :: fields
      integer                      :: start((max_lin + 1)/2), endf((max_lin + 1)/2)
      integer                      :: iunit, ios, ios_cols, num_lin
      type(CoeffKey)               :: key
      type(CoeffComp)              :: coeff
      real(8)                      :: coeff_real, col5, col8, first
      logical                      :: in_table

      integer, parameter           :: log_every = 100000
      integer                      :: ncoeff
      character(256)               :: gen_msg

      in_table = .false.

      open (newunit=iunit, file=fname, status="old", action="read", &
            iostat=ios, iomsg=msg)
      if (ios /= 0) then
         write (error_unit, '(a,": ",a)') trim(fname), trim(msg)
         error stop 1
      end if

      ncoeff = 0
      num_lin = 0
      do
         read (iunit, '(A)', iostat=ios, iomsg=msg) line
         if (IS_IOSTAT_END(ios)) exit
         num_lin = num_lin + 1

         if (ios /= 0) then
            write (error_unit, '(a,": ",i0,": ",a)') &
               trim(fname), num_lin, trim(msg)
            error stop 1
         end if

         line = adjustl(line)
         if (len_trim(line) == 0) cycle
         if (line(1:1) == "#") cycle

         if (.not. in_table) then
            if (line(1:1) == "|" .and. index(line, "Coeff.") > 0 .and. &
                index(line, "Omega") > 0) in_table = .true.
            cycle
         end if

         if (trim(line) == "End of eigenvector") exit

         read (line, *, iostat=ios, iomsg=msg) key%int_indx, key%J, key%parity, coeff%coeff, col5, &
            coeff%v_basis, coeff%lambda, col8, coeff%Sigma, coeff%Om
!        print *, key%int_indx, key%J, key%parity, coeff%coeff, col5, &
!           coeff%v_basis, coeff%lambda, col8, coeff%Sigma, coeff%Om

         if (ios /= 0) then
            read (line, *, iostat=ios_cols) first
            if (ios_cols /= 0) cycle
            print *, trim(fname), num_lin, trim(msg)
            stop 1
         end if

         if (key%int_indx <= 0) then
            print *, "Indice no valido"
            stop 1
         end if

         call dic%put(key, coeff)

         ncoeff = ncoeff + 1
         if (mod(ncoeff, log_every) == 0) then
            write (gen_msg, '(A,I0,A,I0,A,F0.1,A,I0,A,I0)') &
               "Coefficients stored: ", ncoeff, &
               " | file_line=", num_lin, " | J=", key%J, &
               " | level index=", key%int_indx, " | v_basis=", coeff%v_basis
            call log_verbose(trim(gen_msg))
         end if
      end do

      close (iunit)
      write (gen_msg, '(A,I0)') "Total coefficients stored: ", ncoeff
      call log_verbose(gen_msg)
   end subroutine read_coeffs

   subroutine read_r_grid(fname, npts, rvals)
      implicit none
      character(*), intent(in)          :: fname
      integer, intent(in)               :: npts
      real(8), allocatable, intent(out) :: rvals(:)

      character(4096)                   :: line
      character(256)                    :: msg
      integer                           :: iunit, ios, n, num_line, hash
      real(8)                           :: rval

      if (npts < 1) error stop "npts must be positive"

      open (newunit=iunit, file=fname, status="old", action="read", &
            iostat=ios, iomsg=msg)
      if (ios /= 0) then
         print *, trim(fname), trim(msg)
         error stop 1
      end if

      allocate (rvals(npts))
      n = 0
      num_line = 0

      do
         read (iunit, '(A)', iostat=ios, iomsg=msg) line
         if (is_iostat_end(ios)) exit
         num_line = num_line + 1
         if (ios /= 0) then
            print *, trim(fname), num_line, trim(msg)
            error stop 1
         end if

         hash = index(line, "#")
         if (hash > 0) line(hash:) = " "
         if (verify(line, " "//achar(9)//achar(13)) == 0) cycle

         ! Reading only first column
         read (line, *, iostat=ios, iomsg=msg) rval
         if (ios /= 0) then
            print *, trim(fname), num_line, trim(msg)
            error stop 1
         end if

         if (n == npts) error stop "Grid has more values than npts"
         n = n + 1
         rvals(n) = rval
      end do

      close (iunit)
      if (n /= npts) error stop "Grid has less values than npts"

   end subroutine read_r_grid

end module read_data


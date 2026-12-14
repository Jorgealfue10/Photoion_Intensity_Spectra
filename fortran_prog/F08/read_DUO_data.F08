module intCalcs
   implicit none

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
      complex(8) :: coeff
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
      type(CoeffComp) :: val
   end type CoeffEntry

   type, public :: CoeffDict
      private
      type(CoeffEntry), allocatable :: entries(:)
   contains
      procedure :: put => coeff_put
      procedure :: get => coeff_get
   end type CoeffDict

   type, public :: DysonEntry
      character(32) :: state
      integer       :: n_indx
      integer       :: n_om
      integer, allocatable :: indx(:)
      real(real64), allocatable :: oms(:)
   end type DysonEntry

   type state_map
      character(len=20) :: name
      integer, allocatable :: idx(:)
      real(8), allocatable :: val(:)
   end type state_map

contains

   integer function find_key(self, key) result(indx)
      class(CoeffDict), intent(in) :: self
      type(CoeffKey), intent(in) :: key
      type(CoeffKey)             :: actual
      integer :: i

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
      type(CoeffEntry), allocatable   :: new(:)
      integer :: pos

      pos = buscar_clave(self, key)
      if (pos > 0) then
         self%entries(pos)%val = val
         return
      end if

      if (allocated(self%entries)) then
         allocate (nuevas, source=[self%entries, CoeffEntry(key, val)])
      else
         allocate (nuevas, source=[CoeffEntry(key, val)])
      end if

      call move_alloc(nuevas, self%entries)
   end subroutine coeff_put

   subroutine coeff_get(self, key, val, found)
      class(CoeffDict), intent(in) :: self
      type(Coeffkey), intent(in)   :: key
      type(CoeffComp), intent(out) :: val
      logical, intent(out)         :: found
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

      character(len=256), intent(inout) :: fname
      integer, intent(in) :: npoints, nvib
      real(kind=8), intent(out) :: vibmat(npoints, nvib)

      character(len=256) :: line
      integer :: iunit, ios, ncurrvib, ncurrpoint, auxint
      real(kind=8) :: val, eval

      fname = trim(fname)

      open (newunit=iunit, file=fname, status='old', action='read')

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
            ncurrpoint = ncurrpoint + 1
         end if
      end do

      close (iunit)
   end subroutine

   !---------------------------------------------------------------------------!
   ! Bra ket overlap
   !---------------------------------------------------------------------------!

   subroutine bra_ket(npoints, vib_ini, vib_fin, dymat, braket)
      implicit none

      integer, intent(in) :: npoints
      real(kind=8), intent(in) :: vib_ini(npoints), vib_fin(npoints)
      real(kind=8), intent(in) :: dymat(npoints, npoints)
      real(kind=8), intent(out) :: braket

      braket = dot_product(vib_fin, matmul(dymat, vib_ini))
   end subroutine

   !---------------------------------------------------------------------------!
   ! Bra ket overlap with coefficients
   !---------------------------------------------------------------------------!

   subroutine bra_ket_coef(npoints, nvib, vib_ini, vib_fin, dymat, coef_ini, coef_fin, braket)
      implicit none

      integer, intent(in) :: npoints, nvib
      real(kind=8), intent(in) :: vib_ini(npoints), vib_fin(npoints)
      complex(kind=8), intent(in) :: coef_ini(nvib), coef_fin(nvib)
      real(kind=8), intent(in) :: dymat(npoints, npoints)
      real(kind=8), intent(out) :: braket

      integer :: i
      real(kind=8) :: aux

      if (range(coef_ini) == 0 .or. range(coef_fin) == 0) then
         call bra_ket(npoints, vib_ini, vib_fin, dymat, braket)
      else
         braket = dot_product(vib_fin, matmul(dymat, vib_ini))
         braket = braket*real(dot_product(conjg(coef_fin), coef_ini))
      end if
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
         read (iunit, '(A)', iostat=ios, iosmsg=msg) line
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
      end do

      close (iunit)
      allocate (levels(n))
      levels = buffer(1:n)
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
      integer                      :: iunit, ios, num_lin
      type(CoeffKey)               :: key
      type(CoeffComp)              :: coeff
      real(real64)                 :: coeff_real, col5, col8

      open (newunit=iunit, filename=fname, status="old", action="read", &
            iostat=ios, iomsg=msg)
      if (ios /= 0) then
         write (error_unit, '(a,": ",a)') trim(fname), trim(msg)
         error stop 1
      end if

      num_lin = 0
      do
         read (iunint, '(A)', iostat=ios, iosmsg=msg) line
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

         read (line, *) key%int_indx, key%J, key%parity, coeff%coeff, col5, &
            coeff%v_basis, coeff%lambda, col8, coeff%Sigma, coeff%Om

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
      end do

      close (iunit)
   end subroutine read_coeffs

   !---------------------------------------------------------------------------!
   ! Reading Dyson Norms by sigma
   subroutine read_dyson_map(iunit, entries)
      implicit none
      integer, intent(in)                        :: iunit
      type(DysonEntry), allocatbale, intent(out) :: entries(:)

      character(4096)                            :: line
      integer                                    :: n_states, i, ios

      read (iunit, *, iostat=ios) n_states
      if (ios /= 0) error stop
      if (n_states < 0) error stop

      allocate (entries(n_states))

      do i = 1, n_states
         read (iunit, '(A)', iostat=ios) line
         if (ios /= 0) error stop

         associate (entrie => entries(i))
            read (line, *, iostat=ios) &
               entrie%state, entrie%n_indx, entrie%n_om
            if (ios /= 0) error stop "Dyson header invalid"
            if (min(entrie%n_indx, entrie%n_om) < 1) &
               error stop "Each state needs at least an index and an Omega"

            allocate (entrie%indx(entrie%n_indx))
            allocate (entrie%oms(entrie%n_om))

            read (line, *, iostat=ios) &
               entrie%state, entrie%n_indx, entri%n_om, &
               entrie%indx, entrie%oms
            if (ios /= 0) error stop "Bad reading of indx and omegas"
         end associate
      end do
   end subroutine read_dyson_map

   subroutine append_sigma(sigma_dict, ndict, key, nr, dyson)
      implicit none
      integer, intent(inout) :: ndict, nr
      type(dys_dictt), intent(inout) :: sigma_dict(ndict)
      type(dys_key), intent(in) :: key
      real(kind=8), intent(in) :: dyson(nr)

      integer :: i
      logical :: found

      found = .false.
      do i = 1, ndict
         if (sigma_dict(i)%used) then
            if (same_dys_key(sigma_dict(i)%key, key)) then
               sigma_dict(i)%val = sigma_dict(i)%val + dyson**2
               found = .true.
               exit
            end if
         end if
      end do

      if (.not. found) then
         ndict = ndict + 1
         sigma_dict(ndict)%used = .true.
         sigma_dict(ndict)%key = key
         allocate (sigma_dict(ndict)%val(size(dyson)))
         sigma_dict(ndict)%val = dyson**2
      end if
   end subroutine

   subroutine read_dys_bySigma(d1, d2, sd1, sd2, nd1, nd2, path, dict, ndict, r)
      implicit none

      integer, intent(in) :: nd1, nd2
      integer, intent(in) :: d1(nd1), d2(nd2)
      real(kind=8), intent(in) :: sd1(nd1), sd2(nd2)
      character(len=*), intent(in) :: path
      type(dys_dictt), intent(out) :: dict(nd1*nd2)
      integer, intent(out) :: ndict
      real(kind=8), allocatable, intent(out) :: r(:)

      integer :: i, j, nr
      real(kind=8) :: sigma_i, sigma_j
      real(kind=8), allocatable :: dyson(:)
      type(dys_key) :: key

      character(len=256) :: fname

      ndict = 0
      do i = 1, nd1
         do j = 1, nd2
            sigma_i = sd1(i)
            sigma_j = sd2(j)
            key%vals = [sigma_i, sigma_j]

            write (fname, '(A,"dyson_",I2.2,"_",I2.2,".dat")') trim(path), d1(i), d2(j)

            call read_dyson_file(fname, r, dyson, nr)
            ndict = ndict + 1
            dict(ndict)%val = dyson

            ! call append_sigma(dict, ndict, key, nr, dyson)

         end do
      end do

   end subroutine

   !---------------------------------------------------------------------------!
   ! Utility functions
   !---------------------------------------------------------------------------!

   integer function count_values(line)
      implicit none
      character(len=*), intent(in) :: line
      integer :: i
      count_values = 0
      do i = 1, len_trim(line)
         if (line(i:i) /= ' ' .and. (i == 1 .or. line(i - 1:i - 1) /= ' ')) then
            count_values = count_values + 1
         end if
      end do
   end function

end module intCalcs


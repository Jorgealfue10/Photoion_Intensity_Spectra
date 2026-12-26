module dyson_calc
   use mod_log
   use mod_spline
   implicit none
   private
   public :: DysonEntry, DysonSplineEntry, read_dyson_splines

   type, public :: DysonEntry
      real(8), allocatable :: omega(:)
      integer, allocatable :: indx(:)
      integer              :: n_indx, n_omega
      character(32)        :: state
   end type DysonEntry

   type :: Dys_Val
      integer :: indx(2)
      real(8), allocatable :: dys(:)
   end type Dys_Val

   type :: Dys_Key
      real(8) :: omega_i, omega_f
   end type Dys_Key

   type, private :: Dys_Entry
      type(Dys_Key) :: key
      type(Dys_Val) :: val
   end type Dys_Entry

   type, public :: DysonRaw
      private
      type(Dys_Entry), allocatable :: entries(:)
   end type DysonRaw

   type :: DysonDict
      private
      type(Dys_entry), allocatable :: entries(:)
   contains
      procedure :: put_indexes => dyson_put_indexes
      procedure :: set_dys => dyson_set_dys
      procedure :: get => dyson_get
   end type DysonDict

   type :: DysonSplineEntry
      type(spline1d)     :: spline
      integer            :: omega_i, omega_f
   end type DysonSplineEntry

   type :: VibBKSlot
      real(8), allocatable :: mat(:, :)
   end type VibBKSlot

contains

   integer function find_dyson(self, key) result(pos)
      class(DysonDict), intent(in) :: self
      type(Dys_Key), intent(in)    :: key
      integer                      :: i

      pos = 0
      if (.not. allocated(self%entries)) return

      do i = 1, size(self%entries)
         if (self%entries(i)%key%omega_i == key%omega_i .and. &
             self%entries(i)%key%omega_f == key%omega_f) then
            pos = i
            return
         end if
      end do
   end function find_dyson

   subroutine dyson_put_indexes(self, key, indx)
      class(DysonDict), intent(inout) :: self
      type(Dys_Key), intent(in)       :: key
      integer, intent(in)             :: indx(2)

      type(Dys_Entry)                 :: entry
      integer                         :: pos

      pos = find_dyson(self, key)
      if (pos > 0) then
         if (any(self%entries(pos)%val%indx /= indx)) &
            error stop "Omega pairs already included"
         return
      end if

      entry%key = key
      entry%val%indx = indx

      if (.not. allocated(self%entries)) allocate (self%entries(0))
      self%entries = [self%entries, entry]
   end subroutine dyson_put_indexes

   subroutine dyson_set_dys(self, key, dys)
      class(DysonDict), intent(inout) :: self
      type(Dys_key), intent(in)       :: key
      real(8), intent(in)             :: dys(:)
      integer                         :: pos

      pos = find_dyson(self, key)
      if (pos == 0) error stop "No Dyson indexes registered"
      self%entries(pos)%val%dys = dys
   end subroutine dyson_set_dys

   subroutine dyson_get(self, key, found, indx, dys)
      class(DysonDict), intent(in)       :: self
      type(Dys_Key), intent(in)          :: key
      logical, intent(out)               :: found
      integer, intent(out)               :: indx(2)
      real(8), allocatable, intent(out), optional :: dys(:)
      integer                            :: pos

      pos = find_dyson(self, key)
      found = pos > 0
      if (.not. found) return

      indx = self%entries(pos)%val%indx
      if (present(dys)) then
         if (allocated(self%entries(pos)%val%dys)) dys = self%entries(pos)%val%dys
      end if
   end subroutine dyson_get

   subroutine build_dys_raw(neutral, cation, raw)
      implicit none
      type(DysonEntry), intent(in) :: neutral, cation
      type(DysonRaw), intent(out)  :: raw
      integer                      :: i, j, k, idx_i, idx_f

      if (neutral%n_indx /= 1 .and. neutral%n_indx /= neutral%n_omega) &
         error stop "Bad neutral dyson map"
      if (cation%n_indx /= 1 .and. cation%n_indx /= cation%n_omega) &
         error stop "Bad cation dyson map"

      allocate (raw%entries(neutral%n_omega*cation%n_omega))

      k = 0
      do i = 1, neutral%n_omega
         idx_i = neutral%indx(min(i, neutral%n_indx))
         do j = 1, cation%n_omega
            idx_f = cation%indx(min(j, cation%n_indx))
            k = k + 1
            raw%entries(k)%key = Dys_Key(neutral%omega(i), cation%omega(j))
            raw%entries(k)%val%indx = [idx_i, idx_f]
         end do
      end do

   end subroutine build_dys_raw

   subroutine read_dyson_raw(dic, dyson_path, r_ref, bohr_to_angstrom)
      implicit none
      type(DysonRaw), intent(inout)        :: dic
      character(*), intent(in)              :: dyson_path
      real(8), allocatable, intent(out)     :: r_ref(:)
      logical, optional, intent(in)         :: bohr_to_angstrom

      real(8), parameter                    :: bohr_in_angstrom = 0.529177210903d0
      real(8), parameter                    :: atol = 1.d-8, rtol = 1.d-5
      real(8), allocatable                  :: r(:), dys(:)
      character(32)                         :: label_i, label_f
      character(:), allocatable             :: fname
      integer                               :: k, prev, indx(2)
      logical                               :: convert

      convert = .true.
      if (present(bohr_to_angstrom)) convert = bohr_to_angstrom

      if (.not. allocated(dic%entries)) then
         allocate (r_ref(0))
         return
      end if

      do k = 1, size(dic%entries)
         indx = dic%entries(k)%val%indx

         do prev = 1, k - 1
            if (all(dic%entries(prev)%val%indx == indx)) exit
         end do

         if (prev < k) then
            dic%entries(k)%val%dys = dic%entries(prev)%val%dys
            cycle
         end if

         write (label_i, '(i0.2)') indx(1)
         write (label_f, '(i0.2)') indx(2)
         fname = 'dyson_'//trim(label_i)//'_'//trim(label_f)//'.dat'
         if (len_trim(dyson_path) > 0) fname = trim(dyson_path)//'/'//fname

         call read_dyson_file(fname, r, dys)

         if (.not. allocated(r_ref)) then
            call move_alloc(r, r_ref)
         else
            if (size(r) /= size(r_ref)) error stop "Different number of r values"
            if (.not. all(abs(r - r_ref) <= atol + rtol*abs(r_ref))) error stop "Malla distinta"
         end if

         call move_alloc(dys, dic%entries(k)%val%dys)
      end do

      if (.not. allocated(r_ref)) allocate (r_ref(0))
      if (convert) r_ref = r_ref*bohr_in_angstrom
   end subroutine read_dyson_raw

   subroutine read_dyson_file(fname, r, dys)
      implicit none
      character(*), intent(in)             :: fname
      real(8), allocatable, intent(out)    :: r(:), dys(:)
      real(8), allocatable                 :: data(:, :), larger(:, :)
      character(4096)                      :: line
      character(256)                       :: msg
      integer                              :: iunit, ios, n, num_line, hash

      open (newunit=iunit, file=fname, status='old', action="read", &
            iostat=ios, iomsg=msg)
      if (ios /= 0) then
         print *, trim(fname), ": ", trim(msg)
         error stop 1
      end if

      allocate (data(2, 256))
      n = 0
      num_line = 0

      do
         read (iunit, '(A)', iostat=ios, iomsg=msg) line
         if (is_iostat_end(ios)) exit
         num_line = num_line + 1
         if (ios /= 0) then
            print *, trim(fname), " ", num_line, ": ", trim(msg)
            error stop 1
         end if

         hash = index(line, '#')
         if (hash > 0) line(hash:) = ' '
         if (verify(line, ' '//achar(9)//achar(13)) == 0) cycle

         if (n == size(data, 2)) then
            allocate (larger(2, 2*size(data, 2)))
            larger(:, :n) = data
            call move_alloc(larger, data)
         end if

         read (line, *, iostat=ios) data(:, n + 1)
         n = n + 1
      end do

      close (iunit)
      if (n < 2) error stop "Not enough data"
      r = data(1, :n)
      dys = data(2, :n)

   end subroutine read_dyson_file

   subroutine dys_comb(raw, mode, combined)
      implicit none
      type(DysonRaw), intent(in)        :: raw
      character(*), optional, intent(in) :: mode
      type(DysonDict), intent(out)       :: combined

      character(:), allocatable          :: method
      integer                            :: k, pos

      method = "quadrature"
      if (present(mode)) method = trim(mode)

      if (method /= "quadrature" .and. method /= "sum" .and. method /= "subs") &
         error stop "Dyson comb mode must be 'quadrature', 'sum' or 'subs'"

      allocate (combined%entries(0))
      if (.not. allocated(raw%entries)) return

      do k = 1, size(raw%entries)
         associate (src => raw%entries(k))
            if (.not. allocated(src%val%dys)) &
               error stop "Dyson data not okay"

            pos = find_dyson(combined, src%key)

            if (pos == 0) then
               combined%entries = [combined%entries, src]
               pos = size(combined%entries)

               if (method == "quadrature") &
                  combined%entries(pos)%val%dys = src%val%dys**2
               cycle
            end if

            associate (dst => combined%entries(pos)%val)
               if (size(dst%dys) /= size(src%val%dys)) &
                  error stop "Different size of Dys values"

               select case (method)
               case ("quadrature")
                  dst%dys = dst%dys + src%val%dys**2
               case ("sum")
                  dst%dys = dst%dys + src%val%dys
               case ("subs")
                  dst = src%val
               end select
            end associate
         end associate
      end do

      if (method == "quadrature") then
         do k = 1, size(combined%entries)
            associate (dys => combined%entries(k)%val%dys)
               dys = sqrt(dys)
            end associate
         end do
      end if

   end subroutine dys_comb

   subroutine init_dys_spline(combined, r_ref, splines)
      implicit none
      type(DysonDict), intent(in)                      :: combined
      real(8), intent(in)                              :: r_ref(:)
      type(DysonSplineEntry), allocatable, intent(out) :: splines(:)
      integer                                          :: k

      if (.not. allocated(combined%entries)) then
         allocate (splines(0))
         return
      end if

      allocate (splines(size(combined%entries)))

      do k = 1, size(combined%entries)
         associate (entry => combined%entries(k))
            if (.not. allocated(entry%val%dys)) &
               error stop "Not enough values to init spline"

            splines(k)%omega_i = nint(2.d0*entry%key%omega_i)
            splines(k)%omega_f = nint(2.d0*entry%key%omega_f)

            call init_spline(splines(k)%spline, r_ref, entry%val%dys)
         end associate
      end do
   end subroutine init_dys_spline

   subroutine read_dyson_splines(neutral, cation, dyson_path, splines, r_ref, &
                                 combine_mode, spline_type, bohr_to_angstrom, raw, combined)
      implicit none
      type(DysonEntry), intent(in)                     :: neutral, cation
      character(*), intent(in)                         :: dyson_path
      type(DysonSplineEntry), allocatable, intent(out) :: splines(:)
      real(8), allocatable, intent(out)                :: r_ref(:)

      character(*), optional, intent(in)               :: combine_mode, spline_type
      logical, optional, intent(out)                   :: bohr_to_angstrom
      type(DysonRaw), optional, intent(out)            :: raw
      type(DysonDict), optional, intent(out)           :: combined

      type(DysonRaw)                                   :: raw_data
      type(DysonDict)                                  :: combined_data

      character(256)                                   :: gen_msg

      ! Only cubic splines for the moment
      if (present(spline_type)) then
         if (trim(spline_type) /= "cubic") &
            error stop "splines must be cubic for the moment"
      end if

      call build_dys_raw(neutral, cation, raw_data)
      write (gen_msg, '(A,I0)') "Raw Dyson contributions: ", size(raw_data%entries)
      call log_verbose(gen_msg)

      call read_dyson_raw(raw_data, dyson_path, r_ref, &
                          bohr_to_angstrom=bohr_to_angstrom)
      if (size(r_ref) > 0) then
         write (gen_msg, '(A,I0,A,F10.5,A,F10.5)') &
            "Dyson radial grid: ", size(r_ref), "points | R = ", &
            minval(r_ref), " -> ", maxval(r_ref)
         call log_verbose(gen_msg)
      end if

      call log_verbose("Combining Dyson curves by omega pairs. ")
      call dys_comb(raw_data, mode=combine_mode, combined=combined_data)

      call log_verbose("Building Dyson splines")
      call init_dys_spline(combined_data, r_ref, splines)

      if (present(raw)) call move_alloc(raw_data%entries, raw%entries)
      if (present(combined)) call move_alloc(combined_data%entries, combined%entries)

      write (gen_msg, '(A,I0)') "Dyson splines created: ", size(splines)
      call log_verbose(trim(gen_msg))
   end subroutine read_dyson_splines

end module dyson_calc

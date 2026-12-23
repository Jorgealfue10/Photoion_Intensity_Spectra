module mod_log
   use, intrinsic :: iso_fortran_env, only: error_unit
   implicit none
   private
   public :: init_log, log_info, log_verbose, log_debug, close_log

   integer :: unit_log = error_unit
   integer :: unit_debug = error_unit
   logical :: verbose_enabled = .false.
   logical :: debug_enabled = .false.

contains
   subroutine init_log(verbose, debug)
      logical, intent(in) :: verbose, debug
      character(len=11)   :: log_file

      verbose_enabled = verbose
      debug_enabled = debug

      log_file = "info.log"
      if (verbose) log_file = "verbose.log"
      open (newunit=unit_log, file=trim(log_file), &
            status="replace", action="write")

      if (debug) then
         open (newunit=unit_debug, file="debug.log", &
               status="replace", action="write")
      end if
   end subroutine init_log

   subroutine close_log(verbose, debug)
      logical, intent(in) :: verbose, debug
      verbose_enabled = verbose
      debug_enabled = debug

      if (debug_enabled) close (unit_debug)
      close (unit_log)
   end subroutine close_log

   subroutine log_info(message)
      character(*), intent(in) :: message
      write (unit_log, '(a)') message
      flush (unit_log)
   end subroutine

   subroutine log_verbose(message)
      character(*), intent(in) :: message
      if (verbose_enabled) call log_info("[verbose] "//message)
   end subroutine

   subroutine log_debug(message)
      character(*), intent(in) :: message
      if (debug_enabled) then
         write (unit_debug, '(a)') "[debug] "//message
         flush (unit_debug)
      end if
   end subroutine

end module mod_log

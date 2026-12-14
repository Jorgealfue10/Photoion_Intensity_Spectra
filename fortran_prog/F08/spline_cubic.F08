module mod_spline
   use, intrinsic :: iso_fortran_env, only: real64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: spline1d, init_spline, eval_spline

   type :: spline1d
      real(real64), allocatable :: x(:), y(:), y2(:)
   end type spline1d

contains

   subroutine init_spline(s, x_in, y_in)
      type(spline1d), intent(out) :: s
      real(real64), intent(in) :: x_in(:), y_in(:)

      real(real64), allocatable :: u(:)
      real(real64) :: dx_left, dx_right, sig, p
      integer :: n, i

      n = size(x_in)
      if (n < 2 .or. size(y_in) /= n) &
         error stop "init_spline: x e y deben tener el mismo tamaño y al menos dos puntos"
      if (any(.not. ieee_is_finite(x_in))) &
         error stop "init_spline: los nodos x deben ser finitos"
      if (any(x_in(2:n) <= x_in(1:n - 1))) &
         error stop "init_spline: los nodos x deben estar en orden estrictamente creciente"

      s%x = x_in
      s%y = y_in
      allocate (s%y2(n), u(n - 1))

      ! Cúbica natural con segunda derivada nula en ambos extremos.
      s%y2(1) = 0.0_real64
      s%y2(n) = 0.0_real64
      u(1) = 0.0_real64

      do i = 2, n - 1
         dx_left = s%x(i) - s%x(i - 1)
         dx_right = s%x(i + 1) - s%x(i)
         sig = dx_left/(s%x(i + 1) - s%x(i - 1))
         p = 2.0_real64 + sig*s%y2(i - 1)

         s%y2(i) = (sig - 1.0_real64)/p
         u(i) = (6.0_real64*((s%y(i + 1) - s%y(i))/dx_right - &
                             (s%y(i) - s%y(i - 1))/dx_left)/ &
                 (s%x(i + 1) - s%x(i - 1)) - sig*u(i - 1))/p
      end do

      do i = n - 1, 1, -1
         s%y2(i) = s%y2(i)*s%y2(i + 1) + u(i)
      end do
   end subroutine init_spline

   impure elemental subroutine eval_spline(s, xval, yval)
      type(spline1d), intent(in) :: s
      real(real64), intent(in) :: xval
      real(real64), intent(out) :: yval

      real(real64) :: h, a, b, slope
      integer :: n, lo, hi, mid

      if (.not. allocated(s%x)) error stop "eval_spline: spline sin inicializar"
      n = size(s%x)

      ! Mantener la extrapolación por secantes de la versión original.
      if (xval <= s%x(1)) then
         slope = (s%y(2) - s%y(1))/(s%x(2) - s%x(1))
         yval = s%y(1) + slope*(xval - s%x(1))
         return
      end if

      if (xval >= s%x(n)) then
         slope = (s%y(n) - s%y(n - 1))/(s%x(n) - s%x(n - 1))
         yval = s%y(n) + slope*(xval - s%x(n))
         return
      end if

      lo = 1
      hi = n
      do while (hi - lo > 1)
         mid = lo + (hi - lo)/2
         if (s%x(mid) > xval) then
            hi = mid
         else
            lo = mid
         end if
      end do

      h = s%x(hi) - s%x(lo)
      a = (s%x(hi) - xval)/h
      b = (xval - s%x(lo))/h
      yval = a*s%y(lo) + b*s%y(hi) + &
             ((a**3 - a)*s%y2(lo) + (b**3 - b)*s%y2(hi))*h**2/6.0_real64
   end subroutine eval_spline

end module mod_spline



!  Linear interpolation subroutine. Similiar to one in Numerical Recipes.
      subroutine lint(xa,ya,n,flag,khi,klo,x,y)
      implicit none
      logical flag
      integer n
!  try double precision here
       real*8 x, y, xa(n), ya(n)
!      double precision x, y, xa(n), ya(n)
      integer k, khi, klo
       real*8 a, b, h
!      double precision a, b, h

! Arguments:
!      xa = array of x-values of function to be interpolated
!      ya =   "   "  y   "    "      "     "  "      "
!      n = diminsion of xa and ya
!      flag -> false if lint was recently called with a smaller
!              value of x
!      khi = ?
!      klo = ?
!      hi micah

!     if x is outside the domain of the function, return 0.
!     if(x.le.xa(1).or.x.ge.xa(n)) then 
      if(x.le.xa(1)) then 
          y = 0.
      else
!     The callers give arrays with room for n points that hold fewer. The rest
!     is padding, so the data end where xa stops increasing. Start from the
!     last interval if x has not moved back, else from the first one.
          if(klo.lt.1 .or. klo.ge.n) klo = 1
          if(xa(klo).gt.x) klo = 1
    1     if(klo.lt.n-1) then
              if(xa(klo+1).lt.x .and. xa(klo+1).gt.xa(klo) .and.        &
     &           xa(klo+2).gt.xa(klo+1)) then
                  klo = klo + 1
                  goto 1
              end if
          end if
          khi = klo + 1
          flag = .false.
          h = xa(khi) - xa(klo)
          if (h .le. 0. .or. x .gt. xa(khi)) then
!         x lies beyond the data
              y = ya(klo)
              if (h .gt. 0.) y = ya(khi)
          else
!         find the interpolated value.
              a = (xa(khi) - x)/h
              b = (x - xa(klo))/h
              y = a*ya(klo) + b*ya(khi)
          end if
      end if
      return
      end


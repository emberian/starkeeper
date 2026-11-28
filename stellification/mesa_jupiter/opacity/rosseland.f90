! GS98 high-density Rosseland mean for the BH feedback only (Marigo et al. 2024).
module high_pressure_opacity
   use const_def, only: dp
   implicit none
   private
   public :: boundary_opacity
contains
   subroutine boundary_opacity(log_t, log_rho, x, z, kappa, ierr)
      real(dp), intent(in) :: log_t, log_rho, x, z
      real(dp), intent(inout) :: kappa
      integer, intent(inout) :: ierr
      integer, parameter :: nt = 211, nr = 25
      real(dp), save :: ts(nt), rs(nr), table(nr,nt)
      logical, save :: loaded = .false.
      character(len=2048) :: filename
      integer :: jt, jr, unit, ntemp, nrval, env_status
      real(dp) :: log_r, wt, wr, w, lo, hi
      if (ierr /= 0) return
      if (.not.loaded) then
         call get_environment_variable('BH_OPACITY_TABLE',filename,status=env_status)
         if (env_status==1) filename='high_pressure.dat'
         if (env_status<0) then
            ierr=-1
            return
         end if
         open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ierr)
         if (ierr /= 0) return
         read(unit,*,iostat=ierr) ntemp, nrval
         if (ierr == 0 .and. (ntemp /= nt .or. nrval /= nr)) ierr = -1
         if (ierr == 0) read(unit,*,iostat=ierr) rs
         do jt=1,nt
            if (ierr /= 0) exit
            read(unit,*,iostat=ierr) ts(jt),table(:,jt)
         end do
         close(unit)
         if (ierr /= 0) return
         loaded = .true.
      end if
      log_r = log_rho - 3d0*log_t + 18d0
      if (log_r <= rs(1) .or. log_t >= ts(nt) .or. log_t <= ts(1)) return
      if (abs(x - 0.7155d0)>0.001d0 .or. abs(z - 0.0142d0)>0.0001d0) then
         ierr=-1
         return
      end if
      jt=max(1,min(nt-1,count(ts <= log_t)))
      jr=max(1,min(nr-1,count(rs <= log_r)))
      wt=(log_t-ts(jt))/(ts(jt+1)-ts(jt))
      ! Above the maximum density use the value at log R=6 for this sensitivity.
      wr=(min(log_r,rs(nr))-rs(jr))/(rs(jr+1)-rs(jr))
      lo=table(jr,jt)+wr*(table(jr+1,jt)-table(jr,jt))
      hi=table(jr,jt+1)+wr*(table(jr+1,jt+1)-table(jr,jt+1))
      ! Smoothly recover native MESA at the overlap edges in T and low R.
      w=smoothstep((log_r-rs(1))/0.2d0)*smoothstep((ts(nt)-log_t)/0.05d0) &
         *smoothstep((log_t-ts(1))/0.05d0)
      kappa=10d0**((1d0-w)*log10(kappa)+w*(lo+wt*(hi-lo)))
   end subroutine

   pure real(dp) function smoothstep(t)
      real(dp), intent(in) :: t
      real(dp) :: u
      u=max(0d0,min(1d0,t))
      smoothstep=u*u*(3d0-2d0*u)
   end function
end module

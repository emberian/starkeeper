! Inner boundary of Bellinger et al. (2023), ApJ 959, 113, eqs. 1--4.
! The guarded trial-step update uses MESA r26.04.1 photo/retry state.
! x_integer_ctrl(1): 0 disables accretion; 1 Eddington, 2 min(Edd,conv),
! 3 photon trapping with the unregulated Bondi rate as the supply ceiling.
! x_ctrl(1:4): added seed (kg), epsilon, eta, max fractional step growth.
! Zero selects defaults of 0.08, 0.1 and 0.03 for the last three fields.
! x_logical_ctrl(1): coherent thin-disc efficiency from an initially
! nonrotating seed. x_logical_ctrl(2): use effective transport opacity
! for the accretion closure (published solar model); default uses photons.
module run_star_extras
   use const_def, only: dp, pi, Msun, clight, standard_cgrav, convective_mixing
   use star_def
   use star_lib, only: star_ptr, star_set_vars, star_set_m_and_dm, star_set_dm_bar
   use kap_lib, only: kap_get_radiative_opacity
   use chem_def, only: chem_isos
   implicit none
   private
   public :: extras_controls

   integer, parameter :: mb=1, lum=2, rb=3, cav=4, inflow=5, eps=6, chi=7, spin=8, le=9, lc=10, &
      krad=11, keff=12, cs=13, rho=14, g1=15, mrad=16, initial_mass=17, raw=18, tdyn=19, &
      gas_growth_time=20, conv=21, radial_resolution=22
   integer, parameter :: ncols=22, photo_format=260401
   character(len=maxlen_history_column_name), parameter :: titles(ncols) = [character(len=maxlen_history_column_name) :: &
      'bh_mass_g','bh_lum_erg_s','bh_radius_cm','bh_cavity_g','bh_inflow_g_s','bh_efficiency', &
      'bh_trap_ratio','bh_spin','bh_Ledd_erg_s','bh_Lconv_erg_s','bh_kappa_rad','bh_kappa_eff', &
      'bh_gas_cs_cm_s','bh_gas_rho_cgs','bh_gas_gamma1','bh_rad_mass_g','bh_initial_total_g', &
      'bh_bondi_supply_g_s','bh_host_tdyn_s','bh_growth_time_s','bh_conv_mass_frac','bh_first_face_div_RB']

contains
   subroutine extras_controls(id,ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      call star_ptr(id,s,ierr)
      if (ierr /= 0) return
      ! Unused hooks (e.g. extra profile columns) have intentional null
      ! implementations. r26 exits when their optional warning is enabled.
      s%job%warn_run_star_extras=.false.
      s%extras_startup => startup
      s%other_before_struct_burn_mix => update_boundary
      s%extras_finish_step => finish_step
      s%how_many_extra_history_columns => history_count
      s%data_for_extra_history_columns => history_values
   end subroutine

   subroutine startup(id,restart,ierr)
      integer, intent(in) :: id
      logical, intent(in) :: restart
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      call star_ptr(id,s,ierr)
      if (ierr /= 0) return
      if (s%x_integer_ctrl(1) == 0) return    ! Ordinary unseeded host.
      if (s%x_integer_ctrl(1)<1 .or. s%x_integer_ctrl(1)>3 .or. s%x_ctrl(1)<=0 .or. &
          s%x_ctrl(2)<0 .or. s%x_ctrl(2)>=1 .or. s%x_ctrl(3)<0 .or. s%x_ctrl(4)<0 .or. s%x_ctrl(4)>1) then
         write(*,*) 'Invalid black hole controls'
         ierr=-1
         return
      end if
      if (restart) then
         if (s%ixtra(1) /= photo_format .or. s%xtra(mb)<=0) then
            write(*,*) 'Missing black hole state in restart photo'
            ierr=-1
            return
         end if
      else
         if (s%M_center /= 0) then
            write(*,*) 'Insertion requires a coreless host; resume a seeded run from its photo'
            ierr=-1
            return
         end if
         s%xtra(1:ncols)=0
         s%xtra(mb)=1000d0*s%x_ctrl(1)             ! kg to g
         s%xtra(initial_mass)=s%mstar+s%xtra(mb)  ! external seed added to host
         s%ixtra(1)=photo_format
      end if
      s%use_other_before_struct_burn_mix=.true.
   end subroutine

   subroutine photon_opacity(s,k,kap,ierr)
      type(star_info), pointer :: s
      integer, intent(in) :: k
      real(dp), intent(out) :: kap
      integer, intent(out) :: ierr
      real(dp) :: elem(10),fl,fh,f2,dr,dt
      integer :: i,z
      elem=0
      do i=1,s%species
         z=chem_isos%Z(s%chem_id(i))
         if (z>=1 .and. z<=10) elem(z)=elem(z)+s%xa(i,k)
      end do
      call kap_get_radiative_opacity(s%kap_handle,s%X(k),s%Z(k),elem(6),elem(7),elem(8),elem(10), &
         log10(s%rho(k)),log10(s%T(k)),fl,fh,f2,kap,dr,dt,ierr)
   end subroutine

   subroutine stop_before_solve(s,code,reason)
      type(star_info), pointer :: s
      integer, intent(in) :: code
      character(len=*), intent(in) :: reason
      ! A normal termination would ask MESA to write this trial as a
      ! finished model even though its structural equations were not solved.
      s%result_reason=forced_stop
      s%termination_code=code
      termination_code_str(code)=reason
      write(*,'(a,i0,a,es16.8)') 'Rejected boundary before solving model ',s%model_number,', trial dt (s) ',s%dt
   end subroutine

   subroutine update_boundary(id,dt,res)
      integer, intent(in) :: id
      real(dp), intent(in) :: dt
      integer, intent(out) :: res
      type(star_info), pointer :: s
      real(dp) :: d(ncols),gas_mass,gm,kappa,eta,eff0,rate,radius_cube,old_bh,new_bh,frac,r_isco
      real(dp) :: absorbed,light_mass,mass_ratio,seed_mass
      integer :: ierr,k
      call star_ptr(id,s,ierr)
      res=terminate
      if (ierr/=0) return
      res=keep_going
      if (s%doing_relax .or. s%x_integer_ctrl(1)==0) return
      ! xtra_old is the last accepted model. Every solver retry enters here
      ! again with its actual (possibly shorter) dt; never integrate twice.
      d=s%xtra_old(1:ncols)
      old_bh=d(mb)
      seed_mass=1000d0*s%x_ctrl(1)
      k=s%nz
      d(cs)=s%csound(k)
      d(rho)=s%rho(k)
      d(g1)=s%gamma1(k)
      d(keff)=s%opacity(k)
      call photon_opacity(s,k,d(krad),ierr)
      if (ierr/=0 .or. .not.(min(d(cs),d(rho),d(g1),d(krad),d(keff),old_bh)>0d0)) then
         res=terminate
         call stop_before_solve(s,t_xtra1,'invalid Bondi boundary thermodynamic state')
         return
      end if
      kappa=d(krad)
      if (s%x_logical_ctrl(2)) kappa=d(keff)
      gm=standard_cgrav*old_bh
      eta=0.1d0
      if (s%x_ctrl(3)>0) eta=s%x_ctrl(3)
      eff0=0.08d0
      if (s%x_ctrl(2)>0) eff0=s%x_ctrl(2)
      if (s%x_logical_ctrl(1)) then
         ! Bardeen coherent prograde thin-disc solution from a=0. Stop at
         ! the conventional Thorne a=0.998 limit (r_ISCO=1.23697 GM/c^2).
         mass_ratio=old_bh/seed_mass
         r_isco=max(1.23697065517518d0,6d0/mass_ratio**2)
         d(spin)=sqrt(r_isco)*(4d0-sqrt(3d0*r_isco-2d0))/3d0
         eff0=1d0-sqrt(1d0-2d0/(3d0*r_isco))
      end if
      d(chi)=3d0*kappa*d(rho)*(2d0*gm/d(cs)**2)*(d(cs)/clight)
      d(le)=4d0*pi*gm*clight/kappa
      d(lc)=16d0*pi*eta*d(rho)*gm**2/(d(cs)*d(g1))
      d(raw)=pi*d(rho)*gm**2/d(cs)**3
      d(eps)=eff0
      d(lum)=d(le)
      if (s%x_integer_ctrl(1)>=2) d(lum)=min(d(le),d(lc))
      if (s%x_integer_ctrl(1)==3) then
         ! Caplan et al. (2024) eq. 12. At large chi choose the supply
         ! branch directly rather than dividing by a vanishing efficiency.
         d(eps)=eff0*exp(-min(d(chi)/(6d0*pi),750d0))
         if (d(eps)*d(raw)*clight**2 <= d(lum)) then
            d(inflow)=d(raw)
            d(lum)=d(eps)*d(inflow)*clight**2
         else
            d(inflow)=d(lum)/(d(eps)*clight**2)
         end if
      else
         d(inflow)=d(lum)/(d(eps)*clight**2)
      end if
      rate=(1d0-d(eps))*d(inflow)
      d(gas_growth_time)=old_bh/rate
      d(tdyn)=sqrt(s%r(1)**3/(standard_cgrav*s%mstar))
      if (d(gas_growth_time)<=d(tdyn) .and. .not.(s%v_flag .or. s%u_flag)) then
         res=terminate
         call stop_before_solve(s,t_xtra2,'BH growth faster than host dynamical time')
         return
      end if
      frac=0.03d0
      if (s%x_ctrl(4)>0) frac=s%x_ctrl(4)
      if (dt>frac*d(gas_growth_time)*(1d0+1d-8)) then
         res=retry
         s%retry_message='BH growth timestep'
         return
      end if
      absorbed=rate*dt
      light_mass=d(lum)*dt/clight**2
      new_bh=old_bh+absorbed
      d(mb)=new_bh
      d(mrad)=d(mrad)+light_mass
      d(rb)=2d0*standard_cgrav*new_bh/d(cs)**2
      d(cav)=(8d0*pi/3d0)*d(rho)*d(rb)**3
      gas_mass=d(initial_mass)-d(mrad)-d(mb)-d(cav)
      res=terminate
      if (gas_mass<=0) then
         call stop_before_solve(s,t_xtra3,'resolved gas exhausted')
         return
      else if (d(rb)>=s%r(1)) then
         call stop_before_solve(s,t_xtra4,'Bondi radius reaches photosphere')
         return
      else if (d(cav)>=d(mb)) then
         call stop_before_solve(s,t_xtra5,'Bondi cavity gas self-gravity')
         return
      end if
      s%M_center=d(mb)+d(cav)
      s%mstar=d(initial_mass)-d(mrad)
      s%star_mass=s%mstar/Msun
      s%xmstar=gas_mass
      s%L_center=d(lum)
      s%R_center=d(rb)
      call star_set_m_and_dm(id,ierr)
      if (ierr/=0) return
      call star_set_dm_bar(id,ierr)
      if (ierr/=0) return
      ! Fixed fractional envelope mass, as in the MESA core relaxation.
      ! This depletes all shells proportionally; it does not advect a
      ! composition gradient into the hole. The moving Bondi surface is
      ! permeable: no material piston or additional P*dV source is imposed.
      ! Preserve each shell's density in the geometrical Newton predictor.
      radius_cube=s%R_center**3
      do k=s%nz,1,-1
         radius_cube=radius_cube+3d0*s%dm(k)/(4d0*pi*s%rho(k))
         s%xh(s%i_lnR,k)=log(radius_cube)/3d0
      end do
      s%xtra(1:ncols)=d
      s%need_to_setvars=.true.
      call star_set_vars(id,dt,ierr)
      if (ierr/=0) then
         res=retry
         s%retry_message='BH boundary structure update'
         return
      end if
      res=keep_going
   end subroutine

   integer function finish_step(id)
      integer, intent(in) :: id
      integer :: ierr
      real(dp) :: frac
      type(star_info), pointer :: s
      finish_step=keep_going
      call star_ptr(id,s,ierr)
      if (ierr/=0) return
      if (s%x_integer_ctrl(1)==0 .or. s%xtra(gas_growth_time)<=0) return
      frac=0.03d0
      if (s%x_ctrl(4)>0) frac=s%x_ctrl(4)
      s%dt_next=min(s%dt_next,frac*s%xtra(gas_growth_time))
   end function

   integer function history_count(id)
      integer, intent(in) :: id
      history_count=ncols
   end function

   subroutine history_values(id,n,names,vals,ierr)
      integer, intent(in) :: id,n
      character(len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      call star_ptr(id,s,ierr)
      if (ierr/=0) return
      names=titles
      vals=0
      if (s%x_integer_ctrl(1)==0) return
      vals=s%xtra(1:ncols)
      vals(conv)=sum(s%dq(1:s%nz),mask=s%mixing_type(1:s%nz)==convective_mixing)
      if (s%R_center>0) vals(radial_resolution)=s%r(s%nz)/s%R_center
   end subroutine
end module run_star_extras

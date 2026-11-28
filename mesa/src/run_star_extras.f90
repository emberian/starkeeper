! ***********************************************************************
!
!   starkeeper: stellar evolution with an engineer in the loop (MESA r26.04.1)
!
!   Implements boundary conditions, implicit source terms, rotational
!   spin-up + equatorial mass shedding, and closed-loop Gyr husbandry
!   controllers documented in INTERVENTIONS.md.
!
!   &controls parameter map:
!     x_integer_ctrl(1) : mode_heat
!       0 = off
!       1 = fixed external power L_ext = x_ctrl(1) * Lsun, Beer-Lambert depth Sigma_dep = x_ctrl(2) [g cm^-2]
!       2 = fixed external flux  F_ext = x_ctrl(1) * Fsun, Beer-Lambert depth Sigma_dep = x_ctrl(2) [g cm^-2]
!       3 = passive cold-mirror shell feedback fraction f = x_ctrl(1) in [0, 0.98), implicit AD Jacobian
!       4 = outer surface PT boundary condition:
!             if x_ctrl(3) >= 0 : Guillot grey-irradiated atmosphere at tau=2/3, F_ext = x_ctrl(1)*Fsun, gamma = x_ctrl(3)
!             if x_ctrl(3) <  0 : anisotropic polar-sail blocking (Ritter, Zhang & Kolb 2000), s_eff = x_ctrl(1)
!
!     x_integer_ctrl(2) : mode_lift
!       0 = off
!       1 = power-budgeted constant starlifting: |Mdot_cmd| = x_ctrl(4) [Msun/yr],
!           harvested luminosity fraction alpha_harv = x_ctrl(5), efficiency eta_lift = x_ctrl(6),
!           parasitic downward heat-leak fraction f_back = x_ctrl(7)
!       2 = closed-loop isoluminosity controller (holds L_bol_obs = L_ref from t_start)
!       3 = closed-loop isoirradiance controller (holds L_bol_obs * M_*^2 = L_ref * M_ref^2 from t_start)
!
!     x_integer_ctrl(3) : mode_spin
!       0 = off
!       1 = implicit magnetic-stator spin-up torque + equatorial angular-momentum shedding:
!           power fraction alpha_torq = x_ctrl(8), target omega/omega_crit = x_ctrl(9),
!           coupled envelope mass fraction dq_mag = x_ctrl(12), equatorial j-factor f_eq = x_ctrl(13)
!
!     x_logical_ctrl(1) : couple_centrifugal_lifting
!       if .true. when mode_spin == 1, lifts mass using harvested power against the
!       centrifugally reduced equatorial orbital barrier GM/(2 R_eq) * (1 - omega^2).
!
!     Timing & controller tuning:
!       x_ctrl(10) = t_start [yr]     (intervention turn-on age)
!       x_ctrl(11) = tau_ramp [yr]    (smooth exponential turn-on timescale; 0 => step)
!       x_ctrl(14) = tau_ctrl [yr]    (controller proportional crossover timescale; default 1d8 yr)
!       x_ctrl(15) = f_dm_limit       (max fractional stellar mass stripped per timestep; default 5d-4)
!
! ***********************************************************************

module run_star_extras

   use star_lib
   use star_def
   use const_def
   use math_lib
   use chem_def, only: ih1, ihe4, ili7
   use auto_diff

   implicit none

   ! Solar reference flux F_sun = Lsun / (4 * pi * Rsun^2) [erg cm^-2 s^-1]
   real(dp), parameter :: Fsun_ref = Lsun / (4d0 * pi * Rsun * Rsun)
   real(dp), parameter :: delta_nu_sun_uHz = 135.1d0

   ! Indices in s% xtra(:) (automatically persisted across MESA photo restarts)
   integer, parameter :: ix_initialized = 1
   integer, parameter :: ix_L_ref       = 2
   integer, parameter :: ix_M_ref       = 3
   integer, parameter :: ix_R_ref       = 4
   integer, parameter :: ix_Teff_ref    = 5
   integer, parameter :: ix_int_err     = 6
   integer, parameter :: ix_mdot_cmd    = 7
   integer, parameter :: ix_prev_age    = 8
   integer, parameter :: ix_L_ext       = 9
   integer, parameter :: ix_L_bol_obs   = 10
   integer, parameter :: ix_P_lift      = 11
   integer, parameter :: ix_P_torq      = 12
   integer, parameter :: ix_ctrl_err    = 13

contains

   subroutine extras_controls(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      s% extras_startup => extras_startup
      s% extras_start_step => extras_start_step
      s% extras_check_model => extras_check_model
      s% extras_finish_step => extras_finish_step
      s% extras_after_evolve => extras_after_evolve
      s% how_many_extra_history_columns => how_many_extra_history_columns
      s% data_for_extra_history_columns => data_for_extra_history_columns
      s% how_many_extra_profile_columns => how_many_extra_profile_columns
      s% data_for_extra_profile_columns => data_for_extra_profile_columns
      s% how_many_extra_history_header_items => how_many_extra_history_header_items
      s% data_for_extra_history_header_items => data_for_extra_history_header_items
      s% how_many_extra_profile_header_items => how_many_extra_profile_header_items
      s% data_for_extra_profile_header_items => data_for_extra_profile_header_items

      ! Register stellar-engineering physics hooks
      s% other_energy_implicit => starkeeper_energy_implicit
      s% other_surface_PT => starkeeper_surface_PT
      s% other_adjust_mdot => starkeeper_adjust_mdot
      s% other_torque_implicit => starkeeper_torque_implicit
      s% other_j_for_adjust_J_lost => starkeeper_j_for_mass_loss

      if (s% x_integer_ctrl(1) == 1 .or. s% x_integer_ctrl(1) == 2 .or. &
          s% x_integer_ctrl(1) == 3 .or. &
          (s% x_integer_ctrl(2) > 0 .and. s% x_ctrl(7) > 0d0)) then
         s% use_other_energy_implicit = .true.
      end if

      if (s% x_integer_ctrl(1) == 4) then
         s% use_other_surface_PT = .true.
      end if

      if (s% x_integer_ctrl(2) > 0 .or. s% x_logical_ctrl(1)) then
         s% use_other_adjust_mdot = .true.
      end if

      if (s% x_integer_ctrl(3) == 1) then
         s% use_other_torque_implicit = .true.
         if (s% x_ctrl(13) > 0d0) then
            s% use_other_j_for_adjust_J_lost = .true.
         end if
      end if
   end subroutine extras_controls


   real(dp) function ramp_factor(s)
      type(star_info), pointer :: s
      real(dp) :: t_start, tau_ramp, dt_on
      t_start = s% x_ctrl(10)
      tau_ramp = s% x_ctrl(11)
      if (s% star_age < t_start) then
         ramp_factor = 0d0
      else if (tau_ramp <= 0d0) then
         ramp_factor = 1d0
      else
         dt_on = s% star_age - t_start
         if (dt_on > 30d0 * tau_ramp) then
            ramp_factor = 1d0
         else
            ramp_factor = 1d0 - exp(-dt_on / tau_ramp)
         end if
      end if
   end function ramp_factor


   ! Exponential integral E_2(x) = int_1^infty t^-2 exp(-x*t) dt for x >= 0
   pure real(dp) function eval_E2_real(x) result(e2)
      real(dp), intent(in) :: x
      real(dp), parameter :: euler_gamma = 0.57721566490153286060d0
      real(dp) :: e1, term, xk, b, c, d, h, del
      integer :: n
      if (x <= 0d0) then
         e2 = 1d0
         return
      else if (x > 60d0) then
         e2 = 0d0
         return
      else if (x <= 1d0) then
         e1 = -euler_gamma - log(x)
         term = 1d0
         do n = 1, 35
            term = -term * x / dble(n)
            e1 = e1 - term / dble(n)
            if (abs(term) < 1d-16) exit
         end do
         e2 = exp(-x) - x * e1
      else
         ! Lentz continued fraction for E_1(x), then E_2(x) = exp(-x) - x*E_1(x)
         b = x + 1d0
         c = 1d30
         d = 1d0 / b
         h = d
         do n = 1, 60
            xk = -dble(n * n)
            b = b + 2d0
            d = 1d0 / (xk * d + b)
            c = b + xk / c
            del = c * d
            h = h * del
            if (abs(del - 1d0) < 1d-15) exit
         end do
         e1 = exp(-x) * h
         e2 = exp(-x) - x * e1
      end if
   end function eval_E2_real


   ! Guillot & Havel (2011) / Guillot (2010) irradiation factor C(gamma) at tau = 2/3
   pure real(dp) function guillot_C_tau_2_3(gamma_in) result(c_fac)
      real(dp), intent(in) :: gamma_in
      real(dp), parameter :: tau0 = 2d0 / 3d0
      real(dp) :: gam, x, e2, f1, f2
      gam = max(1d-6, gamma_in)
      x = gam * tau0
      if (x < 1d-4) then
         ! Taylor expansion of f1 = 2*(1 + (x/2 - 1)*exp(-x))*tau/(3*x) as x -> 0:
         ! 1 + (x/2 - 1)*(1 - x + x^2/2) = x/2 + 0*x^2 => f1 -> tau/3, f2 -> 0
         f1 = tau0 / 3d0
         f2 = 0d0
      else
         e2 = eval_E2_real(x)
         f1 = 2d0 * (1d0 + (0.5d0 * x - 1d0) * exp(-x)) * tau0 / (3d0 * x)
         f2 = 2d0 * x * (1d0 - 0.5d0 * tau0 * tau0) * e2 / (3d0 * tau0)
      end if
      c_fac = 0.75d0 * (f1 + f2 + 2d0 / 3d0)
   end function guillot_C_tau_2_3


   ! -----------------------------------------------------------------------
   ! Hook 1: Implicit Volumetric / Sub-Photospheric Energy Injection
   ! -----------------------------------------------------------------------
   subroutine starkeeper_energy_implicit(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: mode_heat, mode_lift, k, nz
      real(dp) :: rfac, sigma_dep, ymax, norm_inv
      real(dp) :: L_fixed, F_ext, f_mirror, f_back, P_lift_cur
      real(dp) :: m_above_top, m_above_bot, area_k, y_top, y_bot
      real(dp) :: e_top, e_bot, w_k, L_cell, eps_val, d_eps_dlnR
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      nz = s% nz
      do k = 1, nz
         s% extra_heat(k) = 0d0
      end do

      rfac = ramp_factor(s)
      if (rfac <= 0d0) then
         s% xtra(ix_L_ext) = 0d0
         return
      end if

      mode_heat = s% x_integer_ctrl(1)
      mode_lift = s% x_integer_ctrl(2)
      sigma_dep = max(1d-3, s% x_ctrl(2))
      ymax = 25d0 * sigma_dep
      norm_inv = 1d0 / (1d0 - exp(-25d0))

      f_back = max(0d0, s% x_ctrl(7))
      P_lift_cur = max(0d0, s% xtra(ix_P_lift))

      if (mode_heat == 3) then
         ! Passive mirrored shell feedback: L_ext = (f / (1 - f)) * L(2) into k = 1
         f_mirror = min(0.98d0, max(0d0, rfac * s% x_ctrl(1)))
         if (f_mirror > 0d0 .and. nz >= 2) then
            eps_val = (f_mirror / (1d0 - f_mirror)) * s% L(2) / s% dm(1)
            s% extra_heat(1)%val = eps_val
            s% extra_heat(1)%d1Array(i_L_p1) = (f_mirror / (1d0 - f_mirror)) / s% dm(1)
            s% xtra(ix_L_ext) = (f_mirror / (1d0 - f_mirror)) * s% L(2)
         else
            s% xtra(ix_L_ext) = 0d0
         end if
         return
      end if

      ! Modes 1 & 2 (+ parasitic back-heating from starlifting if f_back > 0)
      L_fixed = 0d0
      F_ext = 0d0
      if (mode_heat == 1) then
         L_fixed = rfac * s% x_ctrl(1) * Lsun
      else if (mode_heat == 2) then
         F_ext = rfac * s% x_ctrl(1) * Fsun_ref
      end if
      if (mode_lift > 0 .and. f_back > 0d0) then
         L_fixed = L_fixed + f_back * P_lift_cur
      end if

      if (L_fixed <= 0d0 .and. F_ext <= 0d0) then
         s% xtra(ix_L_ext) = 0d0
         return
      end if

      m_above_top = 0d0
      do k = 1, nz
         m_above_bot = m_above_top + s% dm(k)
         area_k = 4d0 * pi * s% r(k) * s% r(k)
         y_top = m_above_top / area_k
         if (y_top >= ymax) exit
         y_bot = min(ymax, m_above_bot / area_k)

         e_top = exp(-y_top / sigma_dep)
         e_bot = exp(-y_bot / sigma_dep)
         w_k = (e_top - e_bot) * norm_inv

         if (F_ext > 0d0) then
            L_cell = area_k * F_ext + L_fixed
            eps_val = (L_cell * w_k) / s% dm(k)
            ! Exact on-stencil Jacobian wrt ln(r_k):
            ! d(area_k * F_ext)/dlnR = 2 * area_k * F_ext
            ! dw_k/dlnR = (2 / sigma_dep) * (y_top*e_top - y_bot*e_bot) * norm_inv
            d_eps_dlnR = (2d0 * area_k * F_ext * w_k + &
               L_cell * (2d0 / sigma_dep) * (y_top * e_top - y_bot * e_bot) * norm_inv) / s% dm(k)
            s% extra_heat(k)%val = eps_val
            s% extra_heat(k)%d1Array(i_lnR_00) = d_eps_dlnR
         else
            eps_val = (L_fixed * w_k) / s% dm(k)
            d_eps_dlnR = (L_fixed * (2d0 / sigma_dep) * &
               (y_top * e_top - y_bot * e_bot) * norm_inv) / s% dm(k)
            s% extra_heat(k)%val = eps_val
            s% extra_heat(k)%d1Array(i_lnR_00) = d_eps_dlnR
         end if

         m_above_top = m_above_bot
      end do

      s% xtra(ix_L_ext) = 4d0 * pi * s% r(1) * s% r(1) * F_ext + L_fixed
   end subroutine starkeeper_energy_implicit


   ! -----------------------------------------------------------------------
   ! Hook 2: Outer Surface (P_surf, T_surf) Boundary Condition
   ! -----------------------------------------------------------------------
   subroutine starkeeper_surface_PT(id, skip_partials, &
         lnT_surf, dlnT_dL, dlnT_dlnR, dlnT_dlnM, dlnT_dlnkap, &
         lnP_surf, dlnP_dL, dlnP_dlnR, dlnP_dlnM, dlnP_dlnkap, ierr)
      integer, intent(in) :: id
      logical, intent(in) :: skip_partials
      real(dp), intent(out) :: &
         lnT_surf, dlnT_dL, dlnT_dlnR, dlnT_dlnM, dlnT_dlnkap, &
         lnP_surf, dlnP_dL, dlnP_dlnR, dlnP_dlnM, dlnP_dlnkap
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      real(dp) :: rfac, T_unirr4, F_ext, Teq4, c_gam, T_new4, frac_int, s_eff, gam

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      ! Baseline Eddington/T_tau P_surf and T_surf from MESA's atmosphere module
      call star_get_surf_PT(id, skip_partials, .true., .true., &
         lnT_surf, dlnT_dL, dlnT_dlnR, dlnT_dlnM, dlnT_dlnkap, &
         lnP_surf, dlnP_dL, dlnP_dlnR, dlnP_dlnM, dlnP_dlnkap, ierr)
      if (ierr /= 0) return

      rfac = ramp_factor(s)
      if (rfac <= 0d0) return

      if (s% x_ctrl(3) < 0d0) then
         ! Anisotropic polar-sail blocking (Ritter, Zhang & Kolb 2000 Eq. 9):
         ! L_1 = 4 * pi * R_1^2 * (1 - s_eff) * sigma * T_surf^4
         s_eff = min(0.98d0, max(0d0, rfac * s% x_ctrl(1)))
         lnT_surf = lnT_surf - 0.25d0 * log(1d0 - s_eff)
         ! Partials wrt L, lnR, lnM, lnkap remain identical to baseline T_tau!
      else
         ! Guillot grey-irradiated atmosphere anchored at photospheric tau = 2/3
         F_ext = max(0d0, rfac * s% x_ctrl(1) * Fsun_ref)
         if (F_ext <= 0d0) return
         gam = s% x_ctrl(3)
         if (gam <= 0d0) gam = 1d0
         c_gam = guillot_C_tau_2_3(gam)
         Teq4 = F_ext / boltz_sigma
         T_unirr4 = exp(4d0 * lnT_surf)
         T_new4 = T_unirr4 + c_gam * Teq4
         frac_int = T_unirr4 / T_new4

         lnT_surf = 0.25d0 * log(T_new4)
         if (.not. skip_partials) then
            dlnT_dL = frac_int * dlnT_dL
            dlnT_dlnR = frac_int * dlnT_dlnR
            dlnT_dlnM = frac_int * dlnT_dlnM
            dlnT_dlnkap = frac_int * dlnT_dlnkap
         end if
      end if
   end subroutine starkeeper_surface_PT


   ! -----------------------------------------------------------------------
   ! Helper: Bolometric luminosity leaving top of atmosphere (erg s^-1)
   ! -----------------------------------------------------------------------
   real(dp) function eval_L_bol_obs(s) result(L_bol)
      type(star_info), pointer :: s
      real(dp) :: rfac, F_ext
      L_bol = s% L(1)
      rfac = ramp_factor(s)
      if (rfac > 0d0 .and. s% x_integer_ctrl(1) == 4 .and. s% x_ctrl(3) >= 0d0) then
         ! Under other_surface_PT irradiation, L(1) is net interior flux;
         ! absorbed external flux 4*pi*R^2*F_ext is re-emitted outward as well.
         F_ext = max(0d0, rfac * s% x_ctrl(1) * Fsun_ref)
         L_bol = L_bol + 4d0 * pi * s% r(1) * s% r(1) * F_ext
      end if
   end function eval_L_bol_obs


   ! -----------------------------------------------------------------------
   ! Hook 3: Power-Budgeted Starlifting & Husbandry Mass Adjustment
   ! -----------------------------------------------------------------------
   subroutine starkeeper_adjust_mdot(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: mode_lift
      real(dp) :: rfac, alpha_harv, eta_lift, L_bol, R_launch, omega_frac
      real(dp) :: dphi_eff, P_avail, mdot_max_cgs, mdot_cmd_msun_yr, mdot_cgs

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      rfac = ramp_factor(s)
      if (rfac <= 0d0) then
         s% xtra(ix_P_lift) = 0d0
         return
      end if

      mode_lift = s% x_integer_ctrl(2)
      alpha_harv = max(0d0, min(1d0, s% x_ctrl(5)))
      if (alpha_harv <= 0d0) alpha_harv = 1d0
      eta_lift = max(1d-6, min(1d0, s% x_ctrl(6)))
      if (s% x_ctrl(6) <= 0d0) eta_lift = 1d0

      L_bol = max(0d0, eval_L_bol_obs(s))

      if (s% rotation_flag .and. s% r_equatorial(1) > 0d0) then
         R_launch = s% r_equatorial(1)
         omega_frac = min(0.99d0, max(0d0, s% w_div_w_crit_avg_surf))
      else
         R_launch = s% r(1)
         omega_frac = 0d0
      end if

      if (s% x_logical_ctrl(1) .and. s% rotation_flag) then
         ! Centrifugally assisted launch to low circular equatorial orbit
         dphi_eff = 0.5d0 * s% cgrav(1) * s% m(1) / R_launch * max(0.02d0, 1d0 - omega_frac * omega_frac)
      else
         ! Full gravitational escape from stellar surface to infinity
         dphi_eff = s% cgrav(1) * s% m(1) / R_launch
      end if

      P_avail = rfac * alpha_harv * L_bol
      mdot_max_cgs = (eta_lift * P_avail) / max(1d0, dphi_eff)

      if (mode_lift == 1) then
         mdot_cmd_msun_yr = rfac * max(0d0, s% x_ctrl(4))
         mdot_cgs = min(mdot_cmd_cgs(mdot_cmd_msun_yr), mdot_max_cgs)
      else if (mode_lift == 2 .or. mode_lift == 3) then
         mdot_cmd_msun_yr = max(0d0, s% xtra(ix_mdot_cmd))
         mdot_cgs = min(mdot_cmd_cgs(mdot_cmd_msun_yr), mdot_max_cgs)
      else if (s% x_logical_ctrl(1)) then
         mdot_cgs = mdot_max_cgs
      else
         mdot_cgs = 0d0
      end if

      ! Stop lifting if star approaches brown-dwarf hydrogen burning limit (0.078 Msun)
      ! in husbandry modes where dimming can no longer be offset
      if ((mode_lift == 2 .or. mode_lift == 3) .and. s% star_mass <= 0.078d0) then
         mdot_cgs = 0d0
      end if

      if (mdot_cgs > 0d0) then
         s% mstar_dot = -mdot_cgs
         s% xtra(ix_P_lift) = (mdot_cgs * dphi_eff) / eta_lift
      else
         s% xtra(ix_P_lift) = 0d0
      end if

   contains

      pure real(dp) function mdot_cmd_cgs(msun_per_yr)
         real(dp), intent(in) :: msun_per_yr
         mdot_cmd_cgs = msun_per_yr * Msun / secyer
      end function mdot_cmd_cgs

   end subroutine starkeeper_adjust_mdot


   ! -----------------------------------------------------------------------
   ! Hook 4: Implicit Magnetic-Stator Torque (Spin-Up Toward Break-Up)
   ! -----------------------------------------------------------------------
   subroutine starkeeper_torque_implicit(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: k, nz
      real(dp) :: rfac, alpha_torq, omega_target_frac, dq_mag, omega_crit, omega_cap
      real(dp) :: L_bol, P_torq_budget, omega_ref, Jdot_max, dm_mag, xq, fac, jdot_base, P_used

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      nz = s% nz
      s% extra_jdot(1:nz) = 0d0
      s% extra_omegadot(1:nz) = 0d0
      s% d_extra_jdot_domega_m1(1:nz) = 0d0
      s% d_extra_jdot_domega_00(1:nz) = 0d0
      s% d_extra_jdot_domega_p1(1:nz) = 0d0
      s% d_extra_omegadot_domega_m1(1:nz) = 0d0
      s% d_extra_omegadot_domega_00(1:nz) = 0d0
      s% d_extra_omegadot_domega_p1(1:nz) = 0d0

      if (.not. s% rotation_flag .or. s% x_integer_ctrl(3) /= 1) then
         s% xtra(ix_P_torq) = 0d0
         return
      end if

      rfac = ramp_factor(s)
      if (rfac <= 0d0) then
         s% xtra(ix_P_torq) = 0d0
         return
      end if

      alpha_torq = max(0d0, s% x_ctrl(8))
      omega_target_frac = min(0.95d0, max(0.01d0, s% x_ctrl(9)))
      dq_mag = s% x_ctrl(12)
      if (dq_mag <= 0d0) dq_mag = 1d-3

      omega_crit = max(1d-12, s% omega_crit_avg_surf)
      omega_cap = omega_target_frac * omega_crit

      L_bol = max(Lsun * 1d-4, eval_L_bol_obs(s))
      P_torq_budget = rfac * alpha_torq * L_bol
      ! Stator induction coupling: cap low-omega torque at pattern speed >= 0.05 * omega_cap
      omega_ref = max(0.05d0 * omega_cap, abs(s% omega(1)))
      Jdot_max = P_torq_budget / omega_ref

      dm_mag = 0d0
      do k = 1, nz
         xq = 1d0 - s% q(k)
         if (xq > dq_mag) exit
         dm_mag = dm_mag + s% dm(k)
      end do
      if (dm_mag <= 0d0) dm_mag = s% dm(1)

      P_used = 0d0
      do k = 1, nz
         xq = 1d0 - s% q(k)
         if (xq > dq_mag .and. k > 1) exit
         if (s% omega(k) < omega_cap) then
            jdot_base = Jdot_max / dm_mag
            fac = 1d0 - s% omega(k) / omega_cap
            s% extra_jdot(k) = jdot_base * fac
            s% d_extra_jdot_domega_00(k) = -jdot_base / omega_cap
            P_used = P_used + s% dm(k) * s% extra_jdot(k) * max(omega_ref, s% omega(k))
         end if
      end do
      s% xtra(ix_P_torq) = P_used
   end subroutine starkeeper_torque_implicit


   ! -----------------------------------------------------------------------
   ! Hook 5: Equatorial Rim Angular-Momentum Shedding
   ! -----------------------------------------------------------------------
   subroutine starkeeper_j_for_mass_loss(id, starting_j_rot_surf, j_for_mass_loss, ierr)
      integer, intent(in) :: id
      real(dp), intent(in) :: starting_j_rot_surf
      real(dp), intent(out) :: j_for_mass_loss
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      real(dp) :: f_eq, R_eq

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      f_eq = s% x_ctrl(13)
      if (f_eq <= 0d0) then
         j_for_mass_loss = starting_j_rot_surf
      else
         R_eq = s% r_equatorial(1)
         if (R_eq <= 0d0) R_eq = s% r(1)
         j_for_mass_loss = f_eq * R_eq * R_eq * s% omega(1)
      end if
   end subroutine starkeeper_j_for_mass_loss


   subroutine extras_startup(id, restart, ierr)
      integer, intent(in) :: id
      logical, intent(in) :: restart
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      if (.not. restart) then
         s% xtra(1:16) = 0d0
      end if
   end subroutine extras_startup


   integer function extras_start_step(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_start_step = 0
   end function extras_start_step


   integer function extras_check_model(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      real(dp) :: f_dm_lim, mdot_abs, dt_max_sec
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_check_model = keep_going

      ! Enforce adjust_mass Courant cap: |Mdot| * dt <= f_dm_lim * M_*
      f_dm_lim = s% x_ctrl(15)
      if (f_dm_lim <= 0d0) f_dm_lim = 5d-4
      mdot_abs = abs(s% mstar_dot)
      if (mdot_abs > 1d-99) then
         dt_max_sec = f_dm_lim * s% xmstar / mdot_abs
         if (s% dt_next > dt_max_sec) then
            s% dt_next = dt_max_sec
         end if
      end if
   end function extras_check_model


   integer function extras_finish_step(id)
      integer, intent(in) :: id
      integer :: ierr, mode_lift
      type(star_info), pointer :: s
      real(dp) :: L_bol, L_nuc, n_M, err_now, dt_yr, tau_ctrl
      real(dp) :: alpha_L, tau_ms_est, mdot_ff, kp, ki, int_max
      real(dp) :: cmd_raw, cmd_prev, max_slew

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_finish_step = keep_going

      L_bol = eval_L_bol_obs(s)
      s% xtra(ix_L_bol_obs) = L_bol

      mode_lift = s% x_integer_ctrl(2)
      if (s% star_age < s% x_ctrl(10)) return

      ! Capture reference setpoint on first step at or after t_start
      if (s% xtra(ix_initialized) < 0.5d0) then
         s% xtra(ix_initialized) = 1d0
         s% xtra(ix_L_ref) = max(1d0, L_bol)
         s% xtra(ix_M_ref) = s% xmstar
         s% xtra(ix_R_ref) = s% r(1)
         s% xtra(ix_Teff_ref) = (max(1d0, L_bol) / (4d0 * pi * s% r(1) * s% r(1) * boltz_sigma))**0.25d0
         s% xtra(ix_int_err) = 0d0
         s% xtra(ix_prev_age) = s% star_age
      end if

      if (mode_lift == 2 .or. mode_lift == 3) then
         if (mode_lift == 2) then
            n_M = 0d0   ! Isoluminosity: L_bol = L_ref
         else
            n_M = 2d0   ! Isoirradiance: L_bol * M^2 = L_ref * M_ref^2
         end if

         ! Use core nuclear luminosity blended with bolometric output when close to equilibrium,
         ! avoiding Kelvin-Helmholtz eps_grav phase-lag oscillation while holding exact setpoint.
         L_nuc = dot_product(s% dm(1:s% nz), s% eps_nuc(1:s% nz))
         if (L_nuc <= 0d0) L_nuc = L_bol
         err_now = 0.5d0 * log(max(1d-30, L_bol / s% xtra(ix_L_ref))) + &
                   0.5d0 * log(max(1d-30, L_nuc / s% xtra(ix_L_ref))) + &
                   n_M * log(max(1d-30, s% xmstar / s% xtra(ix_M_ref)))
         s% xtra(ix_ctrl_err) = err_now

         dt_yr = max(0d0, s% star_age - s% xtra(ix_prev_age))
         s% xtra(ix_prev_age) = s% star_age

         tau_ctrl = s% x_ctrl(14)
         if (tau_ctrl <= 0d0) tau_ctrl = 1d8

         alpha_L = 4.5d0
         tau_ms_est = 1d10 * (s% star_mass)**(-3.5d0)
         mdot_ff = s% star_mass / ((alpha_L + n_M) * max(1d7, tau_ms_est))

         kp = s% star_mass / ((alpha_L + n_M) * tau_ctrl)
         ki = kp / (4d0 * tau_ctrl)
         int_max = 0.5d0 * tau_ctrl

         if (dt_yr > 0d0) then
            s% xtra(ix_int_err) = max(-int_max, min(int_max, s% xtra(ix_int_err) + err_now * dt_yr))
         end if

         cmd_raw = max(0d0, mdot_ff + kp * err_now + ki * s% xtra(ix_int_err))
         cmd_prev = max(0d0, s% xtra(ix_mdot_cmd))
         if (cmd_prev > 0d0) then
            max_slew = 0.35d0 * cmd_prev + 5d-12
            cmd_raw = max(cmd_prev - max_slew, min(cmd_prev + max_slew, cmd_raw))
         end if
         s% xtra(ix_mdot_cmd) = cmd_raw
      end if

      ! Terminate husbandry track cleanly at core H exhaustion or hydrogen-burning limit
      if ((mode_lift == 2 .or. mode_lift == 3) .and. s% star_mass <= 0.078d0 .and. err_now < -0.05d0) then
         write(*, *) 'starkeeper: reached hydrogen-burning limit; terminating husbandry run'
         extras_finish_step = terminate
         s% termination_code = t_xtra1
         termination_code_str(t_xtra1) = 'reached hydrogen-burning limit during husbandry'
      end if
   end function extras_finish_step


   subroutine extras_after_evolve(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
   end subroutine extras_after_evolve


   integer function how_many_extra_history_columns(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      how_many_extra_history_columns = 18
   end function how_many_extra_history_columns


   subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character(len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: k, k_bcz, j_li7, j_he4
      real(dp) :: L_bol, L_ext_val, F_ext_ratio, Teff_obs, alpha_occ, t_trans
      real(dp) :: m_cz, T_bcz, dnu_scale, r_eq, r_pol

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      L_bol = eval_L_bol_obs(s)
      if (s% x_integer_ctrl(1) == 4 .and. s% x_ctrl(3) >= 0d0) then
         L_ext_val = max(0d0, L_bol - s% L(1))
      else
         L_ext_val = max(0d0, s% xtra(ix_L_ext))
      end if
      F_ext_ratio = (L_ext_val / (4d0 * pi * s% r(1) * s% r(1))) / Fsun_ref
      Teff_obs = (max(1d0, L_bol) / (4d0 * pi * s% r(1) * s% r(1) * boltz_sigma))**0.25d0

      ! Distant-observer occultation & waste-heat accounting
      alpha_occ = 0d0
      if (s% x_integer_ctrl(1) == 3) then
         alpha_occ = min(0.98d0, max(0d0, ramp_factor(s) * s% x_ctrl(1)))
      else if (s% x_integer_ctrl(1) == 4 .and. s% x_ctrl(3) < 0d0) then
         alpha_occ = min(0.98d0, max(0d0, ramp_factor(s) * s% x_ctrl(1)))
      end if
      if (s% x_integer_ctrl(2) > 0) then
         alpha_occ = max(alpha_occ, min(0.99d0, max(0d0, ramp_factor(s) * s% x_ctrl(5))))
      end if
      if (s% x_integer_ctrl(3) == 1) then
         alpha_occ = min(0.99d0, alpha_occ + max(0d0, ramp_factor(s) * s% x_ctrl(8)))
      end if
      t_trans = max(0d0, 1d0 - alpha_occ)

      ! Outer convective envelope mass and base temperature
      m_cz = 0d0
      T_bcz = s% T(1)
      k_bcz = 1
      do k = 1, s% nz
         if (s% mixing_type(k) == convective_mixing) then
            m_cz = m_cz + s% dm(k)
            k_bcz = k
         else if (m_cz > 0d0 .and. s% q(k) < 0.9999d0) then
            exit
         end if
      end do
      T_bcz = s% T(k_bcz)

      if (s% rotation_flag .and. s% r_polar(1) > 0d0) then
         r_eq = s% r_equatorial(1)
         r_pol = s% r_polar(1)
      else
         r_eq = s% r(1)
         r_pol = s% r(1)
      end if

      dnu_scale = delta_nu_sun_uHz * sqrt(s% star_mass) * ((s% r(1) / Rsun)**(-1.5d0))

      j_li7 = s% net_iso(ili7)
      j_he4 = s% net_iso(ihe4)

      names(1)  = 'L_ext_Lsun'
      vals(1)   = L_ext_val / Lsun

      names(2)  = 'F_ext_Fsun'
      vals(2)   = F_ext_ratio

      names(3)  = 'L_bol_obs_Lsun'
      vals(3)   = L_bol / Lsun

      names(4)  = 'Teff_bol_obs'
      vals(4)   = Teff_obs

      names(5)  = 'L_escaped_Lsun'
      vals(5)   = (t_trans * L_bol) / Lsun

      names(6)  = 'L_waste_IR_Lsun'
      vals(6)   = max(0d0, alpha_occ * L_bol - s% xtra(ix_P_lift) - s% xtra(ix_P_torq)) / Lsun

      names(7)  = 'mdot_lift_Msun_yr'
      vals(7)   = max(0d0, -s% mstar_dot / (Msun / secyer))

      names(8)  = 'P_lift_Lsun'
      vals(8)   = max(0d0, s% xtra(ix_P_lift)) / Lsun

      names(9)  = 'P_torque_Lsun'
      vals(9)   = max(0d0, s% xtra(ix_P_torq)) / Lsun

      names(10) = 'omega_div_omega_crit'
      if (s% rotation_flag) then
         vals(10) = s% w_div_w_crit_avg_surf
      else
         vals(10) = 0d0
      end if

      names(11) = 'R_eq_div_R_pol'
      vals(11)  = r_eq / max(1d0, r_pol)

      names(12) = 'm_conv_env_Msun'
      vals(12)  = m_cz / Msun

      names(13) = 'T_bcz_K'
      vals(13)  = T_bcz

      names(14) = 'irradiance_invariant'
      vals(14)  = (L_bol / Lsun) * (s% star_mass * s% star_mass)

      names(15) = 'ctrl_error'
      vals(15)  = s% xtra(ix_ctrl_err)

      names(16) = 'astero_dnu_scaling_ratio'
      if (dnu_scale > 0d0 .and. s% delta_nu > 0d0) then
         vals(16) = s% delta_nu / dnu_scale
      else
         vals(16) = 1d0
      end if

      names(17) = 'surf_li7'
      if (j_li7 > 0) then
         vals(17) = s% xa(j_li7, 1)
      else
         vals(17) = 0d0
      end if

      names(18) = 'surf_he4'
      if (j_he4 > 0) then
         vals(18) = s% xa(j_he4, 1)
      else
         vals(18) = 0d0
      end if
   end subroutine data_for_extra_history_columns


   integer function how_many_extra_profile_columns(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      how_many_extra_profile_columns = 1
   end function how_many_extra_profile_columns


   subroutine data_for_extra_profile_columns(id, n, nz, names, vals, ierr)
      integer, intent(in) :: id, n, nz
      character(len=maxlen_profile_column_name) :: names(n)
      real(dp) :: vals(nz, n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: k
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      names(1) = 'column_depth_g_cm2'
      do k = 1, nz
         vals(k, 1) = max(0d0, s% xmstar - s% m(k)) / (4d0 * pi * s% r(k) * s% r(k))
      end do
   end subroutine data_for_extra_profile_columns


   integer function how_many_extra_history_header_items(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      how_many_extra_history_header_items = 0
   end function how_many_extra_history_header_items


   subroutine data_for_extra_history_header_items(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character(len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      type(star_info), pointer :: s
      integer, intent(out) :: ierr
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
   end subroutine data_for_extra_history_header_items


   integer function how_many_extra_profile_header_items(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      how_many_extra_profile_header_items = 0
   end function how_many_extra_profile_header_items


   subroutine data_for_extra_profile_header_items(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character(len=maxlen_profile_column_name) :: names(n)
      real(dp) :: vals(n)
      type(star_info), pointer :: s
      integer, intent(out) :: ierr
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
   end subroutine data_for_extra_profile_header_items

end module run_star_extras

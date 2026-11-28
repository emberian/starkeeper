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
!       3 = passive cold-mirror shell feedback fraction f = x_ctrl(1) in [0, 0.98), implicit AD Jacobian (i_L_00)
!       4 = outer surface PT boundary condition:
!             if x_ctrl(3) >= 0 : Guillot grey-irradiated atmosphere at tau=2/3, F_ext = x_ctrl(1)*Fsun, gamma = x_ctrl(3)
!             if x_ctrl(3) <  0 : anisotropic polar-sail blocking (Ritter, Zhang & Kolb 2000), s_eff = x_ctrl(1)
!
!     x_integer_ctrl(2) : mode_lift
!       0 = off
!       1 = power-budgeted constant starlifting: |Mdot_cmd| = x_ctrl(4) [Msun/yr],
!           harvested luminosity multiple alpha_harv = x_ctrl(5) (in [0,1] for stellar-powered swarm;
!           >1 for external beam/BH power supply in units of L_bol), mechanical efficiency eta_lift = x_ctrl(6),
!           parasitic downward heat-leak fraction f_back = x_ctrl(7)
!       2 = closed-loop isoluminosity controller (holds L_bol_obs = L_ref from t_start)
!       3 = closed-loop isoirradiance controller (holds L_bol_obs * M_*^2 = L_ref * M_ref^2 from t_start)
!
!       4 = externally funded extraction; |Mdot| = x_ctrl(4) + x_ctrl(18) * probe [Msun/yr]
!       5 = surface-only P feedback; |Mdot| = max(0, x_ctrl(4) + M_ref*log(L/L_target)/(4.5*tau_ctrl))
!           Both modes bypass the harvested luminosity ceiling. x_ctrl(7) returns a fraction of
!           escape work to the photosphere. x_ctrl(6) is the lift efficiency.
!           Losses pay backheat first. If losses are insufficient, the plant imports the difference.
!
!     x_integer_ctrl(4) : probe waveform on fixed heat (mode 1) and/or prescribed lift (mode 4)
!       0 = constant bias, 1 = sine, 2 = step, 3 = rectangular pulse.
!       x_ctrl(16) = sinusoid period or pulse duration [yr].
!       x_ctrl(17), x_ctrl(18) = signed amplitudes [Lsun, Msun/yr]. Settings must keep inputs nonnegative.
!       x_ctrl(19) = probe delay [yr] after t_start. Bias is applied from t_start.
!       x_ctrl(20) = L_target/L_ref in mode 5 (zero uses 1).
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
   real(dp), parameter :: ymax_sigma_mult = 25d0

   ! Indices in s% xtra(:) (automatically persisted across MESA photo restarts & retries)
   integer, parameter :: ix_initialized   = 1
   integer, parameter :: ix_L_ref         = 2
   integer, parameter :: ix_M_ref         = 3
   integer, parameter :: ix_R_ref         = 4
   integer, parameter :: ix_Teff_ref      = 5
   integer, parameter :: ix_int_err       = 6
   integer, parameter :: ix_mdot_cmd      = 7
   integer, parameter :: ix_prev_age      = 8
   integer, parameter :: ix_L_ext         = 9
   integer, parameter :: ix_L_bol_obs     = 10
   integer, parameter :: ix_P_lift        = 11
   integer, parameter :: ix_P_torq        = 12
   integer, parameter :: ix_ctrl_err      = 13
   integer, parameter :: ix_Lnuc_ref      = 14
   integer, parameter :: ix_mdot_lift_cgs = 15
   integer, parameter :: ix_P_lift_mech   = 16

contains

   logical function lift_is_enabled(s)
      type(star_info), pointer :: s
      lift_is_enabled = (s% x_integer_ctrl(2) > 0) .or. &
                        (s% x_integer_ctrl(3) == 1 .and. s% x_logical_ctrl(1))
   end function lift_is_enabled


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
          (lift_is_enabled(s) .and. s% x_ctrl(7) > 0d0)) then
         s% use_other_energy_implicit = .true.
      end if

      if (s% x_integer_ctrl(1) == 4) then
         s% use_other_surface_PT = .true.
      end if

      if (lift_is_enabled(s)) then
         s% use_other_adjust_mdot = .true.
      end if

      if (s% x_integer_ctrl(3) == 1) then
         s% use_other_torque_implicit = .true.
         if (s% x_ctrl(13) > 0d0) then
            s% use_other_j_for_adjust_J_lost = .true.
         end if
      end if
   end subroutine extras_controls


   real(dp) function ramp_factor(s, age)
      type(star_info), pointer :: s
      real(dp), optional :: age
      real(dp) :: t_start, tau_ramp, dt_on, t
      t_start = s% x_ctrl(10)
      tau_ramp = s% x_ctrl(11)
      t = s% star_age
      if (present(age)) t = age
      if (t < t_start) then
         ramp_factor = 0d0
      else if (tau_ramp <= 0d0) then
         ramp_factor = 1d0
      else
         dt_on = t - t_start
         if (dt_on > 35d0 * tau_ramp) then
            ramp_factor = 1d0
         else
            ramp_factor = 1d0 - exp(-dt_on / tau_ramp)
         end if
      end if
   end function ramp_factor


   real(dp) function probe(s, age) result(value)
      type(star_info), pointer :: s
      real(dp), intent(in) :: age
      real(dp) :: elapsed, duration, dt_yr
      value = 0d0
      elapsed = (age - s% x_ctrl(10)) - s% x_ctrl(19)
      if (elapsed <= 0d0) return
      duration = s% x_ctrl(16)
      select case (s% x_integer_ctrl(4))
      case (1)
         value = sin(2d0 * pi * modulo(elapsed, duration) / duration)
      case (2, 3)
         ! Fraction of the attempted step inside a sharp-edged forcing interval.
         ! This preserves the pulse energy/mass even when a step straddles an edge.
         dt_yr = max(tiny(1d0), s% dt / secyer)
         value = min(elapsed, dt_yr)
         if (s% x_integer_ctrl(4) == 3) value = max(0d0, value - max(0d0, elapsed - duration))
         value = value / dt_yr
      end select
   end function probe


   real(dp) function backheat_power(s) result(power)
      type(star_info), pointer :: s
      if (s% x_integer_ctrl(2) >= 4) then
         power = s% xtra(ix_P_lift_mech)
      else
         power = s% xtra(ix_P_lift)
      end if
      power = min(1d0, max(0d0, s% x_ctrl(7))) * max(0d0, power)
   end function backheat_power


   ! Exponential integral E_2(x) = int_1^infty t^-2 exp(-x*t) dt for x >= 0
   pure real(dp) function eval_E2_real(x) result(e2)
      real(dp), intent(in) :: x
      real(dp), parameter :: euler_gamma = 0.57721566490153286060d0
      real(dp), parameter :: tiny_fp = 1d-30
      real(dp) :: e1, term, xk, b, c, d, h, del
      integer :: n
      if (x <= 0d0) then
         e2 = 1d0
         return
      else if (x > 70d0) then
         e2 = 0d0
         return
      else if (x <= 1d0) then
         e1 = -euler_gamma - log(x)
         term = 1d0
         do n = 1, 40
            term = -term * x / dble(n)
            e1 = e1 - term / dble(n)
            if (abs(term) < 1d-16) exit
         end do
         e2 = exp(-x) - x * e1
      else
         ! Lentz continued fraction for E_1(x), then E_2(x) = exp(-x) - x*E_1(x)
         b = x + 1d0
         c = 1d0 / tiny_fp
         d = 1d0 / b
         h = d
         do n = 1, 120
            xk = -dble(n * n)
            b = b + 2d0
            d = 1d0 / max(tiny_fp, xk * d + b)
            c = max(tiny_fp, b + xk / c)
            del = c * d
            h = h * del
            if (abs(del - 1d0) < 1d-15) exit
         end do
         e1 = exp(-x) * h
         e2 = exp(-x) - x * e1
      end if
   end function eval_E2_real


   ! Guillot (2010, Eq. 49) / Guillot & Havel (2011, Eq. 6) irradiation factor C(gamma) at tau = 2/3
   pure real(dp) function guillot_C_tau_2_3(gamma_in) result(c_fac)
      real(dp), intent(in) :: gamma_in
      real(dp), parameter :: tau0 = 2d0 / 3d0
      real(dp) :: gam, x, e2, f1, f2
      gam = max(0d0, gamma_in)
      x = gam * tau0
      if (x < 1d-4) then
         ! Exact series of f1 = (2/(3*gam))*(1 + (x/2 - 1)*exp(-x)) = (2*tau0/(3*x))*(3x/2 - x^2 + 5x^3/12 - x^4/8 + ...)
         f1 = tau0 * (1d0 - (2d0 / 3d0) * x + (5d0 / 18d0) * x * x - (1d0 / 12d0) * (x**3))
      else
         f1 = (2d0 / (3d0 * gam)) * (1d0 + (0.5d0 * x - 1d0) * exp(-x))
      end if
      e2 = eval_E2_real(x)
      f2 = (2d0 / 3d0) * gam * (1d0 - 0.5d0 * tau0 * tau0) * e2
      c_fac = 0.75d0 * (2d0 / 3d0 + f1 + f2)
   end function guillot_C_tau_2_3


   ! -----------------------------------------------------------------------
   ! Hook 1: Implicit Volumetric / Sub-Photospheric Energy Injection
   ! -----------------------------------------------------------------------
   subroutine starkeeper_energy_implicit(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: mode_heat, k, nz
      real(dp) :: rfac, sigma_dep, f_mirror
      real(dp) :: L_fixed, F_ext, area_surf, P_flux_surf, P_beam_total, L_deposited
      real(dp) :: tau_max_star, m_ext_top, m_ext_bot, a_raw, b_raw, a_k, b_k, norm_inv
      real(dp) :: e_a, e_b, w_k, dw_dlnrk, dw_dlnrkp1
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      nz = s% nz
      do k = 1, nz
         s% extra_heat(k) = 0d0
      end do
      L_deposited = 0d0

      rfac = ramp_factor(s)
      if (rfac <= 0d0) then
         s% xtra(ix_L_ext) = 0d0
         return
      end if

      mode_heat = s% x_integer_ctrl(1)

      ! 1. Passive cold-mirror shell feedback: L_mirror = f * max(0, L(1)) into cell k=1
      !    Enforces (1 - f) * L(1) = L(2) + D_1 even during gravothermal transients,
      !    using exact on-diagonal AD derivative wrt L(1) (i_L_00).
      if (mode_heat == 3) then
         f_mirror = min(0.98d0, max(0d0, rfac * s% x_ctrl(1)))
         if (f_mirror > 0d0 .and. s% L(1) > 0d0) then
            s% extra_heat(1)%val = s% extra_heat(1)%val + (f_mirror * s% L(1)) / s% dm(1)
            s% extra_heat(1)%d1Array(i_L_00) = s% extra_heat(1)%d1Array(i_L_00) + f_mirror / s% dm(1)
            L_deposited = L_deposited + f_mirror * s% L(1)
         end if
      end if

      ! 2. Exact 2-face spherical Beer-Lambert attenuation for Modes 1 & 2 + parasitic lift back-heating:
      !    Accumulate exterior mass m_ext_top = sum_{j<k} dm_j without catastrophic cancellation,
      !    defining interface optical depths tau_face(k) = m_ext_top / (4*pi*r_k^2*Sigma_dep).
      !    Weights telescope identically to 1 and have exact 3-cell stencil partials (i_lnR_00, i_lnR_p1).
      L_fixed = 0d0
      F_ext = 0d0
      if (mode_heat == 1) then
         L_fixed = rfac * max(0d0, s% x_ctrl(1) + s% x_ctrl(17) * probe(s, s% star_age)) * Lsun
      else if (mode_heat == 2) then
         F_ext = rfac * max(0d0, s% x_ctrl(1)) * Fsun_ref
      end if
      if (lift_is_enabled(s)) L_fixed = L_fixed + backheat_power(s)

      area_surf = 4d0 * pi * s% r(1) * s% r(1)
      P_flux_surf = area_surf * F_ext
      P_beam_total = L_fixed + P_flux_surf

      if (P_beam_total > 0d0) then
         sigma_dep = s% x_ctrl(2)
         if (sigma_dep <= 0d0) sigma_dep = 10d0

         if (s% R_center > 0d0) then
            tau_max_star = min(ymax_sigma_mult, &
               max(0d0, s% xmstar - s% M_center) / (4d0 * pi * s% R_center * s% R_center * sigma_dep))
         else
            tau_max_star = ymax_sigma_mult
         end if

         if (tau_max_star > 1d-30) then
            norm_inv = 1d0 / (-expm1(-tau_max_star))
            m_ext_top = 0d0
            do k = 1, nz
               if (k == 1) then
                  a_raw = 0d0
               else
                  a_raw = m_ext_top / (4d0 * pi * s% r(k) * s% r(k) * sigma_dep)
               end if
               if (a_raw >= ymax_sigma_mult) exit

               m_ext_bot = m_ext_top + s% dm(k)
               if (k < nz) then
                  b_raw = m_ext_bot / (4d0 * pi * s% r(k + 1) * s% r(k + 1) * sigma_dep)
               else if (s% R_center > 0d0) then
                  b_raw = m_ext_bot / (4d0 * pi * s% R_center * s% R_center * sigma_dep)
               else
                  b_raw = ymax_sigma_mult
               end if

               a_k = a_raw
               b_k = min(ymax_sigma_mult, max(a_k, b_raw))

               e_a = exp(-a_k)
               e_b = exp(-b_k)
               w_k = e_a * (-expm1(-(b_k - a_k))) * norm_inv

               s% extra_heat(k)%val = s% extra_heat(k)%val + (P_beam_total * w_k) / s% dm(k)
               L_deposited = L_deposited + P_beam_total * w_k

               ! Exact 3-cell stencil partials wrt ln(r_k) (i_lnR_00) and ln(r_{k+1}) (i_lnR_p1):
               if (k > 1 .and. a_k > 0d0) then
                  dw_dlnrk = 2d0 * a_k * e_a * norm_inv
                  s% extra_heat(k)%d1Array(i_lnR_00) = s% extra_heat(k)%d1Array(i_lnR_00) + &
                     (P_beam_total * dw_dlnrk) / s% dm(k)
               end if

               if (k < nz .and. b_raw < ymax_sigma_mult .and. b_raw > a_k) then
                  dw_dlnrkp1 = -2d0 * b_k * e_b * norm_inv
                  s% extra_heat(k)%d1Array(i_lnR_p1) = s% extra_heat(k)%d1Array(i_lnR_p1) + &
                     (P_beam_total * dw_dlnrkp1) / s% dm(k)
               end if

               ! Surface collecting-area derivative d(P_flux_surf)/d(ln r_1) = 2 * P_flux_surf on stencil cells k=1,2
               if (k == 1) then
                  s% extra_heat(1)%d1Array(i_lnR_00) = s% extra_heat(1)%d1Array(i_lnR_00) + &
                     (2d0 * P_flux_surf * w_k) / s% dm(1)
               else if (k == 2) then
                  s% extra_heat(2)%d1Array(i_lnR_m1) = s% extra_heat(2)%d1Array(i_lnR_m1) + &
                     (2d0 * P_flux_surf * w_k) / s% dm(2)
               end if

               m_ext_top = m_ext_bot
            end do
         end if
      end if

      s% xtra(ix_L_ext) = L_deposited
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
         ! Partials wrt L, lnR, lnM, lnkap remain identical to baseline T_tau
      else
         ! Guillot grey-irradiated atmosphere anchored at photospheric tau = 2/3
         F_ext = max(0d0, rfac * s% x_ctrl(1) * Fsun_ref)
         if (F_ext <= 0d0) return
         gam = max(0d0, s% x_ctrl(3))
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
   ! Helper: Capture unperturbed reference state for closed-loop husbandry
   ! -----------------------------------------------------------------------
   subroutine capture_husbandry_reference(s)
      type(star_info), pointer :: s
      real(dp) :: L_bol, L_nuc
      L_bol = max(1d0, eval_L_bol_obs(s))
      L_nuc = Lsun * s% power_nuc_burn
      if (L_nuc <= 0d0) L_nuc = dot_product(s% dm(1:s% nz), s% eps_nuc(1:s% nz))
      if (L_nuc <= 0d0) L_nuc = L_bol

      s% xtra(ix_initialized) = 1d0
      s% xtra(ix_L_ref) = L_bol
      if (s% x_integer_ctrl(2) == 5) s% xtra(ix_L_ref) = max(1d0, s% L(1))
      s% xtra(ix_Lnuc_ref) = L_nuc
      s% xtra(ix_M_ref) = s% xmstar
      s% xtra(ix_R_ref) = s% r(1)
      s% xtra(ix_Teff_ref) = (L_bol / (4d0 * pi * s% r(1) * s% r(1) * boltz_sigma))**0.25d0
      s% xtra(ix_int_err) = 0d0
      s% xtra(ix_prev_age) = s% star_age
   end subroutine capture_husbandry_reference


   ! -----------------------------------------------------------------------
   ! Hook 3: Power-Budgeted Starlifting & Husbandry Mass Adjustment
   ! -----------------------------------------------------------------------
   subroutine starkeeper_adjust_mdot(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: mode_lift
      real(dp) :: rfac, alpha_harv, eta_lift, L_bol, R_launch, omega_frac
      real(dp) :: dphi_eff, P_avail, mdot_max_cgs, mdot_cmd_msun_yr, mdot_lift_cgs, mdot_native

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      mdot_native = s% mstar_dot
      mode_lift = s% x_integer_ctrl(2)

      ! winds.set_mdot runs before evolve.do_step_part2 advances star_age. Use the
      ! attempted endpoint, common to heat and lift, including after a timestep retry.
      if (mode_lift >= 4) then
         rfac = ramp_factor(s, (s% time_old + s% dt) / secyer)
      else
         rfac = ramp_factor(s)
      end if
      if (rfac <= 0d0 .or. .not. lift_is_enabled(s)) then
         s% xtra(ix_P_lift) = 0d0
         s% xtra(ix_P_lift_mech) = 0d0
         s% xtra(ix_mdot_lift_cgs) = 0d0
         return
      end if

      ! Allow alpha_harv = 0 (zero harvest => zero lift) and alpha_harv > 1 (external beam/BH power supply)
      alpha_harv = max(0d0, s% x_ctrl(5))
      eta_lift = max(1d-6, min(1d0, s% x_ctrl(6)))
      if (s% x_ctrl(6) <= 0d0) eta_lift = 0.5d0

      L_bol = max(0d0, eval_L_bol_obs(s))

      if (s% rotation_flag) then
         if (s% r_equatorial(1) > 0d0) then
            R_launch = s% r_equatorial(1)
            omega_frac = min(0.99d0, max(0d0, s% w_div_w_crit_avg_surf))
         else
            R_launch = s% r(1)
            omega_frac = 0d0
         end if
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
         mdot_lift_cgs = min(mdot_cmd_cgs(mdot_cmd_msun_yr), mdot_max_cgs)
      else if (mode_lift == 2 .or. mode_lift == 3) then
         mdot_cmd_msun_yr = rfac * max(0d0, s% xtra(ix_mdot_cmd))
         mdot_lift_cgs = min(mdot_cmd_cgs(mdot_cmd_msun_yr), mdot_max_cgs)
      else if (mode_lift == 4) then
         mdot_cmd_msun_yr = s% x_ctrl(4) + s% x_ctrl(18) * probe(s, (s% time_old + s% dt) / secyer)
         mdot_lift_cgs = mdot_cmd_cgs(rfac * max(0d0, mdot_cmd_msun_yr))
      else if (mode_lift == 5) then
         mdot_lift_cgs = mdot_cmd_cgs(rfac * s% xtra(ix_mdot_cmd))
      else if (s% x_logical_ctrl(1)) then
         mdot_lift_cgs = mdot_max_cgs
      else
         mdot_lift_cgs = 0d0
      end if

      if ((mode_lift == 2 .or. mode_lift == 3) .and. s% star_mass <= 0.078d0) then
         mdot_lift_cgs = 0d0
      end if

      if (mdot_lift_cgs > 0d0) then
         ! Additive on top of any native stellar wind so natural mass loss is never overwritten
         s% mstar_dot = mdot_native - mdot_lift_cgs
         s% xtra(ix_mdot_lift_cgs) = mdot_lift_cgs
         s% xtra(ix_P_lift_mech) = mdot_lift_cgs * dphi_eff
         s% xtra(ix_P_lift) = s% xtra(ix_P_lift_mech) / eta_lift
         if (mode_lift >= 4) s% xtra(ix_P_lift) = max(s% xtra(ix_P_lift), s% xtra(ix_P_lift_mech) + backheat_power(s))
      else
         s% xtra(ix_mdot_lift_cgs) = 0d0
         s% xtra(ix_P_lift_mech) = 0d0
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

      ! Sum face-centered masses dm_bar(k) matching solve_omega_mix.f90 conservation
      dm_mag = 0d0
      do k = 1, nz
         xq = 1d0 - s% q(k)
         if (xq > dq_mag .and. k > 1) exit
         dm_mag = dm_mag + s% dm_bar(k)
      end do
      if (dm_mag <= 0d0) dm_mag = s% dm_bar(1)

      P_used = 0d0
      do k = 1, nz
         xq = 1d0 - s% q(k)
         if (xq > dq_mag .and. k > 1) exit
         if (s% omega(k) < omega_cap) then
            jdot_base = Jdot_max / dm_mag
            fac = 1d0 - s% omega(k) / omega_cap
            s% extra_jdot(k) = jdot_base * fac
            s% d_extra_jdot_domega_00(k) = -jdot_base / omega_cap
            P_used = P_used + s% dm_bar(k) * s% extra_jdot(k) * max(omega_ref, s% omega(k))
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
      if (f_eq <= 0d0 .or. ramp_factor(s) <= 0d0 .or. s% xtra(ix_mdot_lift_cgs) <= 0d0) then
         j_for_mass_loss = starting_j_rot_surf
      else
         R_eq = s% r_equatorial(1)
         if (R_eq <= 0d0) R_eq = s% r(1)
         j_for_mass_loss = f_eq * R_eq * R_eq * s% omega(1)
      end if
   end subroutine starkeeper_j_for_mass_loss


   subroutine update_surface_feedback(s)
      type(star_info), pointer :: s
      real(dp) :: target, err, gain
      target = s% xtra(ix_L_ref)
      if (s% x_ctrl(20) > 0d0) target = target * s% x_ctrl(20)
      err = log(max(1d-30, s% L(1) / target))
      gain = (s% xtra(ix_M_ref) / Msun) / (4.5d0 * s% x_ctrl(14))
      s% xtra(ix_ctrl_err) = err
      s% xtra(ix_mdot_cmd) = max(0d0, s% x_ctrl(4) + gain * err)
   end subroutine update_surface_feedback


   subroutine extras_startup(id, restart, ierr)
      integer, intent(in) :: id
      logical, intent(in) :: restart
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      if (s% x_integer_ctrl(4) < 0 .or. s% x_integer_ctrl(4) > 3) then
         write(*,*) 'Invalid probe waveform'
         ierr = -1
         return
      end if
      if (s% x_integer_ctrl(4) == 1 .or. s% x_integer_ctrl(4) == 3) then
         if (s% x_ctrl(16) <= 0d0) then
            write(*,*) 'Sine or pulse requires positive x_ctrl(16)'
            ierr = -1
            return
         end if
      end if
      if (s% x_integer_ctrl(4) /= 0) then
         if ((s% x_integer_ctrl(1) == 1 .and. invalid_input(s% x_ctrl(1), s% x_ctrl(17))) .or. &
             (s% x_integer_ctrl(2) == 4 .and. invalid_input(s% x_ctrl(4), s% x_ctrl(18)))) then
            write(*,*) 'Probe would command negative heating or negative removal'
            ierr = -1
            return
         end if
      end if
      if (s% x_integer_ctrl(2) == 5 .and. s% x_ctrl(14) <= 0d0) then
         write(*,*) 'Proportional feedback requires positive x_ctrl(14)'
         ierr = -1
         return
      end if
      if (.not. restart) then
         s% xtra(1:16) = 0d0
         ! If starting from a saved model already at t >= t_start, capture exact unforced reference now
         if ((s% x_integer_ctrl(2) == 2 .or. s% x_integer_ctrl(2) == 3 .or. s% x_integer_ctrl(2) == 5) .and. &
             s% star_age >= s% x_ctrl(10)) then
            call capture_husbandry_reference(s)
            if (s% x_integer_ctrl(2) == 5) call update_surface_feedback(s)
         end if
      end if
   contains
      logical function invalid_input(bias, amplitude)
         real(dp), intent(in) :: bias, amplitude
         if (s% x_integer_ctrl(4) == 1) then
            invalid_input = bias < abs(amplitude)
         else
            invalid_input = min(bias, bias + amplitude) < 0d0
         end if
      end function invalid_input
   end subroutine extras_startup


   subroutine apply_onset_timestep_caps(s)
      type(star_info), pointer :: s
      logical :: any_intervention
      real(dp) :: t_start, tau_ramp, dt_to_start, dt_on, dt_cap_yr

      t_start = s% x_ctrl(10)
      tau_ramp = s% x_ctrl(11)
      ! Also honor the cap at the very first unforced step from a saved model.
      if (s% max_years_for_timestep > 0d0) then
         s% dt_next = min(s% dt_next, s% max_years_for_timestep * secyer)
      end if
      if (s% x_integer_ctrl(4) == 1) then
         dt_to_start = t_start + max(0d0, s% x_ctrl(19)) - s% star_age
         if (dt_to_start > 0d0) then
            s% dt_next = min(s% dt_next, dt_to_start * secyer)
         else
            s% dt_next = min(s% dt_next, s% x_ctrl(16) * secyer / 40d0)
         end if
      end if
      any_intervention = (s% x_integer_ctrl(1) > 0) .or. lift_is_enabled(s) .or. (s% x_integer_ctrl(3) > 0)
      if (.not. any_intervention .or. t_start <= 0d0) return

      if (s% star_age < t_start) then
         dt_to_start = t_start - s% star_age
         if (s% dt_next > dt_to_start * secyer) then
            s% dt_next = dt_to_start * secyer
         end if
      else
         dt_on = s% star_age - t_start
         if (tau_ramp > 0d0) then
            if (dt_on < 1d-2 * tau_ramp) then
               dt_cap_yr = max(20d0, min(1d3, 0.05d0 * tau_ramp))
               if (s% dt_next > dt_cap_yr * secyer) s% dt_next = dt_cap_yr * secyer
            else if (dt_on < 4d0 * tau_ramp) then
               dt_cap_yr = max(50d0, 0.25d0 * tau_ramp)
               if (s% dt_next > dt_cap_yr * secyer) s% dt_next = dt_cap_yr * secyer
            end if
         else if (dt_on < 1d4) then
            if (s% dt_next > 1d3 * secyer) s% dt_next = 1d3 * secyer
         end if
      end if
   end subroutine apply_onset_timestep_caps


   integer function extras_start_step(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      real(dp) :: f_dm_lim
      extras_start_step = terminate
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_start_step = keep_going

      ! Enforce onset/ramp timestep cap BEFORE star_evolve_step (critical on step 1 after load_saved_model)
      call apply_onset_timestep_caps(s)

      ! Configure MESA's native per-step mass-change limit + retry guard when lifting is active
      if (lift_is_enabled(s)) then
         f_dm_lim = s% x_ctrl(15)
         if (f_dm_lim <= 0d0) f_dm_lim = 5d-4
         f_dm_lim = min(0.05d0, f_dm_lim)
         s% delta_lg_star_mass_limit = -log10(1d0 - f_dm_lim)
         s% delta_lg_star_mass_hard_limit = -log10(1d0 - 2.5d0 * f_dm_lim)
      end if
   end function extras_start_step


   integer function extras_check_model(id)
      integer, intent(in) :: id
      integer :: ierr
      type(star_info), pointer :: s
      real(dp) :: f_dm_lim, dm_lifted
      extras_check_model = terminate
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_check_model = keep_going

      ! Hard safety retry if engineered mass extraction in the attempted step exceeded 2.5 * f_dm_lim
      if (lift_is_enabled(s) .and. s% xtra(ix_mdot_lift_cgs) > 0d0) then
         f_dm_lim = s% x_ctrl(15)
         if (f_dm_lim <= 0d0) f_dm_lim = 5d-4
         dm_lifted = s% xtra(ix_mdot_lift_cgs) * s% dt
         if (dm_lifted > 2.5d0 * f_dm_lim * s% mstar_old) then
            extras_check_model = retry
         end if
      end if
   end function extras_check_model


   integer function extras_finish_step(id)
      integer, intent(in) :: id
      integer :: ierr, mode_lift
      type(star_info), pointer :: s
      real(dp) :: L_bol, L_nuc, n_M, err_bol, err_prop, dt_yr, tau_ctrl
      real(dp) :: alpha_L, tau_ms_est, mdot_ff, kp, ki, int_max, int_cand
      real(dp) :: cmd_unsat, cmd_raw, cmd_prev, max_slew, realized_msun_yr
      real(dp) :: t_start, f_dm_lim, mdot_next_cgs

      extras_finish_step = terminate
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_finish_step = keep_going

      L_bol = eval_L_bol_obs(s)
      s% xtra(ix_L_bol_obs) = L_bol
      err_bol = 0d0

      t_start = s% x_ctrl(10)

      ! 1. Land accurately on t_start from below and resolve onset ramp (runs AFTER star_pick_next_timestep)
      call apply_onset_timestep_caps(s)

      mode_lift = s% x_integer_ctrl(2)
      if (s% star_age < t_start) return

      ! 2. Capture unforced reference setpoint if evolutionary track just crossed t_start
      if ((mode_lift == 2 .or. mode_lift == 3 .or. mode_lift == 5) .and. s% xtra(ix_initialized) < 0.5d0) then
         call capture_husbandry_reference(s)
      end if

      if (mode_lift == 5) call update_surface_feedback(s)

      ! 3. Closed-loop PI + feedforward husbandry controller
      if (mode_lift == 2 .or. mode_lift == 3) then
         if (mode_lift == 2) then
            n_M = 0d0   ! Isoluminosity: L_bol = L_ref
         else
            n_M = 2d0   ! Isoirradiance: L_bol * M^2 = L_ref * M_ref^2
         end if

         L_nuc = Lsun * s% power_nuc_burn
         if (L_nuc <= 0d0) L_nuc = dot_product(s% dm(1:s% nz), s% eps_nuc(1:s% nz))
         if (L_nuc <= 0d0) L_nuc = L_bol

         ! Exact bolometric invariant error (zero at t_start; drives integral to exact setpoint)
         err_bol = log(max(1d-30, L_bol / s% xtra(ix_L_ref))) + &
                   n_M * log(max(1d-30, s% xmstar / s% xtra(ix_M_ref)))
         ! Core-damped proportional error (also identically zero at t_start via ix_Lnuc_ref)
         err_prop = 0.5d0 * err_bol + &
                    0.5d0 * (log(max(1d-30, L_nuc / s% xtra(ix_Lnuc_ref))) + &
                             n_M * log(max(1d-30, s% xmstar / s% xtra(ix_M_ref))))
         s% xtra(ix_ctrl_err) = err_bol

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

         realized_msun_yr = s% xtra(ix_mdot_lift_cgs) / (Msun / secyer)
         cmd_prev = max(0d0, s% xtra(ix_mdot_cmd))

         ! Conditional anti-windup: do not wind up integrator when actuator is clamped at ceiling or floor
         if (dt_yr > 0d0) then
            if (.not. ((cmd_prev > 1.02d0 * realized_msun_yr + 1d-13 .and. err_bol > 0d0) .or. &
                       (cmd_prev <= 0d0 .and. err_bol < 0d0) .or. &
                       (s% star_mass <= 0.078d0 .and. err_bol < 0d0))) then
               int_cand = s% xtra(ix_int_err) + err_bol * dt_yr
               s% xtra(ix_int_err) = max(-int_max, min(int_max, int_cand))
            end if
         end if

         cmd_unsat = max(0d0, mdot_ff + kp * err_prop + ki * s% xtra(ix_int_err))
         max_slew = 0.25d0 * max(mdot_ff, cmd_prev) + 1d-12
         cmd_raw = max(max(0d0, cmd_prev - max_slew), min(cmd_prev + max_slew, cmd_unsat))
         s% xtra(ix_mdot_cmd) = cmd_raw

         ! Terminate husbandry track cleanly at hydrogen-burning limit once dimming can no longer be halted
         if (s% star_mass <= 0.078d0 .and. err_bol < -0.05d0) then
            write(*, *) 'starkeeper: reached hydrogen-burning limit; terminating husbandry run'
            extras_finish_step = terminate
            s% termination_code = t_xtra1
            termination_code_str(t_xtra1) = 'reached hydrogen-burning limit during husbandry'
         end if
      end if

      ! 4. Cap dt_next (AFTER star_pick_next_timestep) using next step's commanded/realized lift rate
      if (lift_is_enabled(s)) then
         f_dm_lim = s% x_ctrl(15)
         if (f_dm_lim <= 0d0) f_dm_lim = 5d-4
         mdot_next_cgs = max(s% xtra(ix_mdot_lift_cgs), s% xtra(ix_mdot_cmd) * (Msun / secyer))
         if (mdot_next_cgs > 1d-99) then
            if (s% dt_next > (f_dm_lim * s% xmstar) / mdot_next_cgs) then
               s% dt_next = (f_dm_lim * s% xmstar) / mdot_next_cgs
            end if
         end if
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
      how_many_extra_history_columns = 19
   end function how_many_extra_history_columns


   subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character(len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: k, k_bcz, j_li7, j_he4
      real(dp) :: rfac, L_bol, L_ext_val, F_ext_ratio, Teff_obs
      real(dp) :: f_mirror, s_eff, alpha_harv_star, alpha_torq_star, alpha_abs
      real(dp) :: L_avail_after_mirror, L_escaped_cgs, P_back_cgs, L_waste_cgs
      real(dp) :: m_cz, T_bcz, dnu_scale, r_eq, r_pol

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      rfac = ramp_factor(s)
      L_bol = eval_L_bol_obs(s)
      if (s% x_integer_ctrl(1) == 4 .and. s% x_ctrl(3) >= 0d0) then
         L_ext_val = max(0d0, L_bol - s% L(1))
      else
         L_ext_val = max(0d0, s% xtra(ix_L_ext))
      end if
      F_ext_ratio = (L_ext_val / (4d0 * pi * s% r(1) * s% r(1))) / Fsun_ref

      ! Photospheric colour temperature of the unobstructed radiating window:
      if (rfac > 0d0 .and. s% x_integer_ctrl(1) == 4 .and. s% x_ctrl(3) < 0d0) then
         s_eff = min(0.98d0, max(0d0, rfac * s% x_ctrl(1)))
         Teff_obs = (max(1d0, s% L(1)) / (4d0 * pi * s% r(1) * s% r(1) * (1d0 - s_eff) * boltz_sigma))**0.25d0
      else
         s_eff = 0d0
         Teff_obs = (max(1d0, L_bol) / (4d0 * pi * s% r(1) * s% r(1) * boltz_sigma))**0.25d0
      end if

      ! Energy-conserving distant-observer optical escape vs waste-IR budget:
      ! 1. Lossless passive reflection returns light into the star (zero waste IR emitted outward):
      !    - Mode 3 (isotropic cold mirror f): L_avail = (1 - f) * L_bol (= L_int in steady state)
      !    - Mode 4, x_ctrl(3)<0 (polar sails s_eff): s% L(1) ALREADY is the total open-belt escaping luminosity!
      if (rfac > 0d0 .and. s% x_integer_ctrl(1) == 3) then
         f_mirror = min(0.98d0, max(0d0, rfac * s% x_ctrl(1)))
         L_avail_after_mirror = (1d0 - f_mirror) * L_bol
      else
         L_avail_after_mirror = L_bol
      end if

      ! 2. Absorbing collector swarm for starlifting / magnetic stator torque:
      alpha_harv_star = 0d0
      if (lift_is_enabled(s) .and. s% x_integer_ctrl(2) < 4 .and. rfac > 0d0) then
         ! Cap stellar occultation at 1.0 (alpha_harv > 1 represents external non-stellar beam power)
         alpha_harv_star = min(1d0, max(0d0, rfac * s% x_ctrl(5)))
      end if
      alpha_torq_star = 0d0
      if (s% x_integer_ctrl(3) == 1 .and. rfac > 0d0) then
         alpha_torq_star = min(1d0, max(0d0, rfac * s% x_ctrl(8)))
      end if
      alpha_abs = min(0.995d0, alpha_harv_star + alpha_torq_star)

      L_escaped_cgs = max(0d0, (1d0 - alpha_abs) * L_avail_after_mirror)

      ! Waste IR = absorbed collector power + external beam power - mechanical lift work - stator work - heat leaked into star
      P_back_cgs = 0d0
      if (lift_is_enabled(s) .and. rfac > 0d0) then
         P_back_cgs = backheat_power(s)
      end if
      L_waste_cgs = max(0d0, alpha_abs * L_avail_after_mirror + &
         max(0d0, rfac * s% x_ctrl(5) - alpha_harv_star) * L_bol - &
         max(0d0, s% xtra(ix_P_lift_mech)) - max(0d0, s% xtra(ix_P_torq)) - P_back_cgs)

      if (s% x_integer_ctrl(2) >= 4) then
         ! Escaping waste from the external lift plant, before any upstream reactor losses.
         L_waste_cgs = max(0d0, s% xtra(ix_P_lift) - s% xtra(ix_P_lift_mech) - P_back_cgs)
      end if

      ! Outer convective envelope mass and base temperature (connected to surface skin q >= 0.999;
      ! never cross a radiative envelope into a convective core!)
      m_cz = 0d0
      T_bcz = s% T(1)
      k_bcz = 1
      do k = 1, s% nz
         if (s% mixing_type(k) == convective_mixing) then
            m_cz = m_cz + s% dm(k)
            k_bcz = k
         else if (s% q(k) < 0.999d0) then
            exit
         end if
      end do
      T_bcz = s% T(k_bcz)

      r_eq = s% r(1)
      r_pol = s% r(1)
      if (s% rotation_flag) then
         if (s% r_polar(1) > 0d0) then
            r_eq = s% r_equatorial(1)
            r_pol = s% r_polar(1)
         end if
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
      vals(5)   = L_escaped_cgs / Lsun

      names(6)  = 'L_waste_IR_Lsun'
      vals(6)   = L_waste_cgs / Lsun

      names(7)  = 'mdot_lift_Msun_yr'
      vals(7)   = max(0d0, s% xtra(ix_mdot_lift_cgs) / (Msun / secyer))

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
      names(19) = 'P_mech_Lsun'
      vals(19) = s% xtra(ix_P_lift_mech) / Lsun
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
      real(dp) :: y_top, dy_k
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      names(1) = 'column_depth_g_cm2'
      y_top = 0d0
      do k = 1, nz
         dy_k = s% dm(k) / (4d0 * pi * s% r(k) * s% r(k))
         vals(k, 1) = y_top + 0.5d0 * dy_k
         y_top = y_top + dy_k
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

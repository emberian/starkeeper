/* Additional force only. REBOUND handles all gravity and time integration.
   Coordinates are measured in AU and sqrt(AU^3/GM); the star is at index 0.
   The caller owns the arrays for the duration of one integration. */
#include <math.h>
#include "rebound.h"

static const double *ring_radius, *eta, *sail;
static double a_star, q, escape_term, weather;

void formation_setup(const double *radii, const double *mass_loading,
                     const double *sail_controls, double a, double cone_cos,
                     double two_gm_over_au_vinf_squared, double gust) {
    ring_radius = radii;
    eta = mass_loading;
    sail = sail_controls;
    a_star = a;
    q = cone_cos;
    escape_term = two_gm_over_au_vinf_squared;
    weather = gust;
}

void formation_force(struct reb_simulation *sim) {
    for (size_t i = 1; i < sim->N; ++i) {
        struct reb_particle *p = &sim->particles[i];
        const size_t j = i-1;
        const double R = hypot(p->x, p->y);
        const double r = hypot(R, p->z);
        const double cphi = p->x/R, sphi = p->y/R;
        const double *s = &sail[4*j]; /* beta at full incidence, n_R, n_phi, n_z */
        const double incidence = fmax(0., (R*s[1] + p->z*s[3])/r);
        const double photon = s[0]*incidence*incidence/(r*r);
        const double v_ratio = sqrt((1.+escape_term/r)/(1.+escape_term/ring_radius[j]));
        const double gust = 1.+weather*sin(1.73*sim->t+0.8*ring_radius[j]);
        const double wind = eta[j]*v_ratio*gust/(r*r);
        const double ar = wind*R/r + photon*s[1], at = photon*s[2];
        p->ax += ar*cphi-at*sphi;
        p->ay += ar*sphi+at*cphi;
        p->az += wind*(p->z/r+q)+photon*s[3]-a_star;
    }
}

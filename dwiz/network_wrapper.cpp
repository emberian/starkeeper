// C ABI for the molar-abundance RHS and its composition Jacobian.
#include <actual_rhs.H>

extern "C" void disc_burn(bool get_jacobian, double rho, double temperature,
                          const double* y, double* output) {
    burn_t state{};
    state.rho = rho;
    state.T = temperature;
    Array1D<Real, 1, NumSpec> abundances{};
    for (int i = 0; i < NumSpec; ++i) {
        state.xn[i] = y[i] * aion[i];
        abundances(i + 1) = y[i];
    }
    Array1D<Real, 1, NumSpec> change{};
    if (!get_jacobian) {
        Real neutrino_loss{};
        actual_rhs(state, change, neutrino_loss);
        for (int i = 1; i <= NumSpec; ++i) output[i - 1] = change(i);
        return;
    }
    MathArray2D<1, NumSpec, 1, NumSpec> jac;
    jac.zero();
    compute_ye(state);
    rate_derivs_t rates{};
    evaluate_rates<0>(state, rates);
    jac_nuc(state, jac, abundances, rates);

    // Partial derivative with respect to an explicit REACLIB electron factor.
    // Tabulated weak-rate derivatives are already in jac_nuc.
    Array1D<Real, 1, Rates::NumRates> subset{};
    for (int r = 1; r <= Rates::NumRates; ++r) subset(r) = 0.0;
    #include <ye_weighted.inc>
    state.y_e = 1.0;
    rhs_nuc(state, change, abundances, subset);
    for (int i = 1; i <= NumSpec; ++i) {
        for (int j = 1; j <= NumSpec; ++j) {
            output[(i - 1) * NumSpec + j - 1] = jac.get(i, j) + change(i) * zion[j - 1];
        }
    }
}

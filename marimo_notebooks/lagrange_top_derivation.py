"""Faithful executable port of the original Lagrange-top symbolic notebook.

Original cell numbers identify each calculation; only display expressions are
collected instead of relying on IPython automatic display. No numerical helper
from the old environment is imported.
"""

def derive_original():
    from sympy import (Derivative, Eq, Function, I, IndexedBase, Integral, LeviCivita, O, Product, S, Sum, Wild, apart, beta, diff, exp, factor, fraction, log, pi, simplify, solve, symbols, zeta)
    _sections = {}
    _active = []
    def _emit(value):
        _active.append(value)

    t, t0, j, k, l, m, n, g2, g3, x, y, z, z0 = symbols('t, t0, j, k, l, m, n, g2, g3, x, y, z, z0')
    pw = Function('pw')
    pwp = Function('pwp')
    zw = Function('zw')
    sigma = Function('sigma')
    zeta = Function('zeta')
    wp = Function('wp')
    wpp = Function("\\wp'")
    f = Function('f')
    u = Function('u')
    v = Function('v')
    ubar = Function('ubar', latex_name='\\bar{u}')
    vbar = Function('vbar', latex_name='\\bar{v}')
    w = Function('w')
    S = Function('S')
    R = Function('R')
    U = Function('U')
    H = Function('H')
    T = Function('T')
    SomeInteger = Function('SomeInteger')
    a = IndexedBase('a')
    b = IndexedBase('b')
    c = IndexedBase('c')
    K = IndexedBase('K')
    mu = IndexedBase('mu')
    nu = IndexedBase('nu')
    xi = IndexedBase('xi')
    eta = IndexedBase('eta')
    omega = IndexedBase('omega')
    alpha = IndexedBase('alpha')
    beta = IndexedBase('beta')
    epsilon = IndexedBase('epsilon')
    iota = IndexedBase('iota')
    lamda = IndexedBase('lamda')
    Lamda = IndexedBase('Lamda')
    mubar = IndexedBase('mubar', latex_name='\\bar{\\mu}')
    wild = Wild('*')

    # Original notebook cell 3.
    _active = []
    _sections[3] = _active
    sigma_p_identity = Eq(wp(y, g2, g3) - wp(x, g2, g3), sigma(x + y, g2, g3) * sigma(x - y, g2, g3) / (sigma(x, g2, g3) ** 2 * sigma(y, g2, g3) ** 2))
    pw_to_zw_identity = Eq((wpp(z, g2, g3) - wpp(x, g2, g3)) / (wp(z, g2, g3) - wp(x, g2, g3)) / 2, zeta(z + x, g2, g3) - zeta(z, g2, g3) - zeta(x, g2, g3))
    pw_to_zw_identity_one_sided = Eq(wpp(z, g2, g3) / (wp(x, g2, g3) - wp(z, g2, g3)), 2 * zeta(z, g2, g3) - zeta(-x + z, g2, g3) - zeta(x + z, g2, g3))
    zw_dlog_sigma_identity = Eq(zeta(z - x, g2, g3), Derivative(log(sigma(z - x, g2, g3)), z))
    pw_to_dlog_sigma_identity = pw_to_zw_identity.subs([zw_dlog_sigma_identity.subs(x, -x).args, zw_dlog_sigma_identity.subs(x, 0).args])
    pw_to_dlog_sigma_identity_b = pw_to_dlog_sigma_identity.subs(x, -x).subs([(wp(-x, g2, g3), wp(x, g2, g3)), (wpp(-x, g2, g3), -wpp(x, g2, g3)), (zeta(-x, g2, g3), -zeta(x, g2, g3))])
    pw_addition_id = Eq(wp(x + y, g2, g3), -wp(x, g2, g3) - wp(y, g2, g3) + (wpp(x, g2, g3) - wpp(y, g2, g3)) ** 2 / (4 * (wp(x, g2, g3) - wp(y, g2, g3)) ** 2))
    pwp_sigma_dbl_ratio = Eq(wpp(z, g2, g3), -sigma(2 * z, g2, g3) / sigma(z, g2, g3) ** 4)
    sig_scale_law = Eq(sigma(x, g2 * c ** 4, g3 * c ** 6), sigma(x * c, g2, g3) / c)
    zw_scale_law = Eq(zeta(x, g2 * c ** 4, g3 * c ** 6), zeta(x * c, g2, g3) * c)
    pw_scale_law = Eq(wp(x, g2 * c ** 4, g3 * c ** 6), wp(x * c, g2, g3) * c ** 2)
    pwp_scale_law = Eq(wpp(x, g2 * c ** 4, g3 * c ** 6), wpp(x * c, g2, g3) * c ** 3)
    omega1_scale_law_a = Eq(omega[1], f(1, g2, g3))
    omega1_scale_law_b = Eq(c * omega[1], f(1, g2 / c ** 4, g3 / c ** 6))
    omega3_scale_law_a = Eq(omega[3], f(3, g2, g3))
    omega3_scale_law_b = Eq(c * omega[3], f(3, g2 / c ** 4, g3 / c ** 6))
    quasi_period_sigma_b = Eq(sigma(2 * m * omega[3] + 2 * n * omega[1] + z, g2, g3), (-1) ** (m * n + m + n) * sigma(z, g2, g3) * exp(2 * (m * omega[3] + n * omega[1] + z) * zeta(m * omega[3] + n * omega[1], g2, g3)))
    sigma_O2_abt_x = Eq(sigma(x + z, g2, g3), sigma(x, g2, g3) + z * sigma(x, g2, g3) * zeta(x, g2, g3) + O(z ** 2))
    quasi_period_zw = Eq(zeta(2 * m * omega[3] + 2 * n * omega[1] + z, g2, g3), 2 * eta[1] * n + 2 * eta[3] * m + zeta(z, g2, g3))
    quasi_period_zw_b = Eq(zeta(2 * m * omega[3] + 2 * n * omega[1] + z, g2, g3), 2 * zeta(omega[1], g2, g3) * n + 2 * zeta(omega[3], g2, g3) * m + zeta(z, g2, g3))
    zw_omega_sum_0 = Eq(zeta(omega[1], g2, g3) + zeta(omega[3], g2, g3) - zeta(omega[1] + omega[3], g2, g3), 0)
    zw_1_2_i_pi_omega = Eq(omega[1] * zeta(omega[3], g2, g3) - omega[3] * zeta(omega[1], g2, g3), I * pi / 2)
    zw_m_n_omega = Eq(zeta(m * omega[3] + n * omega[1], g2, g3), m * zeta(omega[3], g2, g3) + n * zeta(omega[1], g2, g3))
    _emit(sigma_p_identity)
    _emit(pw_to_zw_identity)
    _emit(pw_to_zw_identity_one_sided)
    _emit(zw_dlog_sigma_identity)
    _emit(pw_to_dlog_sigma_identity_b)
    _emit(pw_addition_id)
    _emit(pwp_sigma_dbl_ratio)
    _emit(sig_scale_law)
    _emit(zw_scale_law)
    _emit(pw_scale_law)
    _emit(pwp_scale_law)
    _emit(omega1_scale_law_a)
    _emit(omega1_scale_law_b)
    _emit(omega3_scale_law_a)
    _emit(omega3_scale_law_b)
    _emit(quasi_period_sigma_b)
    _emit(sigma_O2_abt_x)
    _emit(quasi_period_zw)
    _emit(quasi_period_zw_b)
    _emit(zw_omega_sum_0)
    _emit(zw_1_2_i_pi_omega)
    _emit(zw_m_n_omega)

    # Original notebook cell 6.
    _active = []
    _sections[6] = _active
    def make_PB(S_vars, R_vars):
        _emit('\n    Create the Poisson bracket dictionary-of-dictionaries\n    for a rigid body top.\n    ')
        all_vars = S_vars + R_vars
        n = len(S_vars)
        PB = {x: {y: 0 for y in all_vars} for x in all_vars}
        for i in range(n):
            for j in range(n):
                expr = sum((LeviCivita(i, j, k) * S_vars[k] for k in range(n)))
                PB[S_vars[i]][S_vars[j]] = expr
        for i in range(n):
            for j in range(n):
                expr = sum((LeviCivita(i, j, k) * R_vars[k] for k in range(n)))
                PB[S_vars[i]][R_vars[j]] = expr
                PB[R_vars[j]][S_vars[i]] = -expr
        return PB
    
    def pois_bracket(_H, _f, _PB, _all_vars):
        _emit('\n    Compute {H, f} using a Poisson bracket dictionary PB\n    and a list of all variables.\n    ')
        expr = 0
        for _x in _all_vars:
            dH_dx = diff(_H, _x)
            for _y in all_vars:
                df_dy = diff(_f, _y)
                expr += dH_dx * df_dy * _PB[_x][_y]
        return expr.simplify()

    # Original notebook cell 7.
    _active = []
    _sections[7] = _active
    S_vars = [S(t, _j + 1) for _j in range(3)]
    R_vars = [R(t, _j + 1) for _j in range(3)]
    all_vars = S_vars + R_vars
    H_RS = Eq(H(*all_vars), Sum(alpha[j] / 2 * S(t, j) ** 2, (j, 1, 3)) + Sum(beta[j] * R(t, j), (j, 1, 3)))
    PB_SR = make_PB(S_vars, R_vars)
    eoms = [Eq(diff(_c, t), pois_bracket(H_RS.rhs.doit(), _c, PB_SR, all_vars).expand().collect(S_vars, factor)) for _c in all_vars]
    dH_RS_t = Eq(Derivative(H_RS.lhs, t), diff(H_RS.rhs.doit(), t).subs([_.args for _ in eoms]).simplify())
    _emit(H_RS)
    _emit(dH_RS_t)
    for _eom in eoms:
        _emit(_eom)

    # Original notebook cell 10.
    _active = []
    _sections[10] = _active
    lagr_top_subs = [(alpha[2], alpha[1]), (beta[1], 0), (beta[2], 0)]
    lagr_H_RS = Eq(H(*S_vars, R(t, 3)), H_RS.rhs.doit().subs(lagr_top_subs))
    lagr_eoms = [Eq(diff(_c, t), pois_bracket(lagr_H_RS.rhs.doit(), _c, PB_SR, all_vars).expand().factor()) for _c in all_vars]
    d_lagr_H_RS_t = Eq(Derivative(lagr_H_RS.rhs, t), diff(lagr_H_RS.rhs.doit(), t).subs([_.args for _ in lagr_eoms]).simplify())
    lagr_SR_z = Eq(K[1], Sum(S(t, j) * R(t, j), (j, 1, 3)))
    d_lagr_SR_z_t = Eq(Derivative(lagr_SR_z.rhs, t), diff(lagr_SR_z.rhs.doit(), t).subs([_.args for _ in lagr_eoms]).simplify())
    lagr_R_sqrd = Eq(1, Sum(R(t, j) ** 2, (j, 1, 3)))
    d_lagr_R_sqrd_t = Eq(Derivative(lagr_R_sqrd.rhs, t), diff(lagr_R_sqrd.rhs.doit(), t).subs([_.args for _ in lagr_eoms]).simplify())
    _emit(lagr_H_RS)
    _emit(lagr_SR_z)
    _emit(lagr_R_sqrd)
    for _eom in lagr_eoms:
        _emit(_eom)
    _emit(d_lagr_H_RS_t)
    _emit(d_lagr_SR_z_t)
    _emit(d_lagr_R_sqrd_t)

    # Original notebook cell 12.
    _active = []
    _sections[12] = _active
    lagr_K0 = Eq(lagr_H_RS.lhs, K[0])
    lagr_S30 = Eq(S(t, 3), S(0, 3))
    lagr_H_RS_b = lagr_H_RS.subs([lagr_K0.args, lagr_S30.args])
    _lagr_H_term = R(t, 3) * beta[3] + S(0, 3) ** 2 * alpha[3] / 2
    lagr_H_RS_b = Eq((2 * lagr_H_RS_b.rhs - 2 * _lagr_H_term).factor(), 2 * lagr_H_RS_b.lhs - 2 * _lagr_H_term)
    lagr_R_sqrd_b = Eq(R(t, 1) ** 2, solve(lagr_R_sqrd.doit(), R(t, 1) ** 2)[0])
    lagr_R3_sqrd = Eq(lagr_eoms[5].lhs ** 2, (lagr_eoms[5].rhs ** 2).expand())
    lagr_SR_z_b = Eq((alpha[1] * (lagr_SR_z.lhs - R(t, 3) * S(t, 3))) ** 2, ((alpha[1] * (lagr_SR_z.rhs - R(t, 3) * S(t, 3)).doit()) ** 2).expand())
    lagr_R3_sqrd_b = Eq(lagr_R3_sqrd.lhs, (lagr_R3_sqrd.rhs + lagr_SR_z_b.rhs - lagr_SR_z_b.lhs).expand().collect([R(t, 1), R(t, 2)], factor).subs([lagr_S30.args, lagr_H_RS_b.args, lagr_R_sqrd_b.args]).expand().collect(R(t, 3), factor))
    lagr_w_R3 = Eq(R(t, 3), c[0] + c[1] * w(t))
    lagr_w_sqrd = Eq(lagr_R3_sqrd_b.lhs.subs([lagr_w_R3.args]).doit() / c[1] ** 2, (lagr_R3_sqrd_b.rhs.subs([lagr_w_R3.args]).doit() / c[1] ** 2).expand().collect(w(t), factor))
    lagr_c_sols = [(c[0], solve(Eq(lagr_w_sqrd.rhs.coeff(w(t), 2), 0), c[0])[0]), (c[1], solve(Eq(lagr_w_sqrd.rhs.coeff(w(t), 3), 4), c[1])[0])]
    lagr_w_sqrd_b = Eq(lagr_w_sqrd.lhs, lagr_w_sqrd.rhs.subs(lagr_c_sols).expand().collect(w(t), factor))
    lagr_g2 = Eq(g2, -lagr_w_sqrd_b.rhs.coeff(w(t), 1).factor())
    lagr_g3 = Eq(g3, -lagr_w_sqrd_b.rhs.coeff(w(t), 0))
    lagr_dw_t = Eq(lagr_w_sqrd_b.lhs, lagr_w_sqrd_b.rhs.subs([(lagr_g2.rhs, lagr_g2.lhs), (lagr_g3.rhs, lagr_g3.lhs)]))
    lagr_w_wp = Eq(w(t), wp(t - t0, g2, g3))
    lagr_w_R3_b = Eq(lagr_w_R3.lhs.subs(lagr_c_sols), lagr_w_R3.rhs.subs(lagr_c_sols).expand().collect([S(0, 3), w(t)], factor))
    _lagr_wt_coeff = lagr_w_R3_b.rhs.coeff(w(t))
    lagr_R3_wp = Eq(-lagr_w_R3_b.lhs / _lagr_wt_coeff, -(lagr_w_R3_b.rhs / _lagr_wt_coeff).expand())
    lagr_R3_wp_mu0 = Eq(wp(mubar[0], g2, g3), lagr_R3_wp.rhs.subs(w(t), 0))
    lagr_R3_wp = lagr_R3_wp.subs([(lagr_R3_wp_mu0.rhs, lagr_R3_wp_mu0.lhs), lagr_w_wp.args])
    lagr_R3_wp_b = Eq(R(t, 3), solve(lagr_R3_wp, R(t, 3))[0])
    lagr_g2 = Eq(lagr_g2.lhs, lagr_g2.rhs.expand().collect(S(0, 3), factor))
    lagr_g3 = Eq(lagr_g3.lhs, lagr_g3.rhs.expand().collect(S(0, 3), factor))
    _emit(lagr_K0)
    _emit(lagr_S30)
    _emit(lagr_H_RS_b)
    _emit(lagr_R_sqrd_b)
    _emit(lagr_SR_z)
    _emit(lagr_SR_z_b)
    _emit(lagr_R3_sqrd)
    _emit(lagr_R3_sqrd_b)
    _emit(lagr_g2)
    _emit(lagr_g3)
    _emit(lagr_dw_t)
    _emit(lagr_w_wp)
    _emit(lagr_w_R3_b)
    _emit(lagr_R3_wp_mu0)
    _emit(lagr_R3_wp)
    _emit(lagr_R3_wp_b)

    # Original notebook cell 14.
    _active = []
    _sections[14] = _active
    lagr_TS1 = Eq(T(t, 1), S(t, 1) + I * S(t, 2))
    lagr_TS2 = Eq(T(t, 2), S(t, 1) - I * S(t, 2))
    lagr_ST_sols = solve([lagr_TS1, lagr_TS2], [S(t, 1), S(t, 2)])
    lagr_ST1 = Eq(S(t, 1), lagr_ST_sols[S(t, 1)])
    lagr_ST2 = Eq(S(t, 2), lagr_ST_sols[S(t, 2)])
    lagr_S_T_subs = [lagr_ST1.args, lagr_ST2.args]
    lagr_UR1 = Eq(U(t, 1), R(t, 1) - I * R(t, 2))
    lagr_UR2 = Eq(U(t, 2), R(t, 1) + I * R(t, 2))
    lagr_RU_sols = solve([lagr_UR1, lagr_UR2], [R(t, 1), R(t, 2)])
    lagr_RU1 = Eq(R(t, 1), lagr_RU_sols[R(t, 1)])
    lagr_RU2 = Eq(R(t, 2), lagr_RU_sols[R(t, 2)])
    lagr_R3_U1U2 = Eq((lagr_RU1.lhs ** 2 + lagr_RU2.lhs ** 2).subs([lagr_R_sqrd_b.args]), (lagr_RU1.rhs ** 2 + lagr_RU2.rhs ** 2).expand())
    lagr_R_U_subs = [lagr_RU1.args, lagr_RU2.args]
    lagr_RS_UT_subs = lagr_S_T_subs + lagr_R_U_subs + [lagr_S30.args]
    lagr_H_T = lagr_H_RS_b.subs(lagr_RS_UT_subs).expand()
    lagr_TU_z = Eq(lagr_SR_z.lhs, lagr_SR_z.rhs.doit().subs(lagr_RS_UT_subs).expand().collect([T(t, 1), T(t, 2)], factor))
    lagr_dT_sols = solve([_.subs(lagr_RS_UT_subs).doit() for _ in lagr_eoms[0:2] + lagr_eoms[3:5]], [diff(T(t, 1), t), diff(T(t, 2), t), diff(U(t, 1), t), diff(U(t, 2), t)])
    lagr_dT1 = Eq(diff(T(t, 1), t), lagr_dT_sols[diff(T(t, 1), t)].collect([beta[3], S(0, 3)], factor))
    lagr_dT2 = Eq(diff(T(t, 2), t), lagr_dT_sols[diff(T(t, 2), t)].collect([beta[3], S(0, 3)], factor))
    lagr_dU1 = Eq(diff(U(t, 1), t), lagr_dT_sols[diff(U(t, 1), t)].collect([beta[3], S(0, 3)], factor))
    lagr_dU2 = Eq(diff(U(t, 2), t), lagr_dT_sols[diff(U(t, 2), t)].collect([beta[3], S(0, 3)], factor))
    lagr_dT2T2 = Eq(Derivative(T(t, 1) * T(t, 2), t), Derivative(T(t, 1) * T(t, 2), t).doit().subs([lagr_dT1.args, lagr_dT2.args]).expand().collect([T(t, 1), T(t, 2)], factor))
    lagr_dU2U2 = Eq(Derivative(U(t, 1) * U(t, 2), t), Derivative(U(t, 1) * U(t, 2), t).doit().subs([lagr_dU1.args, lagr_dU2.args]).expand().factor())
    _emit(lagr_ST1)
    _emit(lagr_ST2)
    _emit(lagr_RU1)
    _emit(lagr_RU2)
    _emit(lagr_R3_U1U2)
    _emit(lagr_H_T)
    _emit(lagr_TU_z)
    _emit(lagr_dT1)
    _emit(lagr_dT2)
    _emit(lagr_dT2T2)
    _emit(lagr_dU1)
    _emit(lagr_dU2)
    _emit(lagr_dU2U2)

    # Original notebook cell 16.
    _active = []
    _sections[16] = _active
    _TU_sols_R_dR = solve([lagr_TU_z, lagr_eoms[5].subs(lagr_RS_UT_subs).expand()], [T(t, 1) * U(t, 1), T(t, 2) * U(t, 2)])
    lagr_TU1_R_dR = Eq(T(t, 1) * U(t, 1), _TU_sols_R_dR[T(t, 1) * U(t, 1)])
    lagr_TU2_R_dR = Eq(T(t, 2) * U(t, 2), _TU_sols_R_dR[T(t, 2) * U(t, 2)])
    lagr_wp_TU = lagr_TU_z.subs([(lagr_H_T.lhs / alpha[1], lagr_H_T.rhs / alpha[1]), lagr_R3_wp_b.args]).doit()
    lagr_wpp_TU = lagr_dT2T2.subs([(lagr_H_T.lhs / alpha[1], lagr_H_T.rhs / alpha[1]), lagr_R3_wp_b.args]).doit().replace(Derivative(wp(wild, g2, g3), wild), wpp(wild, g2, g3)).doit()
    lagr_TU_wp_sols = solve([lagr_wp_TU, lagr_wpp_TU], [T(t, 1) * U(t, 1), T(t, 2) * U(t, 2)])
    lagr_TU1_wp_wpp = Eq(T(t, 1) * U(t, 1), lagr_TU_wp_sols[T(t, 1) * U(t, 1)])
    lagr_TU2_wp_wpp = Eq(T(t, 2) * U(t, 2), lagr_TU_wp_sols[T(t, 2) * U(t, 2)])
    lagr_T1T2_wp = lagr_H_T.subs([lagr_R3_wp_b.args])
    lagr_U1_over_T2_wp = Eq(alpha[1] * lagr_TU1_wp_wpp.lhs / lagr_T1T2_wp.lhs, apart((alpha[1] * lagr_TU1_wp_wpp.rhs / lagr_T1T2_wp.rhs).subs([lagr_R3_wp_mu0.args]).expand().collect(wpp(t - t0, g2, g3), simplify), wp(t - t0, g2, g3)))
    lagr_U2_over_T1_wp = Eq(alpha[1] * lagr_TU2_wp_wpp.lhs / lagr_T1T2_wp.lhs, apart((alpha[1] * lagr_TU2_wp_wpp.rhs / lagr_T1T2_wp.rhs).subs([lagr_R3_wp_mu0.args]).expand().collect(wpp(t - t0, g2, g3), simplify), wp(t - t0, g2, g3)))
    _wp_denom = fraction(lagr_U1_over_T2_wp.rhs.args[1])[1].factor()
    lagr_wp_mu_1 = Eq(-_wp_denom.expand().coeff(wp(t - t0, g2, g3)) * (wp(mubar[1], g2, g3) - wp(t - t0, g2, g3)), _wp_denom)
    lagr_wp_mu_1 = Eq(wp(mubar[1], g2, g3), solve(lagr_wp_mu_1, wp(mubar[1], g2, g3))[0].expand().collect(S(0, 3), factor))
    lagr_wpp_sqrd_mu_1 = Eq(lagr_dw_t.lhs.subs([lagr_w_wp.args, (t, t0 + mubar[1])]).doit().subs([(diff(wp(mubar[1], g2, g3), mubar[1]) ** 2, wpp(mubar[1], g2, g3) ** 2)]), lagr_dw_t.rhs.subs([lagr_w_wp.args, (t, t0 + mubar[1]), lagr_wp_mu_1.args, lagr_g2.args, lagr_g3.args]).expand().factor())
    lagr_K0_wpp_mu_1 = Eq(K[0], solve(lagr_wp_mu_1, K[0])[0])
    lagr_K1_wpp_mu_1 = Eq(K[1], solve(lagr_wpp_sqrd_mu_1, K[1])[0])
    lagr_wpp_mu_1 = Eq(wpp(mubar[1], g2, g3), solve(lagr_K1_wpp_mu_1, wpp(mubar[1], g2, g3))[0])
    lagr_wp_mu_1_mu_0 = lagr_wp_mu_1.subs([(K[0], solve(lagr_R3_wp_mu0, K[0])[0])]).simplify()
    lagr_S30_cubed = Eq(S(0, 3) ** 3, solve(Eq(S(0, 3) * lagr_wp_mu_1_mu_0.lhs, (S(0, 3) * lagr_wp_mu_1_mu_0.rhs).expand()), S(0, 3) ** 3)[0])
    lagr_TU1_wp_mu_1 = Eq(lagr_TU1_wp_wpp.lhs, lagr_TU1_wp_wpp.rhs.subs([lagr_K1_wpp_mu_1.args, lagr_K0_wpp_mu_1.args]).simplify().subs([lagr_S30_cubed.args]).expand().collect([S(0, 3)], factor))
    lagr_TU2_wp_mu_1 = Eq(lagr_TU2_wp_wpp.lhs, lagr_TU2_wp_wpp.rhs.subs([lagr_K1_wpp_mu_1.args, lagr_K0_wpp_mu_1.args]).simplify().subs([lagr_S30_cubed.args]).expand().collect([S(0, 3)], factor))
    lagr_T1T2_wp_mu_1 = Eq(lagr_T1T2_wp.lhs, lagr_T1T2_wp.rhs.subs([lagr_K1_wpp_mu_1.args, lagr_K0_wpp_mu_1.args]).simplify().subs([(wp(mubar[0], g2, g3), solve(lagr_wp_mu_1_mu_0, wp(mubar[0], g2, g3))[0])]).factor())
    lagr_U1_over_T2_wp_mu_1 = Eq(lagr_U1_over_T2_wp.lhs, apart(lagr_U1_over_T2_wp.rhs.subs([lagr_K1_wpp_mu_1.args, lagr_K0_wpp_mu_1.args]).simplify(), wp(t - t0, g2, g3)))
    lagr_U2_over_T1_wp_mu_1 = Eq(lagr_U2_over_T1_wp.lhs, apart(lagr_U2_over_T1_wp.rhs.subs([lagr_K1_wpp_mu_1.args, lagr_K0_wpp_mu_1.args]).simplify(), wp(t - t0, g2, g3)))
    lagr_U_over_T_wp_subs = [lagr_U1_over_T2_wp_mu_1.args, lagr_U2_over_T1_wp_mu_1.args]
    _emit(lagr_wpp_TU)
    _emit(lagr_wp_mu_1)
    _emit(lagr_wpp_mu_1)
    _emit(lagr_wp_mu_1_mu_0)
    _emit(lagr_TU1_R_dR)
    _emit(lagr_TU2_R_dR)
    _emit(lagr_TU1_wp_mu_1)
    _emit(lagr_TU2_wp_mu_1)
    _emit(lagr_T1T2_wp_mu_1)
    _emit(lagr_U1_over_T2_wp_mu_1)
    _emit(lagr_U2_over_T1_wp_mu_1)

    # Original notebook cell 18.
    _active = []
    _sections[18] = _active
    lagr_dlogT1 = Eq(lagr_dT1.lhs / T(t, 1), (lagr_dT1.rhs / T(t, 1)).expand())
    lagr_dlogT2 = Eq(lagr_dT2.lhs / T(t, 2), (lagr_dT2.rhs / T(t, 2)).expand())
    lagr_dlogT1_b = Eq(lagr_dlogT1.lhs, apart(lagr_dlogT1.rhs.subs(lagr_U_over_T_wp_subs).expand().collect(wpp(t - t0, g2, g3), factor), wp(t - t0, g2, g3)).expand().collect(S(0, 3), factor))
    lagr_dlogT2_b = Eq(lagr_dlogT2.lhs, apart(lagr_dlogT2.rhs.subs(lagr_U_over_T_wp_subs).expand().collect(wpp(t - t0, g2, g3), factor), wp(t - t0, g2, g3)).expand().collect(S(0, 3), factor))
    lagr_wp_wpp_zeta_subs = [(wpp(t - t0, g2, g3), solve(pw_to_zw_identity_one_sided.subs([(z, t - t0), (x, mubar[1])]), wpp(t - t0, g2, g3))[0]), (wpp(mubar[1], g2, g3), solve(pw_to_zw_identity_one_sided.subs([(z, mubar[1]), (x, t - t0)]), wpp(mubar[1], g2, g3))[0]), (zeta(-t + t0 + mubar[1], g2, g3), -zeta(t - t0 - mubar[1], g2, g3))]
    lagr_dlogT1_zeta = Eq(lagr_dlogT1_b.lhs, lagr_dlogT1_b.rhs.subs(lagr_wp_wpp_zeta_subs).expand().collect(S(0, 3), factor))
    lagr_dlogT2_zeta = Eq(lagr_dlogT2_b.lhs, lagr_dlogT2_b.rhs.subs(lagr_wp_wpp_zeta_subs).expand().collect(S(0, 3), factor))
    lagr_wp_wpp_sigma_subs = [zw_dlog_sigma_identity.subs([(z, t), (x, t0)]).args, zw_dlog_sigma_identity.subs([(z, t), (x, t0 - mubar[1])]).args, zw_dlog_sigma_identity.subs([(z, t), (x, t0 + mubar[1])]).args]
    lagr_dlogT1_sigma = Eq(lagr_dlogT1_b.lhs, lagr_dlogT1_b.rhs.subs(lagr_wp_wpp_zeta_subs).expand().collect(S(0, 3), factor).subs(lagr_wp_wpp_sigma_subs))
    lagr_dlogT2_sigma = Eq(lagr_dlogT2_b.lhs, lagr_dlogT2_b.rhs.subs(lagr_wp_wpp_zeta_subs).expand().collect(S(0, 3), factor).subs(lagr_wp_wpp_sigma_subs))
    lagr_dlogT1_sigma = Eq(Integral(lagr_dlogT1_sigma.lhs, t).doit(), Integral(lagr_dlogT1_sigma.rhs, t).doit())
    lagr_dlogT2_sigma = Eq(Integral(lagr_dlogT2_sigma.lhs, t).doit(), Integral(lagr_dlogT2_sigma.rhs, t).doit())
    lagr_dlogT1_sigma = Eq(T(t, 1), solve(lagr_dlogT1_sigma, T(t, 1))[0] * xi[1] * xi[2])
    lagr_dlogT2_sigma = Eq(T(t, 2), solve(lagr_dlogT2_sigma, T(t, 2))[0] * xi[1] / xi[2])
    lagr_xi_1 = Eq(xi[1], solve(lagr_H_T.subs([lagr_dlogT1_sigma.args, lagr_dlogT2_sigma.args, lagr_R3_wp_b.args, lagr_K0_wpp_mu_1.args, (S(0, 3) ** 2, solve(lagr_wp_mu_1_mu_0, S(0, 3) ** 2)[0]), sigma_p_identity.subs([(x, t - t0), (y, mubar[1])]).args]).simplify().subs([sigma_p_identity.subs([(x, t - t0), (y, mubar[1])]).args]), xi[1])[1])
    lagr_dlogT1_sigma = lagr_dlogT1_sigma.subs([lagr_xi_1.args])
    lagr_dlogT2_sigma = lagr_dlogT2_sigma.subs([lagr_xi_1.args])
    _emit(lagr_dlogT1)
    _emit(lagr_dlogT2)
    _emit(lagr_dlogT1_b)
    _emit(lagr_dlogT2_b)
    _emit(lagr_dlogT1_zeta)
    _emit(lagr_dlogT2_zeta)
    _emit(lagr_dlogT1_sigma)
    _emit(lagr_dlogT2_sigma)

    # Original notebook cell 20.
    _active = []
    _sections[20] = _active
    lagr_dlog_U1 = Eq(lagr_dU1.lhs / U(t, 1), (lagr_dU1.rhs / U(t, 1)).expand())
    lagr_dlog_U2 = Eq(lagr_dU2.lhs / U(t, 2), (lagr_dU2.rhs / U(t, 2)).expand())
    lagr_U1U2_apart_R3 = Eq(1 / lagr_R3_U1U2.rhs, apart(1 / lagr_R3_U1U2.lhs, R(t, 3)))
    lagr_dlog_U1_b = Eq(lagr_dlog_U1.lhs, sum((apart(_, R(t, 3)) for _ in lagr_dlog_U1.rhs.subs([(T(t, 2) / U(t, 1), T(t, 2) * U(t, 2) * (1 / (U(t, 1) * U(t, 2))).subs([lagr_U1U2_apart_R3.args]))]).expand().args)))
    lagr_dlog_U2_b = Eq(lagr_dlog_U2.lhs, sum((apart(_, R(t, 3)) for _ in lagr_dlog_U2.rhs.subs([(T(t, 1) / U(t, 2), T(t, 1) * U(t, 1) * (1 / (U(t, 1) * U(t, 2))).subs([lagr_U1U2_apart_R3.args]))]).expand().args)))
    _lagr_RTU_wp_wpp_subs = [lagr_R3_wp_b.args, lagr_TU1_wp_mu_1.args, lagr_TU2_wp_mu_1.args]
    _lagr_RTU_wp_wpp_subs_b = [lagr_R3_wp_mu0.args, lagr_wp_mu_1.args, lagr_wpp_mu_1.args]
    lagr_dlog_U1_wp_wpp = Eq(lagr_dlog_U1_b.lhs, sum((_.simplify() for _ in sum((apart(_, wp(t - t0, g2, g3)) for _ in lagr_dlog_U1_b.rhs.subs(_lagr_RTU_wp_wpp_subs).args)).subs(_lagr_RTU_wp_wpp_subs_b).args)))
    lagr_dlog_U2_wp_wpp = Eq(lagr_dlog_U2_b.lhs, sum((_.simplify() for _ in sum((apart(_, wp(t - t0, g2, g3)) for _ in lagr_dlog_U2_b.rhs.subs(_lagr_RTU_wp_wpp_subs).args)).subs(_lagr_RTU_wp_wpp_subs_b).args)))
    lagr_mu2_mu0 = Eq(wp(mubar[2], g2, g3), wp(mubar[0], g2, g3) + alpha[1] * beta[3] / 2)
    lagr_mu3_mu0 = Eq(wp(mubar[3], g2, g3), wp(mubar[0], g2, g3) - alpha[1] * beta[3] / 2)
    lagr_wp_mu2 = lagr_mu2_mu0.subs([lagr_R3_wp_mu0.args])
    lagr_wp_mu3 = lagr_mu3_mu0.subs([lagr_R3_wp_mu0.args])
    lagr_wpp_mu2_sqrd = Eq(wpp(mubar[2], g2, g3) ** 2, (4 * wp(mubar[2], g2, g3) ** 3 - g2 * wp(mubar[2], g2, g3) - g3).subs([lagr_wp_mu2.args, lagr_g2.args, lagr_g3.args]).expand().factor())
    lagr_wpp_mu3_sqrd = Eq(wpp(mubar[3], g2, g3) ** 2, (4 * wp(mubar[3], g2, g3) ** 3 - g2 * wp(mubar[3], g2, g3) - g3).subs([lagr_wp_mu3.args, lagr_g2.args, lagr_g3.args]).expand().factor())
    lagr_wpp_mu2 = Eq(wpp(mubar[2], g2, g3), solve(lagr_wpp_mu2_sqrd, wpp(mubar[2], g2, g3))[0])
    lagr_wpp_mu3 = Eq(wpp(mubar[3], g2, g3), solve(lagr_wpp_mu3_sqrd, wpp(mubar[3], g2, g3))[1])
    lagr_wp_wpp_mu2_mu3_subs = [(-12 * (lagr_wp_mu2.rhs - wp(t - t0, g2, g3)), -12 * (lagr_wp_mu2.lhs - wp(t - t0, g2, g3))), (-12 * (lagr_wp_mu3.rhs - wp(t - t0, g2, g3)), -12 * (lagr_wp_mu3.lhs - wp(t - t0, g2, g3))), (-2 * (lagr_wpp_mu2.rhs - wpp(t - t0, g2, g3)).expand(), -2 * (lagr_wpp_mu2.lhs - wpp(t - t0, g2, g3))), (-2 * (lagr_wpp_mu3.rhs - wpp(t - t0, g2, g3)).expand(), -2 * (lagr_wpp_mu3.lhs - wpp(t - t0, g2, g3))), (-2 * (lagr_wpp_mu2.rhs + wpp(t - t0, g2, g3)).expand(), -2 * (lagr_wpp_mu2.lhs + wpp(t - t0, g2, g3))), (-2 * (lagr_wpp_mu3.rhs + wpp(t - t0, g2, g3)).expand(), -2 * (lagr_wpp_mu3.lhs + wpp(t - t0, g2, g3)))]
    lagr_dlog_U1_wp_wpp = Eq(lagr_dlog_U1_wp_wpp.lhs, sum((_.factor() for _ in lagr_dlog_U1_wp_wpp.rhs.subs(lagr_wp_wpp_mu2_mu3_subs).collect(S(0, 3)).args)))
    lagr_dlog_U2_wp_wpp = Eq(lagr_dlog_U2_wp_wpp.lhs, sum((_.factor() for _ in lagr_dlog_U2_wp_wpp.rhs.subs(lagr_wp_wpp_mu2_mu3_subs).collect(S(0, 3)).args)))
    lagr_wp_wpp_zeta_subs_U = [pw_to_zw_identity.subs([(z, mubar[2]), (x, t - t0)]), pw_to_zw_identity.subs([(z, mubar[3]), (x, t - t0)]), pw_to_zw_identity.subs([(z, -mubar[2]), (x, t - t0), (wpp(-mubar[2], g2, g3), -wpp(mubar[2], g2, g3)), (wp(-mubar[2], g2, g3), wp(mubar[2], g2, g3))]), pw_to_zw_identity.subs([(z, -mubar[3]), (x, t - t0), (wpp(-mubar[3], g2, g3), -wpp(mubar[3], g2, g3)), (wp(-mubar[3], g2, g3), wp(mubar[3], g2, g3))]), Eq(zeta(-t + t0 + mubar[2], g2, g3), -zeta(t - t0 - mubar[2], g2, g3)), Eq(zeta(-t + t0 + mubar[3], g2, g3), -zeta(t - t0 - mubar[3], g2, g3)), Eq(zeta(-mubar[2], g2, g3), -zeta(mubar[2], g2, g3)), Eq(zeta(-mubar[3], g2, g3), -zeta(mubar[3], g2, g3))]
    lagr_wp_wpp_zeta_subs_U = [(_.lhs.expand(), _.rhs.expand()) for _ in lagr_wp_wpp_zeta_subs_U]
    lagr_dlogU1_zeta = Eq(lagr_dlog_U1_wp_wpp.lhs, lagr_dlog_U1_wp_wpp.rhs.expand().subs(lagr_wp_wpp_zeta_subs_U).collect(S(0, 3), factor))
    lagr_dlogU2_zeta = Eq(lagr_dlog_U2_wp_wpp.lhs, lagr_dlog_U2_wp_wpp.rhs.expand().subs(lagr_wp_wpp_zeta_subs_U).collect(S(0, 3), factor))
    lagr_wp_wpp_sigma_subs_U = [zw_dlog_sigma_identity.subs([(z, t), (x, t0)]).args, zw_dlog_sigma_identity.subs([(z, t), (x, t0 - mubar[2])]).args, zw_dlog_sigma_identity.subs([(z, t), (x, t0 + mubar[2])]).args, zw_dlog_sigma_identity.subs([(z, t), (x, t0 - mubar[3])]).args, zw_dlog_sigma_identity.subs([(z, t), (x, t0 + mubar[3])]).args]
    lagr_dlogU1_sigma = Eq(lagr_dlogU1_zeta.lhs, lagr_dlogU1_zeta.rhs.subs(lagr_wp_wpp_sigma_subs_U).expand().collect(S(0, 3), factor).subs(lagr_wp_wpp_sigma_subs_U))
    lagr_dlogU2_sigma = Eq(lagr_dlogU2_zeta.lhs, lagr_dlogU2_zeta.rhs.subs(lagr_wp_wpp_sigma_subs_U).expand().collect(S(0, 3), factor).subs(lagr_wp_wpp_sigma_subs_U))
    lagr_dlogU1_sigma = Eq(Integral(lagr_dlogU1_sigma.lhs, t).doit(), Integral(lagr_dlogU1_sigma.rhs, t).doit())
    lagr_dlogU2_sigma = Eq(Integral(lagr_dlogU2_sigma.lhs, t).doit(), Integral(lagr_dlogU2_sigma.rhs, t).doit())
    lagr_dlogU1_sigma = Eq(U(t, 1), solve(lagr_dlogU1_sigma, U(t, 1))[0] * xi[3] * xi[4])
    lagr_dlogU2_sigma = Eq(U(t, 2), solve(lagr_dlogU2_sigma, U(t, 2))[0] * xi[3] / xi[4])
    lagr_xi_3 = Eq(xi[3], solve(Eq(lagr_R3_U1U2.lhs.subs([lagr_R3_wp_b.args]).expand().factor().subs([((2 * lagr_mu2_mu0.rhs).expand(), 2 * lagr_mu2_mu0.lhs), ((2 * lagr_mu3_mu0.rhs).expand(), 2 * lagr_mu3_mu0.lhs)]).factor().subs([sigma_p_identity.subs([(x, t - t0), (y, mubar[2])]).args, sigma_p_identity.subs([(x, t - t0), (y, mubar[3])]).args]), lagr_R3_U1U2.rhs.subs([lagr_dlogU1_sigma.args, lagr_dlogU2_sigma.args]).simplify()), xi[3])[1])
    lagr_dlogU1_sigma = lagr_dlogU1_sigma.subs([lagr_xi_3.args])
    lagr_dlogU2_sigma = lagr_dlogU2_sigma.subs([lagr_xi_3.args])
    _emit(lagr_dlog_U1)
    _emit(lagr_dlog_U2)
    _emit(lagr_dlog_U1_b)
    _emit(lagr_dlog_U2_b)
    _emit(lagr_wp_mu2)
    _emit(lagr_wp_mu3)
    _emit(lagr_wpp_mu2)
    _emit(lagr_wpp_mu3)
    _emit(lagr_dlog_U1_wp_wpp)
    _emit(lagr_dlog_U2_wp_wpp)
    _emit(lagr_dlogU1_zeta)
    _emit(lagr_dlogU2_zeta)
    _emit(lagr_dlogU1_sigma)
    _emit(lagr_dlogU2_sigma)

    # Original notebook cell 22.
    _active = []
    _sections[22] = _active
    TU_sigma_subs = [lagr_dlogT1_sigma.args, lagr_dlogT2_sigma.args, lagr_dlogU1_sigma.args, lagr_dlogU2_sigma.args]
    lagr_TU1_wp_FS = Eq((lagr_TU1_wp_mu_1.lhs.subs(TU_sigma_subs) * (alpha[1] ** 2 * beta[3]) / 2).expand().collect(S(0, 3), simplify), (lagr_TU1_wp_mu_1.rhs.subs(TU_sigma_subs) * (alpha[1] ** 2 * beta[3]) / 2).expand().collect(S(0, 3), simplify))
    lagr_TU2_wp_FS = Eq((lagr_TU2_wp_mu_1.lhs.subs(TU_sigma_subs) * (alpha[1] ** 2 * beta[3]) / 2).expand().collect(S(0, 3), simplify), (lagr_TU2_wp_mu_1.rhs.subs(TU_sigma_subs) * (alpha[1] ** 2 * beta[3]) / 2).expand().collect(S(0, 3), simplify))
    _sigma_t_t0_lim = Eq((pwp_sigma_dbl_ratio.lhs * sigma(z, g2, g3) ** 3).subs(z, t - t0), (pwp_sigma_dbl_ratio.rhs * sigma(z, g2, g3) ** 3).subs(z, t - t0))
    _sigma_t_t0_lim = Eq(_sigma_t_t0_lim.lhs.subs(t, t0), _sigma_t_t0_lim.rhs.subs([(sigma(2 * t - 2 * t0, g2, g3), 2 * t - 2 * t0), (sigma(t - t0, g2, g3), t - t0)]).factor().subs(t, t0))
    _xi_24 = Eq((lagr_TU1_wp_FS.lhs * sigma(t - t0, g2, g3) ** 3).subs([(t, t0), (sigma(-mubar[1], g2, g3), -sigma(mubar[1], g2, g3)), (sigma(-mubar[2], g2, g3), -sigma(mubar[2], g2, g3)), (sigma(-mubar[3], g2, g3), -sigma(mubar[3], g2, g3))]).simplify(), (lagr_TU1_wp_FS.rhs * sigma(t - t0, g2, g3) ** 3).expand().subs([(t, t0), _sigma_t_t0_lim.args, (sigma(0, g2, g3) ** 3, 0)]))
    lagr_eps_24 = Eq(xi[2] * xi[4], solve(_xi_24, xi[2] * xi[4])[0])
    lagr_TU1_wp_FS = lagr_TU1_wp_FS.subs([lagr_eps_24.args, (t, t + t0)]).simplify()
    lagr_TU2_wp_FS = lagr_TU2_wp_FS.subs([lagr_eps_24.args, (t, t + t0)]).simplify()
    wp_wpp_muj_reflections = [(wp(-mubar[1], g2, g3), wp(mubar[1], g2, g3)), (wp(-mubar[2], g2, g3), wp(mubar[2], g2, g3)), (wp(-mubar[3], g2, g3), wp(mubar[3], g2, g3)), (wpp(-mubar[1], g2, g3), -wpp(mubar[1], g2, g3)), (wpp(-mubar[2], g2, g3), -wpp(mubar[2], g2, g3)), (wpp(-mubar[3], g2, g3), -wpp(mubar[3], g2, g3))]
    lagr_TU1_wp_FS_at_mu1 = lagr_TU1_wp_FS.subs([(t, mubar[1]), (sigma(0, g2, g3), 0)])
    lagr_TU1_wp_FS_at_mu2 = lagr_TU1_wp_FS.subs([(t, mubar[2]), (sigma(0, g2, g3), 0)])
    lagr_TU1_wp_FS_at_mu3 = lagr_TU1_wp_FS.subs([(t, mubar[3]), (sigma(0, g2, g3), 0)])
    lagr_TU2_wp_FS_at_min_mu1 = lagr_TU2_wp_FS.subs([(t, -mubar[1]), (sigma(0, g2, g3), 0)] + wp_wpp_muj_reflections)
    lagr_TU2_wp_FS_at_min_mu2 = lagr_TU2_wp_FS.subs([(t, -mubar[2]), (sigma(0, g2, g3), 0)] + wp_wpp_muj_reflections)
    lagr_TU2_wp_FS_at_min_mu3 = lagr_TU2_wp_FS.subs([(t, -mubar[3]), (sigma(0, g2, g3), 0)] + wp_wpp_muj_reflections)
    wp_mu_j_sum = Eq(Sum(wp(t, g2, g3) - wp(mubar[j], g2, g3), (j, 1, 3)).doit(), Sum(wp(t, g2, g3) - wp(mubar[j], g2, g3), (j, 1, 3)))
    wpp_mu_j_sum = Eq(Sum(wpp(t, g2, g3) - wpp(mubar[j], g2, g3), (j, 1, 3)).doit(), Sum(wpp(t, g2, g3) - wpp(mubar[j], g2, g3), (j, 1, 3)))
    wpp_mu_j_sum_b = Eq(Sum(wpp(t, g2, g3) + wpp(mubar[j], g2, g3), (j, 1, 3)).doit(), Sum(wpp(t, g2, g3) + wpp(mubar[j], g2, g3), (j, 1, 3)))
    wpp_mu_j_sum_c = Eq(Sum(wpp(mubar[j], g2, g3), (j, 1, 3)).doit(), Sum(wpp(mubar[j], g2, g3), (j, 1, 3)))
    lagr_TU1_wp_FS_sym = Eq((I * lagr_TU1_wp_FS.lhs - I * lagr_TU1_wp_FS_at_mu2.lhs / 3 - I * lagr_TU1_wp_FS_at_mu3.lhs / 3).expand().collect(S(0, 3), factor).subs([wp_mu_j_sum.args, wpp_mu_j_sum.args]), I * lagr_TU1_wp_FS.rhs - I * lagr_TU1_wp_FS_at_mu2.rhs / 3 - I * lagr_TU1_wp_FS_at_mu3.rhs / 3)
    lagr_TU2_wp_FS_sym = Eq((I * lagr_TU2_wp_FS.lhs - I * lagr_TU2_wp_FS_at_min_mu2.lhs / 3 - I * lagr_TU2_wp_FS_at_min_mu3.lhs / 3).expand().collect(S(0, 3), factor).subs([wp_mu_j_sum.args, wpp_mu_j_sum_b.args]), I * lagr_TU2_wp_FS.rhs - I * lagr_TU2_wp_FS_at_min_mu2.rhs / 3 - I * lagr_TU2_wp_FS_at_min_mu3.rhs / 3)
    lagr_wp_FS_sym_1 = Eq((lagr_TU1_wp_FS_sym.lhs + lagr_TU2_wp_FS_sym.lhs).doit().expand().collect(S(0, 3), factor).subs([wp_mu_j_sum.args, wpp_mu_j_sum_c.args]), lagr_TU1_wp_FS_sym.rhs + lagr_TU2_wp_FS_sym.rhs)
    lagr_wp_FS_sym_2 = Eq((lagr_TU1_wp_FS_sym.lhs - lagr_TU2_wp_FS_sym.lhs).doit().expand().collect(S(0, 3), factor).subs([wp_mu_j_sum.args, wpp_mu_j_sum_c.args]), lagr_TU1_wp_FS_sym.rhs - lagr_TU2_wp_FS_sym.rhs)
    _emit(lagr_TU1_R_dR)
    _emit(lagr_TU2_R_dR)
    _emit(lagr_eps_24)
    _emit(lagr_TU1_wp_FS)
    _emit(lagr_TU2_wp_FS)
    _emit(lagr_TU1_wp_FS_at_mu1)
    _emit(lagr_TU1_wp_FS_at_mu3)
    _emit(lagr_TU1_wp_FS_at_mu3)
    pass
    _emit(lagr_TU1_wp_FS_sym)
    pass
    _emit(lagr_TU2_wp_FS_sym)
    pass
    _emit(lagr_wp_FS_sym_1)
    pass
    _emit(lagr_wp_FS_sym_2)

    # Original notebook cell 25.
    _active = []
    _sections[25] = _active
    omega_shift_nm = 2 * m * omega[3] + 2 * n * omega[1]
    t_shift = (t, t + omega_shift_nm)
    lagr_TU1_wp_FS_shifted = Eq(1, (lagr_TU1_wp_FS.rhs.subs([t_shift, quasi_period_sigma_b.subs(z, t).args, quasi_period_sigma_b.subs(z, t - mubar[1]).args, quasi_period_sigma_b.subs(z, t - mubar[2]).args, quasi_period_sigma_b.subs(z, t - mubar[3]).args]) / lagr_TU1_wp_FS.rhs).simplify())
    lagr_TU1_wp_FS_shifted_arg = Eq(lagr_TU1_wp_FS_shifted.rhs.args[0].expand().collect([S(0, 3), zeta(mubar[1], g2, g3), zeta(mubar[2], g2, g3), zeta(mubar[3], g2, g3)], factor), 2 * pi * I * SomeInteger(n, m))
    lagr_mu1_mu2_mu3_n0m1 = lagr_TU1_wp_FS_shifted_arg.subs([(n, 0), (m, 1)])
    lagr_mu1_mu2_mu3_n1m0 = lagr_TU1_wp_FS_shifted_arg.subs([(n, 1), (m, 0)])
    lagr_mu_sum = Eq(-(lagr_mu1_mu2_mu3_n0m1.lhs * omega[1] - lagr_mu1_mu2_mu3_n1m0.lhs * omega[3]).expand().factor().subs([zw_1_2_i_pi_omega.args]) / (I * pi), -(lagr_mu1_mu2_mu3_n0m1.rhs * omega[1] - lagr_mu1_mu2_mu3_n1m0.rhs * omega[3]).expand().factor() / (I * pi))
    lagr_zeta_mu123 = Eq(zeta(lagr_mu_sum.lhs, g2, g3), zeta(lagr_mu_sum.rhs, g2, g3).subs([zw_m_n_omega.subs([(n, -2 * SomeInteger(0, 1)), (m, 2 * SomeInteger(1, 0))]).args]))
    _some_int_sols = solve([lagr_mu_sum, lagr_zeta_mu123], [SomeInteger(1, 0), SomeInteger(0, 1)])
    _some_int_1_0 = Eq(SomeInteger(1, 0), _some_int_sols[SomeInteger(1, 0)].simplify())
    _some_int_0_1 = Eq(SomeInteger(0, 1), _some_int_sols[SomeInteger(0, 1)].simplify())
    lagr_some_int_0_1_1_0 = Eq((lagr_mu1_mu2_mu3_n0m1.lhs * omega[1] + lagr_mu1_mu2_mu3_n1m0.lhs * omega[3]).subs(mubar[1] + mubar[2] + mubar[3], x).expand().collect(x, factor).subs(x, mubar[1] + mubar[2] + mubar[3]), lagr_mu1_mu2_mu3_n0m1.rhs * omega[1] + lagr_mu1_mu2_mu3_n1m0.rhs * omega[3])
    lagr_S03_zeta_mu123 = Eq(I * S(0, 3) * alpha[1] / 2, I * solve(lagr_some_int_0_1_1_0.subs([_some_int_1_0.args, _some_int_0_1.args, zw_1_2_i_pi_omega.args]), S(0, 3) * alpha[1])[0] / 2)
    _emit(lagr_mu1_mu2_mu3_n0m1)
    _emit(lagr_mu1_mu2_mu3_n1m0)
    _emit(lagr_mu_sum)
    _emit(lagr_zeta_mu123)
    _emit(lagr_S03_zeta_mu123)

    # Original notebook cell 26.
    _active = []
    _sections[26] = _active
    lagr_FS_Ham = Eq((lagr_TU1_wp_FS.lhs / 2 - lagr_TU2_wp_FS.lhs / 2).expand().collect(S(0, 3), factor), lagr_TU1_wp_FS.rhs / 2 - lagr_TU2_wp_FS.rhs / 2)
    lagr_S03_lim_check = Eq((t ** 2 * lagr_FS_Ham.lhs.subs(wp(t, g2, g3), 1 / t ** 2)).expand().limit(t, 0), (t ** 2 * lagr_FS_Ham.rhs.subs([sigma_O2_abt_x.subs([(x, mubar[1]), (z, t)]).args, sigma_O2_abt_x.subs([(x, mubar[2]), (z, t)]).args, sigma_O2_abt_x.subs([(x, mubar[3]), (z, t)]).args, sigma_O2_abt_x.subs([(x, -mubar[1]), (z, t)]).args, sigma_O2_abt_x.subs([(x, -mubar[2]), (z, t)]).args, sigma_O2_abt_x.subs([(x, -mubar[3]), (z, t)]).args, (sigma(t, g2, g3) ** 3, t ** 3), (sigma(-mubar[1], g2, g3), -sigma(mubar[1], g2, g3)), (sigma(-mubar[2], g2, g3), -sigma(mubar[2], g2, g3)), (sigma(-mubar[3], g2, g3), -sigma(mubar[3], g2, g3)), (zeta(-mubar[1], g2, g3), -zeta(mubar[1], g2, g3)), (zeta(-mubar[2], g2, g3), -zeta(mubar[2], g2, g3)), (zeta(-mubar[3], g2, g3), -zeta(mubar[3], g2, g3))])).expand().limit(t, 0))
    if not lagr_S03_lim_check:
        raise
    _emit(lagr_FS_Ham)

    # Original notebook cell 27.
    _active = []
    _sections[27] = _active
    lagr_mu_1_mu2_mu3_wp = Eq(lagr_wp_mu2.lhs + lagr_wp_mu3.lhs + lagr_wp_mu_1.lhs, (lagr_wp_mu2.rhs + lagr_wp_mu3.rhs + lagr_wp_mu_1.rhs).expand())
    lagr_mu2_mu3_mu0_wp = Eq(lagr_mu2_mu0.lhs + lagr_mu3_mu0.lhs, (lagr_mu2_mu0.rhs + lagr_mu3_mu0.rhs).expand())
    _emit(lagr_R3_wp_mu0)
    _emit(lagr_wp_mu_1)
    _emit(lagr_wp_mu2)
    _emit(lagr_wp_mu3)
    _emit(lagr_mu_1_mu2_mu3_wp)
    _emit(lagr_mu2_mu3_mu0_wp)

    # Original notebook cell 28.
    _active = []
    _sections[28] = _active
    _emit(lagr_wpp_mu_1)
    _emit(lagr_wpp_mu2)
    _emit(lagr_wpp_mu3)
    lagr_mu1_mu2_mu3_wpp = Eq(lagr_wpp_mu_1.lhs + lagr_wpp_mu2.lhs + lagr_wpp_mu3.lhs, (lagr_wpp_mu_1.rhs + lagr_wpp_mu2.rhs + lagr_wpp_mu3.rhs).expand())
    _emit(lagr_mu1_mu2_mu3_wpp)

    # Original notebook cell 29.
    _active = []
    _sections[29] = _active
    _emit(Eq((lagr_wpp_mu2.lhs - lagr_wpp_mu3.lhs) / (lagr_wp_mu2.lhs - lagr_wp_mu3.lhs), ((lagr_wpp_mu2.rhs - lagr_wpp_mu3.rhs) / (lagr_wp_mu2.rhs - lagr_wp_mu3.rhs)).simplify()))
    _emit(Eq((lagr_wpp_mu_1.lhs - lagr_wpp_mu3.lhs) / (lagr_wp_mu_1.lhs - lagr_wp_mu3.lhs), ((lagr_wpp_mu_1.rhs - lagr_wpp_mu3.rhs) / (lagr_wp_mu_1.rhs - lagr_wp_mu3.rhs)).simplify()))
    _emit(Eq((lagr_wpp_mu_1.lhs - lagr_wpp_mu2.lhs) / (lagr_wp_mu_1.lhs - lagr_wp_mu2.lhs), ((lagr_wpp_mu_1.rhs - lagr_wpp_mu2.rhs) / (lagr_wp_mu_1.rhs - lagr_wp_mu2.rhs)).simplify()))
    _emit(Eq((lagr_wpp_mu2.lhs + lagr_wpp_mu3.lhs) / (lagr_wp_mu2.lhs - lagr_wp_mu3.lhs), ((lagr_wpp_mu2.rhs + lagr_wpp_mu3.rhs) / (lagr_wp_mu2.rhs - lagr_wp_mu3.rhs)).simplify()))
    _emit(Eq((lagr_wpp_mu_1.lhs + lagr_wpp_mu3.lhs) / (lagr_wp_mu_1.lhs - lagr_wp_mu3.lhs), ((lagr_wpp_mu_1.rhs + lagr_wpp_mu3.rhs) / (lagr_wp_mu_1.rhs - lagr_wp_mu3.rhs)).simplify()))
    _emit(Eq((lagr_wpp_mu_1.lhs + lagr_wpp_mu2.lhs) / (lagr_wp_mu_1.lhs - lagr_wp_mu2.lhs), ((lagr_wpp_mu_1.rhs + lagr_wpp_mu2.rhs) / (lagr_wp_mu_1.rhs - lagr_wp_mu2.rhs)).simplify()))

    # Original notebook cell 32.
    _active = []
    _sections[32] = _active
    TU_sigma_sol_subs = [lagr_dlogT1_sigma.args, lagr_dlogT2_sigma.args, lagr_dlogU1_sigma.args, lagr_dlogU2_sigma.args]
    wp_mu1_sigma = sigma_p_identity.subs([(x, t - t0), (y, mubar[1])])
    wp_mu2_sigma = sigma_p_identity.subs([(x, t - t0), (y, mubar[2])])
    wp_mu3_sigma = sigma_p_identity.subs([(x, t - t0), (y, mubar[3])])
    wp_mu2_mu3_sigma = Eq(-wp_mu2_sigma.lhs - wp_mu3_sigma.lhs, -wp_mu2_sigma.rhs - wp_mu3_sigma.rhs)
    S1_sol = lagr_ST1.subs(TU_sigma_sol_subs)
    S2_sol = lagr_ST2.subs(TU_sigma_sol_subs)
    S3_sol = lagr_S30
    R1_sol = lagr_RU1.subs(TU_sigma_sol_subs)
    R2_sol = lagr_RU2.subs(TU_sigma_sol_subs)
    R3_sol = lagr_R3_wp_b.subs(wp(mubar[0], g2, g3), solve(lagr_mu2_mu3_mu0_wp, wp(mubar[0], g2, g3))[0]).simplify().subs([wp_mu2_mu3_sigma.args])
    lagr_sol_subs = [S1_sol.args, S2_sol.args, S3_sol.args, R1_sol.args, R2_sol.args, R3_sol.args]
    _emit(S1_sol)
    _emit(S2_sol)
    _emit(S3_sol)
    _emit(R1_sol)
    _emit(R2_sol)
    _emit(R3_sol)
    _emit(lagr_eps_24)

    # Original notebook cell 34.
    _active = []
    _sections[34] = _active
    u1_sig = Eq(ubar(t, mubar[1]), sigma(t - t0 - mubar[1], g2, g3) * exp(t * (I * S(0, 3) * alpha[1] / 2 - I * S(0, 3) * alpha[3] + zeta(mubar[1], g2, g3))) * iota[1] / (sigma(t - t0, g2, g3) * sigma(mubar[1], g2, g3)))
    u2_sig = Eq(ubar(t, mubar[2]), sigma(t - t0 - mubar[2], g2, g3) * exp(t * (-I * S(0, 3) * alpha[1] / 2 + I * S(0, 3) * alpha[3] / 2 + zeta(mubar[2], g2, g3))) * iota[2] / (sigma(t - t0, g2, g3) * sigma(mubar[2], g2, g3)))
    u3_sig = Eq(ubar(t, mubar[3]), sigma(t - t0 - mubar[3], g2, g3) * exp(t * (-I * S(0, 3) * alpha[1] / 2 + I * S(0, 3) * alpha[3] / 2 + zeta(mubar[3], g2, g3))) * iota[3] / (sigma(t - t0, g2, g3) * sigma(mubar[3], g2, g3)))
    v1_sig = Eq(vbar(t, mubar[1]), sigma(t - t0 + mubar[1], g2, g3) * exp(t * (-I * S(0, 3) * alpha[1] / 2 + I * S(0, 3) * alpha[3] - zeta(mubar[1], g2, g3))) / (sigma(t - t0, g2, g3) * sigma(mubar[1], g2, g3) * iota[1]))
    v2_sig = Eq(vbar(t, mubar[2]), sigma(t - t0 + mubar[2], g2, g3) * exp(-t * (-I * S(0, 3) * alpha[1] / 2 + I * S(0, 3) * alpha[3] / 2 + zeta(mubar[2], g2, g3))) / (sigma(t - t0, g2, g3) * sigma(mubar[2], g2, g3) * iota[2]))
    v3_sig = Eq(vbar(t, mubar[3]), sigma(t - t0 + mubar[3], g2, g3) * exp(-t * (-I * S(0, 3) * alpha[1] / 2 + I * S(0, 3) * alpha[3] / 2 + zeta(mubar[3], g2, g3))) / (sigma(t - t0, g2, g3) * sigma(mubar[3], g2, g3) * iota[3]))
    u_sig_subs = [u1_sig.args, u2_sig.args, u3_sig.args]
    v_sig_subs = [v1_sig.args, v2_sig.args, v3_sig.args]
    u_v_sig_subs = u_sig_subs + v_sig_subs
    for _ in u_v_sig_subs:
        _emit(Eq(*_))

    # Original notebook cell 35.
    _active = []
    _sections[35] = _active
    _emit(lagr_H_RS.subs([lagr_K0.args]).subs(lagr_sol_subs).simplify().subs([(sigma_p_identity.rhs.subs([(x, t - t0), (y, mubar[1])]), sigma_p_identity.lhs.subs([(x, t - t0), (y, mubar[1])]))]).expand())
    pass
    _emit(lagr_SR_z.doit().subs(lagr_sol_subs).simplify().subs([lagr_eps_24.args]).simplify())
    pass
    _emit(lagr_R_sqrd.doit().subs(lagr_sol_subs).simplify().subs([(sigma_p_identity.rhs.subs([(x, t - t0), (y, mubar[2])]), sigma_p_identity.lhs.subs([(x, t - t0), (y, mubar[2])])), (sigma_p_identity.rhs.subs([(x, t - t0), (y, mubar[3])]), sigma_p_identity.lhs.subs([(x, t - t0), (y, mubar[3])])), (wp(mubar[0], g2, g3), solve(lagr_mu2_mu3_mu0_wp, wp(mubar[0], g2, g3))[0])]).expand())

    # Original notebook cell 37.
    _active = []
    _sections[37] = _active
    _sig_as_u = [(sigma(t - t0 - mubar[_j + 1], g2, g3), solve(Eq(*_), sigma(t - t0 - mubar[_j + 1], g2, g3))[0]) for _j, _ in enumerate(u_sig_subs)]
    _sig_as_v = [(sigma(t - t0 + mubar[_j + 1], g2, g3), solve(Eq(*_), sigma(t - t0 + mubar[_j + 1], g2, g3))[0]) for _j, _ in enumerate(v_sig_subs)]
    sig_u_v_j_subs = _sig_as_u + _sig_as_v
    S_R_to_u_v = [S1_sol.subs(sig_u_v_j_subs).simplify(), S2_sol.subs(sig_u_v_j_subs).simplify(), S3_sol, R1_sol.subs(sig_u_v_j_subs).simplify(), R2_sol.subs(sig_u_v_j_subs).simplify(), R3_sol.subs(sig_u_v_j_subs).simplify()]
    S_R_to_u_v_subs = [_.args for _ in S_R_to_u_v]
    for _ in S_R_to_u_v:
        _emit(_)

    # Original notebook cell 38.
    _active = []
    _sections[38] = _active
    lagr_wp_FS_sym_2_sig = Eq(lagr_wp_FS_sym_2.lhs.doit().subs([(wp(mubar[1], g2, g3), solve(wp_mu1_sigma.subs(t, t + t0), wp(mubar[1], g2, g3))[0]), (wp(mubar[2], g2, g3), solve(wp_mu2_sigma.subs(t, t + t0), wp(mubar[2], g2, g3))[0]), (wp(mubar[3], g2, g3), solve(wp_mu3_sigma.subs(t, t + t0), wp(mubar[3], g2, g3))[0])]), lagr_wp_FS_sym_2.rhs)
    lagr_wp_FS_sym_2_sig = lagr_wp_FS_sym_2_sig.subs(t, t - t0).subs(sig_u_v_j_subs).subs([lagr_eps_24.args]).simplify()
    lagr_wp_FS_sym_2_sig = Eq(lagr_wp_FS_sym_2_sig.lhs, sum((_.simplify() for _ in lagr_wp_FS_sym_2_sig.rhs.expand().args)))
    _emit(lagr_wp_FS_sym_2_sig)
    pass
    _emit(lagr_mu1_mu2_mu3_wpp)

    # Original notebook cell 40.
    _active = []
    _sections[40] = _active
    du_js = [Eq(Derivative(u(z, mu[1]), z), -u(z, mu[1]) * a[1] + v(z, mu[2]) * v(z, mu[3])), Eq(Derivative(u(z, mu[2]), z), -u(z, mu[2]) * a[2] + v(z, mu[1]) * v(z, mu[3])), Eq(Derivative(u(z, mu[3]), z), -u(z, mu[3]) * a[3] + v(z, mu[1]) * v(z, mu[2]))]
    dv_js = [Eq(Derivative(v(z, mu[1]), z), -u(z, mu[2]) * u(z, mu[3]) + v(z, mu[1]) * a[1]), Eq(Derivative(v(z, mu[2]), z), -u(z, mu[1]) * u(z, mu[3]) + v(z, mu[2]) * a[2]), Eq(Derivative(v(z, mu[3]), z), -u(z, mu[1]) * u(z, mu[2]) + v(z, mu[3]) * a[3])]
    _emit(du_js[0])
    _emit(du_js[1])
    _emit(du_js[2])
    _emit(dv_js[0])
    _emit(dv_js[1])
    _emit(dv_js[2])

    # Original notebook cell 41.
    _active = []
    _sections[41] = _active
    a0_eq = Eq(a[0], Product(u(0, mu[j]), (j, 1, 3)) + Product(v(0, mu[j]), (j, 1, 3)) - Sum(u(0, mu[j]) * v(0, mu[j]) * a[j], (j, 1, 3)))
    c12_eq = Eq(c[1, 2], u(0, mu[1]) * v(0, mu[1]) - u(0, mu[2]) * v(0, mu[2]))
    c13_eq = Eq(c[1, 3], u(0, mu[1]) * v(0, mu[1]) - u(0, mu[3]) * v(0, mu[3]))
    b1_eq = Eq(b[1], Sum(a[j], (j, 1, 3)))
    b2_eq = Eq(b[2], -a[0] + Sum(a[j] * c[1, j], (j, 2, 3)))
    g2_eq = Eq(g2, 2 * (c[1, 2] + c[1, 3]) * b[1] ** 2 / 3 + 4 * (c[1, 2] ** 2 - c[1, 2] * c[1, 3] + c[1, 3] ** 2) / 3 + b[1] ** 4 / 12 - 2 * b[1] * b[2])
    g3_eq = Eq(g3, -4 * (c[1, 2] - 2 * c[1, 3]) * (c[1, 2] + c[1, 3]) * (2 * c[1, 2] - c[1, 3]) / 27 - (c[1, 2] + c[1, 3]) * b[1] ** 4 / 18 + 2 * (c[1, 2] + c[1, 3]) * b[1] * b[2] / 3 - (2 * c[1, 2] ** 2 + c[1, 2] * c[1, 3] + 2 * c[1, 3] ** 2) * b[1] ** 2 / 9 - b[1] ** 6 / 216 + b[1] ** 3 * b[2] / 6 - b[2] ** 2)
    _emit(a0_eq)
    _emit(c12_eq)
    _emit(c13_eq)
    _emit(b1_eq)
    _emit(b2_eq)
    _emit(g2_eq)
    _emit(g3_eq)

    # Original notebook cell 42.
    _active = []
    _sections[42] = _active
    wp_z0_u0_v0 = Eq(wp(-z0, g2, g3), -u(0, mu[1]) * v(0, mu[1]) / 3 - u(0, mu[2]) * v(0, mu[2]) / 3 - u(0, mu[3]) * v(0, mu[3]) / 3 + b[1] ** 2 / 12)
    wpp_z0_u0_v0 = Eq(wpp(-z0, g2, g3), u(0, mu[1]) * u(0, mu[2]) * u(0, mu[3]) - v(0, mu[1]) * v(0, mu[2]) * v(0, mu[3]))
    _emit(wp_z0_u0_v0)
    _emit(wpp_z0_u0_v0)

    # Original notebook cell 43.
    _active = []
    _sections[43] = _active
    wp_z0_mu_j = Eq(wp(-z0 + mu[j], g2, g3), u(0, mu[j]) * v(0, mu[j]) + wp(-z0, g2, g3))
    wpp_z0_mu_j = Eq(wpp(-z0 + mu[j], g2, g3), a[0] + Sum((-u(0, mu[j]) * v(0, mu[j]) + u(0, mu[k]) * v(0, mu[k])) * a[k], (k, 1, 3)))
    wpp_z0_mu_j_a0_0 = wpp_z0_mu_j.subs(*a0_eq.args)
    _emit(wp_z0_mu_j)
    _emit(wpp_z0_mu_j)
    _emit(wpp_z0_mu_j_a0_0)

    # Original notebook cell 44.
    _active = []
    _sections[44] = _active
    uz_sol = Eq(u(z, mu[j]), sigma(z - 2 * z0 + mu[j], g2, g3) * exp(-z * zeta(-z0 + mu[j], g2, g3) - z * a[j] + z * b[1] / 2) * epsilon[j] / (sigma(z - z0, g2, g3) * sigma(-z0 + mu[j], g2, g3)))
    vz_sol = Eq(v(z, mu[j]), sigma(z - mu[j], g2, g3) * exp(z * zeta(-z0 + mu[j], g2, g3) + z * a[j] - z * b[1] / 2) / epsilon[j] / (sigma(z - z0, g2, g3) * sigma(-z0 + mu[j], g2, g3)))
    epsilon123 = Eq(epsilon[1] * epsilon[2] * epsilon[3], -exp(z0 * (zeta(-z0 + mu[1], g2, g3) + zeta(-z0 + mu[2], g2, g3) + zeta(-z0 + mu[3], g2, g3) + a[1] + a[2] + a[3] - 3 * b[1] / 2)))
    _emit(uz_sol)
    _emit(vz_sol)
    _emit(epsilon123)

    # Original notebook cell 46.
    _active = []
    _sections[46] = _active
    _mu_j_to_mubar_j = Eq(mu[j], -mubar[j] + z0)
    uz_vz_to_lag_subs = [_mu_j_to_mubar_j.args, (mu[1], z0 - mubar[1]), (mu[2], z0 - mubar[2]), (mu[3], z0 - mubar[3]), (z, t), (z0, t0), b1_eq.doit().args, (epsilon[j], -iota[j])]
    _zw_sign = [(zeta(-mubar[j], g2, g3), -zeta(mubar[j], g2, g3)), (sigma(-mubar[j], g2, g3), -sigma(mubar[j], g2, g3))]
    uz_sol_to_bar = Eq(uz_sol.lhs, uz_sol.rhs).subs(uz_vz_to_lag_subs).simplify().subs(_zw_sign)
    vz_sol_to_bar = Eq(vz_sol.lhs, vz_sol.rhs).subs(uz_vz_to_lag_subs).simplify().subs(_zw_sign)
    u_v_sig_bar_eqs = [Eq(*_) for _ in u_v_sig_subs]
    _emit(uz_sol_to_bar)
    _emit(vz_sol_to_bar)
    for _ in uz_vz_to_lag_subs:
        _emit(Eq(*_))
    for _ in u_v_sig_bar_eqs:
        _emit(_)

    # Original notebook cell 47.
    _active = []
    _sections[47] = _active
    u_ubar_ratios = [Eq(u_v_sig_bar_eqs[_j].lhs / uz_sol_to_bar.lhs.subs(j, _j + 1), (u_v_sig_bar_eqs[_j].rhs / uz_sol_to_bar.rhs.subs(j, _j + 1)).simplify()) for _j in range(3)]
    v_vbar_ratios = [Eq(u_v_sig_bar_eqs[_j + 3].lhs / vz_sol_to_bar.lhs.subs(j, _j + 1), (u_v_sig_bar_eqs[_j + 3].rhs / vz_sol_to_bar.rhs.subs(j, _j + 1)).simplify()) for _j in range(3)]
    u_ubar_v_vbar_ratios = u_ubar_ratios + v_vbar_ratios
    u_ubar_v_vbar_arg_eqs = [Eq(0, _.rhs.args[0] * 2 / t) for _ in u_ubar_v_vbar_ratios]
    _a123_sols = solve(u_ubar_v_vbar_arg_eqs[0:3], [a[1], a[2], a[3]])
    a123_S03_alpha = [Eq(_, _a123_sols[_].factor()) for _ in [a[1], a[2], a[3]]]
    a123_S03_alpha_subs = [_.args for _ in a123_S03_alpha]
    u_ubar_v_vbar_ratios_b = [_.subs(a123_S03_alpha_subs).simplify() for _ in u_ubar_v_vbar_ratios]
    u_ubar_v_vbar_ratios_subs = [(_.rhs * fraction(_.lhs)[1], _.lhs * fraction(_.lhs)[1]) for _ in u_ubar_v_vbar_ratios_b]
    iota123 = epsilon123.subs([(epsilon[_j + 1], epsilon[j].subs(uz_vz_to_lag_subs).subs(j, _j + 1)) for _j in range(3)])
    iota123 = Eq(-iota123.lhs, -iota123.rhs.subs(uz_vz_to_lag_subs).subs([(zeta(-mubar[_j + 1], g2, g3), -zeta(mubar[_j + 1], g2, g3)) for _j in range(3)]).subs(a123_S03_alpha_subs).simplify())
    iota123_xi24 = iota123.expand().simplify().subs(lagr_eps_24.expand().simplify().rhs, lagr_eps_24.expand().simplify().lhs)
    for _ in u_ubar_v_vbar_ratios:
        _emit(_)
    for _ in u_ubar_v_vbar_arg_eqs:
        _emit(_)
    for _ in a123_S03_alpha:
        _emit(_)
    for _ in u_ubar_v_vbar_ratios_subs:
        _emit(Eq(*_))
    _emit(iota123)
    _emit(iota123_xi24)

    # Original notebook cell 48.
    _active = []
    _sections[48] = _active
    _all_u_v_to_ubar_vbar_subs = uz_vz_to_lag_subs + u_ubar_v_vbar_ratios_subs + [_.args for _ in a123_S03_alpha]
    d_ubar_vbar_subs = [du_js[0].subs(_all_u_v_to_ubar_vbar_subs).args, du_js[1].subs(_all_u_v_to_ubar_vbar_subs).args, du_js[2].subs(_all_u_v_to_ubar_vbar_subs).args, dv_js[0].subs(_all_u_v_to_ubar_vbar_subs).args, dv_js[1].subs(_all_u_v_to_ubar_vbar_subs).args, dv_js[2].subs(_all_u_v_to_ubar_vbar_subs).args]
    dS_R_to_u_v_bars = [Eq(diff(_.lhs, t), diff(_.rhs, t).subs(d_ubar_vbar_subs).simplify()) for _ in S_R_to_u_v]
    epsilon_xi_j_checks = [(lagr_eoms[_j].lhs - dS_R_to_u_v_bars[_j].lhs - (lagr_eoms[_j].rhs.subs([_.args for _ in S_R_to_u_v]).simplify() - dS_R_to_u_v_bars[_j].rhs).expand().factor().subs([iota123_xi24.args])).simplify() == 0 for _j in range(len(lagr_eoms))]
    for _ in epsilon_xi_j_checks:
        if not _:
            raise
    for _ in d_ubar_vbar_subs:
        _emit(Eq(*_))
    for _ in S_R_to_u_v:
        _emit(_)
    for _ in dS_R_to_u_v_bars:
        _emit(_)

    # Original notebook cell 50.
    _active = []
    _sections[50] = _active
    uv1_S12_sqrd = Eq(((S_R_to_u_v[0].rhs ** 2 + S_R_to_u_v[1].rhs ** 2) * alpha[1] ** 2 / 4).expand(), (S_R_to_u_v[0].lhs ** 2 + S_R_to_u_v[1].lhs ** 2) * alpha[1] ** 2 / 4)
    _R1_R2_sqrd = Eq(S_R_to_u_v[3].lhs ** 2 + S_R_to_u_v[4].lhs ** 2, (S_R_to_u_v[3].rhs ** 2 + S_R_to_u_v[4].rhs ** 2).expand())
    _mubar_j_to_mu_j = _mu_j_to_mubar_j.subs(z0, z0.subs(uz_vz_to_lag_subs))
    _mubar_j_to_mu_j = Eq(_mubar_j_to_mu_j.rhs, _mubar_j_to_mu_j.lhs)
    _mubar_j_to_mu_j_subs = [_mubar_j_to_mu_j.subs(j, _j + 1).args for _j in range(3)]
    _u_v_bar_to_u_v_j_subs = [(_[1], _[0].subs(_mubar_j_to_mu_j_subs)) for _ in u_ubar_v_vbar_ratios_subs]
    _x_y_uv_subs = [(ubar(t, mu[2]), x / vbar(t, mu[2])), (ubar(t, mu[3]), y / vbar(t, mu[3]))]
    _uvbar_23_sols = solve([_R1_R2_sqrd, S_R_to_u_v[5]], [ubar(t, mubar[2]) * vbar(t, mubar[2]), ubar(t, mubar[3]) * vbar(t, mubar[3])])
    lagr_R_sqrd_done = Eq(lagr_R_sqrd.rhs.doit(), lagr_R_sqrd.lhs)
    uv1_S12_sqrd = uv1_S12_sqrd.subs(_u_v_bar_to_u_v_j_subs)
    uv2_R3_a = Eq((ubar(t, mubar[2]) * vbar(t, mubar[2])).subs(_u_v_bar_to_u_v_j_subs), _uvbar_23_sols[0][0].subs([lagr_R_sqrd_done.args]).factor())
    uv3_R3_a = Eq((ubar(t, mubar[3]) * vbar(t, mubar[3])).subs(_u_v_bar_to_u_v_j_subs), _uvbar_23_sols[0][1].subs([lagr_R_sqrd_done.args]).factor())
    uv2_R3_b = Eq((ubar(t, mubar[2]) * vbar(t, mubar[2])).subs(_u_v_bar_to_u_v_j_subs), _uvbar_23_sols[1][0].subs([lagr_R_sqrd_done.args]).factor())
    uv3_R3_b = Eq((ubar(t, mubar[3]) * vbar(t, mubar[3])).subs(_u_v_bar_to_u_v_j_subs), _uvbar_23_sols[1][1].subs([lagr_R_sqrd_done.args]).factor())
    _uz_ratio_sub = uz_sol_to_bar.rhs / uz_sol_to_bar.lhs
    _vz_ratio_sub = vz_sol_to_bar.rhs / vz_sol_to_bar.lhs
    _alphbeta = -I * alpha[1] ** 2 * beta[3] / 4
    u123_T1U1 = Eq((_alphbeta * lagr_dlogU1_sigma.rhs * lagr_dlogT1_sigma.rhs / (_uz_ratio_sub.subs(j, 1) * _uz_ratio_sub.subs(j, 2) * _uz_ratio_sub.subs(j, 3))).subs([iota123_xi24.args] + a123_S03_alpha_subs + _mubar_j_to_mu_j_subs).simplify(), _alphbeta * lagr_dlogU1_sigma.lhs * lagr_dlogT1_sigma.lhs)
    v123_T2U2 = Eq((_alphbeta * lagr_dlogU2_sigma.rhs * lagr_dlogT2_sigma.rhs / (_vz_ratio_sub.subs(j, 1) * _vz_ratio_sub.subs(j, 2) * _vz_ratio_sub.subs(j, 3))).subs([iota123_xi24.args] + a123_S03_alpha_subs + _mubar_j_to_mu_j_subs).simplify(), _alphbeta * lagr_dlogU2_sigma.lhs * lagr_dlogT2_sigma.lhs)
    u_v_0_SRTU = [uv1_S12_sqrd, uv2_R3_a, uv3_R3_a, uv2_R3_b, uv3_R3_b, u123_T1U1, v123_T2U2]
    u_v_0_SRTU = [_.subs(t, 0).args for _ in u_v_0_SRTU]
    a0_eq_SRTU = Eq(a0_eq.lhs, a0_eq.rhs.doit().subs(u_v_0_SRTU + a123_S03_alpha_subs).expand().collect([alpha[3], alpha[1]], factor))
    c12_eq_SRTU = Eq(c12_eq.lhs, c12_eq.rhs.doit().subs(u_v_0_SRTU + a123_S03_alpha_subs).expand().collect(alpha[1], factor))
    c13_eq_SRTU = Eq(c13_eq.lhs, c13_eq.rhs.doit().subs(u_v_0_SRTU + a123_S03_alpha_subs).expand().collect(alpha[1], factor))
    b1_eq_SRTU = Eq(b1_eq.lhs, b1_eq.rhs.doit().subs(u_v_0_SRTU + a123_S03_alpha_subs + [c12_eq_SRTU.args, c13_eq_SRTU.args, a0_eq_SRTU.args]).expand().collect([alpha[3], alpha[1]], factor))
    b2_eq_SRTU = Eq(b2_eq.lhs, b2_eq.rhs.doit().subs(u_v_0_SRTU + a123_S03_alpha_subs + [c12_eq_SRTU.args, c13_eq_SRTU.args, a0_eq_SRTU.args]).expand().collect([alpha[3], alpha[1]], factor))
    g2_eq_SRTU = Eq(g2_eq.lhs, g2_eq.rhs.doit().subs([c12_eq_SRTU.args, c13_eq_SRTU.args, b1_eq_SRTU.args, b2_eq_SRTU.args]).expand().collect([alpha[3], alpha[1]], factor))
    g3_eq_SRTU = Eq(g3_eq.lhs, g3_eq.rhs.doit().subs([c12_eq_SRTU.args, c13_eq_SRTU.args, b1_eq_SRTU.args, b2_eq_SRTU.args]).expand().collect([alpha[3], alpha[1]], factor))
    lagr_g2_b = Eq(lagr_g2.lhs, lagr_g2.rhs.subs([lagr_TU_z.args, (K[0], solve(lagr_H_RS_b, K[0])[0]), (t, 0)]).expand().collect([alpha[3], alpha[1]], factor))
    lagr_g3_b = Eq(lagr_g3.lhs, lagr_g3.rhs.subs([lagr_TU_z.args, (K[0], solve(lagr_H_RS_b, K[0])[0]), (t, 0)]).expand().collect([alpha[3], alpha[1]], factor))
    if not (lagr_g2_b.rhs - g2_eq_SRTU.rhs).simplify() == 0:
        raise
    if not (lagr_g3_b.rhs - g3_eq_SRTU.rhs).simplify() == 0:
        raise
    for _ in _u_v_bar_to_u_v_j_subs:
        _emit(Eq(*_))
    _emit(uv1_S12_sqrd)
    _emit(uv2_R3_a)
    _emit(uv3_R3_a)
    _emit(uv2_R3_b)
    _emit(uv3_R3_b)
    _emit(u123_T1U1)
    _emit(v123_T2U2)
    _emit(a0_eq_SRTU)
    _emit(c12_eq_SRTU)
    _emit(c13_eq_SRTU)
    _emit(b1_eq_SRTU)
    _emit(b2_eq_SRTU)

    # Original notebook cell 52.
    _active = []
    _sections[52] = _active
    S12_xi2 = Eq(I * S1_sol.subs(t, 0).lhs + S2_sol.subs(t, 0).lhs, (I * S1_sol.subs(t, 0).rhs + S2_sol.subs(t, 0).rhs).expand())
    R12_xi4 = Eq(I * R1_sol.subs(t, 0).lhs + R2_sol.subs(t, 0).lhs, (I * R1_sol.subs(t, 0).rhs + R2_sol.subs(t, 0).rhs).expand())
    xi2_ioto1 = Eq((S12_xi2.lhs / u_v_sig_bar_eqs[3].subs(t, 0).lhs / (2 * I)).simplify(), S12_xi2.rhs / u_v_sig_bar_eqs[3].subs(t, 0).rhs / (2 * I))
    xi4_ioto23 = Eq((R12_xi4.lhs / (u_v_sig_bar_eqs[1].subs(t, 0).lhs * u_v_sig_bar_eqs[2].subs(t, 0).lhs) / 2).simplify(), (R12_xi4.rhs / (u_v_sig_bar_eqs[1].subs(t, 0).rhs * u_v_sig_bar_eqs[2].subs(t, 0).rhs) / 2).simplify())
    xi_iota_t0_ratio = Eq(xi2_ioto1.lhs / xi4_ioto23.lhs, (xi2_ioto1.rhs / xi4_ioto23.rhs).subs([iota123_xi24.args]))
    _emit(S12_xi2)
    _emit(R12_xi4)
    _emit(xi2_ioto1)
    _emit(xi4_ioto23)
    _emit(xi_iota_t0_ratio)

    # Original notebook cell 53.
    _active = []
    _sections[53] = _active
    iota_xi_subs = [(iota[1], xi[2]), (iota[2] * iota[3], xi[4])]
    SRuv_t_alpha_beta = [_.subs(iota_xi_subs + _u_v_bar_to_u_v_j_subs).simplify() for _ in S_R_to_u_v]
    SRuv_t_alpha_beta_subs = [_.args for _ in SRuv_t_alpha_beta]
    _u_v_mu_1_sols_S = solve(SRuv_t_alpha_beta[0:2], [u(t, mu[1]), v(t, mu[1])])
    _u_v_mu_23_sols_S = solve(SRuv_t_alpha_beta[3:5], [u(t, mu[2]) * u(t, mu[3]), v(t, mu[2]) * v(t, mu[3])])
    uvSR_t_alpha_beta = [Eq(u(t, mu[1]), _u_v_mu_1_sols_S[u(t, mu[1])].factor()), Eq(v(t, mu[1]), _u_v_mu_1_sols_S[v(t, mu[1])].factor()), Eq(u(t, mu[2]) * u(t, mu[3]), _u_v_mu_23_sols_S[u(t, mu[2]) * u(t, mu[3])].factor()), Eq(v(t, mu[2]) * v(t, mu[3]), _u_v_mu_23_sols_S[v(t, mu[2]) * v(t, mu[3])].factor()), Eq(u(t, mu[3]) * v(t, mu[3]), solve(SRuv_t_alpha_beta[5], u(t, mu[3]) * v(t, mu[3]))[0])]
    uvSR_t_alpha_beta_subs = [_.args for _ in uvSR_t_alpha_beta]
    d_u_v_subs = [Eq(*_).replace(ubar, u).replace(vbar, v).replace(mubar, mu).args for _ in d_ubar_vbar_subs]
    for _ in iota_xi_subs:
        _emit(Eq(*_))
    for _ in SRuv_t_alpha_beta:
        _emit(_)
    pass
    for _ in uvSR_t_alpha_beta:
        _emit(_)
    for _j, _ in enumerate(SRuv_t_alpha_beta):
        _emit(Eq(diff(_.lhs, t), diff(_.rhs, t).subs(d_u_v_subs + uvSR_t_alpha_beta_subs).simplify().subs(S(0, 3), S(t, 3)).simplify().subs(uvSR_t_alpha_beta_subs).simplify()))
    for _eom in lagr_eoms:
        _emit(_eom)

    # Original notebook cell 54.
    _active = []
    _sections[54] = _active
    _R3uv = Eq(R(t, 3) * alpha[1] * beta[3], -u(t, mu[3]) * v(t, mu[3]) - u(t, mu[2]) * v(t, mu[2]))
    uv_23_R123 = Eq(-4 * (uvSR_t_alpha_beta[2].lhs * uvSR_t_alpha_beta[3].lhs - _R3uv.rhs ** 2 / 4).expand().factor(), (-4 * (uvSR_t_alpha_beta[2].rhs * uvSR_t_alpha_beta[3].rhs - _R3uv.lhs ** 2 / 4)).simplify())
    uv_23_R123_alpha_beta = Eq(u(t, mu[2]) * v(t, mu[2]) - u(t, mu[3]) * v(t, mu[3]), solve(uv_23_R123.subs(lagr_R_sqrd.rhs.doit(), lagr_R_sqrd.lhs), u(t, mu[2]) * v(t, mu[2]) - u(t, mu[3]) * v(t, mu[3]))[0])
    _emit(uv_23_R123)
    _emit(uvSR_t_alpha_beta[2])
    _emit(uvSR_t_alpha_beta[3])
    _emit(uvSR_t_alpha_beta[4])
    _emit(uv_23_R123_alpha_beta)

    # Original notebook cell 55.
    _active = []
    _sections[55] = _active
    u10 = uvSR_t_alpha_beta[0].subs(t, 0)
    u20 = Eq(u(0, mu[2]), solve(uvSR_t_alpha_beta[2].subs(t, 0), u(0, mu[2]))[0])
    v10 = uvSR_t_alpha_beta[1].subs(t, 0)
    v20 = Eq(v(0, mu[2]), solve(uv_23_R123_alpha_beta.subs([uvSR_t_alpha_beta[4].args, (t, 0), u20.args]), v(0, mu[2]))[0])
    v30 = Eq(v(0, mu[3]), solve(uv_23_R123_alpha_beta.subs([(t, 0), u20.args, v20.args]), v(0, mu[3]))[0])
    _emit(u10)
    _emit(u20)
    _emit(v10)
    _emit(v20)
    _emit(v30)

    # Original notebook cell 56.
    _active = []
    _sections[56] = _active
    u30 = Eq(u(0, mu[3]), 1)
    _emit(u10.subs([u30.args]).simplify())
    _emit(u20.subs([u30.args]).simplify())
    _emit(u30)
    _emit(v10.subs([u30.args]).simplify())
    _emit(v20.subs([u30.args]).simplify())
    _emit(v30.subs([u30.args]).simplify())

    return _sections, dict(locals())

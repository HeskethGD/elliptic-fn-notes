"""Case 6 of the original three-mode numerical notebook, using native mpmath.

The symbolic expressions are supplied by the faithfully ported derivation.
The inverse-Weierstrass calls retain the derivative sign used in the original.
"""
from functools import lru_cache

import mpmath
import sympy as sp
from sympy.printing.pycode import MpmathPrinter


def evaluate_case6(d):
    ctx = mpmath.mp.clone()
    ctx.dps = 50
    alpha, beta, S, R, K = (d[n] for n in ('alpha', 'beta', 'S', 'R', 'K'))
    t, z, j, mu, mubar, xi, iota = (d[n] for n in ('t', 'z', 'j', 'mu', 'mubar', 'xi', 'iota'))
    a, b, c, epsilon = (d[n] for n in ('a', 'b', 'c', 'epsilon'))
    g2, g3, z0, t0 = (d[n] for n in ('g2', 'g3', 'z0', 't0'))
    u, v = d['u'], d['v']
    rational = sp.Rational
    top_initial_exact = [rational(s) for s in ('3.234', '1.34', '4.14', '0.7', '0.5')]
    top_initial_exact.append(sp.sqrt(1-top_initial_exact[3]**2-top_initial_exact[4]**2))
    parameters = {
        alpha[1]: rational('0.62'), alpha[3]: rational('0.83'), beta[3]: rational('0.67'),
        S(0, 3): top_initial_exact[2],
    }
    initial_top_subs = dict(zip([S(0, k) for k in range(1, 4)]+[R(0, k) for k in range(1, 4)], top_initial_exact))
    initial_mode_eqs = [eq if eq == d['u30'] else eq.subs(*d['u30'].args) for eq in (d['u10'], d['u20'], d['u30'], d['v10'], d['v20'], d['v30'])]
    initial_modes_exact = [eq.rhs.subs(initial_top_subs).subs(parameters) for eq in initial_mode_eqs]
    a_exact = [eq.rhs.subs(parameters) for eq in d['a123_S03_alpha']]
    init_subs = dict(zip([u(0, mu[k]) for k in range(1, 4)]+[v(0, mu[k]) for k in range(1, 4)], initial_modes_exact))
    derived = {**init_subs, **dict(zip([a[k] for k in range(1, 4)], a_exact))}
    # Same intermediate constants as original numeric notebook cells 5 and 14.
    for eq in (d['a0_eq'], d['c12_eq'], d['c13_eq'], d['b1_eq'], d['b2_eq']):
        derived[eq.lhs] = sp.simplify(eq.rhs.doit().subs(derived))
    g2_exact = sp.simplify(d['g2_eq'].rhs.subs(derived))
    g3_exact = sp.simplify(d['g3_eq'].rhs.subs(derived))

    def number(expr):
        expr = sp.N(expr, 55)
        return ctx.mpc(str(sp.re(expr)), str(sp.im(expr)))

    def symbolic(value):
        return sp.Float(ctx.nstr(ctx.re(value), 55), 55)+sp.I*sp.Float(ctx.nstr(ctx.im(value), 55), 55)

    g2_n, g3_n = number(g2_exact), number(g3_exact)
    omega1, omega2 = ctx.omega1omega2from(g2=g2_n, g3=g3_n)
    lattice = dict(omega1=omega1, omega2=omega2)

    @lru_cache(maxsize=16000)
    def sigma_numeric(value, *_invariants):
        return ctx.weiersigma(value, **lattice)

    def zeta_numeric(value, *_invariants):
        return ctx.weierzeta(value, **lattice)

    def wp_numeric(value, *_invariants):
        return ctx.weierp(value, **lattice)

    def inverse_pair(p, dp):
        argument = ctx.weierpinv(p, weierp_prime=dp, **lattice)
        assert abs(ctx.weierp(argument, **lattice)-p) < ctx.mpf('1e-42')
        assert abs(ctx.weierpprime(argument, **lattice)-dp) < ctx.mpf('1e-42')
        return argument

    wp_initial_exact = d['wp_z0_u0_v0'].rhs.subs(derived)
    dp_initial_exact = d['wpp_z0_u0_v0'].rhs.subs(derived)
    wp_initial = number(wp_initial_exact)
    dp_initial = number(dp_initial_exact)
    derived[d['wp_z0_u0_v0'].lhs] = wp_initial_exact
    derived[d['wpp_z0_u0_v0'].lhs] = dp_initial_exact
    z0_n = -inverse_pair(wp_initial, dp_initial)
    mu_n = []
    for k in range(1, 4):
        p = number(d['wp_z0_mu_j'].rhs.subs(j, k).subs(derived))
        dp = number(d['wpp_z0_mu_j'].rhs.subs(j, k).doit().subs(derived))
        mu_n.append(z0_n+inverse_pair(p, dp))
    initial_modes = list(map(number, initial_modes_exact))
    # Original v0_only_strategy, using multiplicative epsilon from symbolic
    # cell 44 rather than taking a logarithm and exponentiating it again.
    epsilon_n = [sigma_numeric(-mu_n[k])/(initial_modes[k+3]*sigma_numeric(-z0_n)*sigma_numeric(mu_n[k]-z0_n)) for k in range(3)]
    constants = {
        **derived, g2: g2_exact, g3: g3_exact, z0: symbolic(z0_n), t0: symbolic(z0_n),
        **parameters,
    }
    constants.update({mu[k+1]:symbolic(mu_n[k]) for k in range(3)})
    constants.update({mubar[k+1]:symbolic(z0_n-mu_n[k]) for k in range(3)})
    constants.update({epsilon[k+1]:symbolic(epsilon_n[k]) for k in range(3)})
    constants.update({iota[k+1]:symbolic(-epsilon_n[k]) for k in range(3)})
    constants[xi[2]] = constants[iota[1]]
    constants[xi[4]] = constants[iota[2]]*constants[iota[3]]
    constants[K[0]] = sp.simplify(d['lagr_H_RS'].rhs.subs(t, 0).subs(initial_top_subs).subs(parameters))
    constants[K[1]] = sp.simplify(sum(top_initial_exact[k]*top_initial_exact[k+3] for k in range(3)))
    modules = [{'sigma':sigma_numeric, 'zeta':zeta_numeric, 'wp':wp_numeric, 'I':ctx.j}, ctx]
    # A cloned context is not identified as the named 'mpmath' module by
    # lambdify. Select its printer explicitly so rational/Float constants do
    # not silently pass through machine floats.
    printer = MpmathPrinter({'fully_qualified_modules':False, 'allow_unknown_functions':True})

    def compile_numeric(arguments, expression):
        return sp.lambdify(arguments, expression, modules=modules, printer=printer, cse=True)

    # The numerical functions evaluate the original symbolic sigma expressions,
    # not a substitute wp-only trajectory.
    canonical_expressions = [d['uz_sol'].rhs.subs(j,k) for k in range(1,4)]+[d['vz_sol'].rhs.subs(j,k) for k in range(1,4)]
    canonical_functions = [compile_numeric(z, expr.subs(constants)) for expr in canonical_expressions]
    top_expressions = [d[name].rhs for name in ('S1_sol','S2_sol','S3_sol','R1_sol','R2_sol','R3_sol')]
    top_functions = [compile_numeric(t, expr.subs(constants)) for expr in top_expressions]
    bar_expressions = [eq.rhs for eq in (d['u1_sig'],d['u2_sig'],d['u3_sig'],d['v1_sig'],d['v2_sig'],d['v3_sig'])]
    bar_functions = [compile_numeric(t, expr.subs(constants)) for expr in bar_expressions]
    state_symbols = sp.symbols('y0:6')
    mode_symbols = dict(zip([u(z,mu[k]) for k in range(1,4)]+[v(z,mu[k]) for k in range(1,4)], state_symbols))
    canonical_rhs_expr = [eq.rhs.subs(mode_symbols).subs(constants) for eq in d['du_js']+d['dv_js']]
    canonical_rhs = compile_numeric((state_symbols,),canonical_rhs_expr)
    top_symbols = dict(zip([S(t,k) for k in range(1,4)]+[R(t,k) for k in range(1,4)],state_symbols))
    top_rhs_expr = [eq.rhs.subs(top_symbols).subs(constants) for eq in d['lagr_eoms']]
    top_rhs = compile_numeric((state_symbols,),top_rhs_expr)
    projection_symbols = dict(zip([u(t,mu[k]) for k in range(1,4)]+[v(t,mu[k]) for k in range(1,4)],state_symbols))
    projection_expr = [eq.rhs.subs(projection_symbols).subs(constants) for eq in d['SRuv_t_alpha_beta']]
    # The third original equality is S(0,3)=S(t,3); use its known constant value.
    projection_expr[2] = parameters[S(0,3)]
    project = compile_numeric((state_symbols,),projection_expr)

    def sigma_modes(time):
        return [f(time) for f in canonical_functions]

    def sigma_top(time):
        return [f(time) for f in top_functions]

    # Preserve the original four-real-period interval. Dense ODE stepping is
    # independent of the 201 plotted sigma samples.
    end_time = abs(8*omega1)
    sample_count = 200
    subdivisions = 40
    step_count = sample_count*subdivisions
    step = end_time/step_count
    top_initial = list(map(number, top_initial_exact))

    def integrate(rhs, initial):
        state = initial[:]
        sampled = [state]
        for n in range(step_count):
            k1=rhs(state)
            k2=rhs([x+step*y/2 for x,y in zip(state,k1)])
            k3=rhs([x+step*y/2 for x,y in zip(state,k2)])
            k4=rhs([x+step*y for x,y in zip(state,k3)])
            state=[x+step*(p+2*q+2*r+s)/6 for x,p,q,r,s in zip(state,k1,k2,k3,k4)]
            if (n+1)%subdivisions==0:
                sampled.append(state)
        return sampled

    times = [end_time*k/sample_count for k in range(sample_count+1)]
    analytic_modes = [sigma_modes(time) for time in times]
    analytic_top = [sigma_top(time) for time in times]
    projected = [list(project(state)) for state in analytic_modes]
    integrated_top = integrate(top_rhs, top_initial)
    integrated_modes = integrate(canonical_rhs, initial_modes)

    def max_error(left,right):
        return max(abs(x-y) for xs,ys in zip(left,right) for x,y in zip(xs,ys))

    residual_modes=[]
    residual_top=[]
    bar_error=[]
    for time in (ctx.mpf('0.1'),end_time/5,end_time/2,end_time*ctx.mpf('0.83')):
        vals=sigma_modes(time)
        residual_modes.extend(abs(ctx.diff(f,time)-rhs) for f,rhs in zip(canonical_functions,canonical_rhs(vals)))
        residual_top.extend(abs(ctx.diff(f,time)-rhs) for f,rhs in zip(top_functions,top_rhs(sigma_top(time))))
        bar_error.extend(abs(f(time)-g(time)) for f,g in zip(canonical_functions,bar_functions))
    # Original cell 48, 50 and 53 checks already run symbolically in the port.
    # Also check their actual sigma solutions directly at arbitrary precision.
    metrics={
        'Sigma canonical initial values':max_error([analytic_modes[0]],[initial_modes]),
        'Sigma top initial values':max_error([analytic_top[0]],[top_initial]),
        'Canonical sigma ODE residual':max(residual_modes),
        'Top sigma ODE residual':max(residual_top),
        'Canonical sigma vs barred sigma':max(bar_error),
        'Projected canonical sigma vs top sigma':max_error(projected,analytic_top),
        'Canonical sigma vs integrated canonical modes':max_error(analytic_modes,integrated_modes),
        'Top sigma vs integrated Euler-Poisson equations':max_error(analytic_top,integrated_top),
        'Imaginary leakage in real top sigma solution':max(abs(ctx.im(x)) for ys in analytic_top for x in ys),
    }
    assert max(metrics.values()) < ctx.mpf('1e-6'),metrics
    assert max(residual_modes+residual_top+bar_error) < ctx.mpf('1e-38'),metrics
    return dict(ctx=ctx,metrics=metrics,times=times,analytic_modes=analytic_modes,
                analytic_top=analytic_top,projected=projected,integrated_top=integrated_top,
                integrated_modes=integrated_modes,g2=g2_n,g3=g3_n,omega1=omega1,omega2=omega2,
                z0=z0_n,mu=mu_n,epsilon=epsilon_n,end_time=end_time,
                initial_modes=initial_modes,top_initial=top_initial)

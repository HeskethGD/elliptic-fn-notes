"""Symbolic reduction and arbitrary-precision sigma checks for the Euler top."""
import sympy as sp
import mpmath


def derive_euler():
    u = sp.symbols('u_1:4')
    v = sp.symbols('v_1:4')
    alpha = sp.symbols('alpha_1:4', real=True)
    H = sp.prod(u)+sp.prod(v)
    canonical = [sp.diff(H,x) for x in v]+[-sp.diff(H,x) for x in u]
    restriction = dict(zip(v,[-x for x in u]))
    reduced = [sp.expand(f.subs(restriction, simultaneous=True)) for f in canonical[:3]]
    assert sp.expand(H.subs(restriction, simultaneous=True)) == 0
    assert all(sp.expand((canonical[j]+canonical[j+3]).subs(restriction, simultaneous=True)) == 0 for j in range(3))
    p = sp.sqrt(alpha[2]-alpha[1])
    q = sp.sqrt(alpha[0]-alpha[2])
    r = sp.sqrt(alpha[1]-alpha[0])
    scales = [1/(q*r),1/(r*p),1/(p*q)]
    S = [scales[j]*u[j] for j in range(3)]
    top_field = [(alpha[2]-alpha[1])*S[1]*S[2],
                 (alpha[0]-alpha[2])*S[2]*S[0],
                 (alpha[1]-alpha[0])*S[0]*S[1]]
    assert all(sp.simplify(scales[j]*reduced[j]-top_field[j]) == 0 for j in range(3))
    integrals = [sum(alpha[j]*S[j]**2 for j in range(3))/2,sum(x*x for x in S)]
    for integral in integrals:
        assert sp.simplify(sum(sp.diff(integral,u[j])*reduced[j] for j in range(3))) == 0
    rho = sum(x*x for x in u)/3
    assert sp.expand(sum(sp.diff(rho,u[j])*reduced[j] for j in range(3))-2*sp.prod(u)) == 0
    assert all(sp.expand(sum(sp.diff(u[j]**2-u[0]**2,u[k])*reduced[k] for k in range(3))) == 0 for j in range(3))
    w,d1,d2 = sp.symbols('w delta_1 delta_2')
    delta = [d1,d2,-d1-d2]
    g2 = -4*sum(delta[j]*delta[k] for j in range(3) for k in range(j+1,3))
    g3 = -4*sp.prod(delta)
    assert sp.expand(4*sp.prod(w+x for x in delta)-(4*w**3-g2*w-g3)) == 0
    return dict(u=u,v=v,alpha=alpha,H=H,canonical=canonical,reduced=reduced,
                scales=scales,integrals=integrals,g2=g2,g3=g3)


def evaluate_euler_example():
    ctx = mpmath.mp.clone()
    ctx.dps = 50
    alpha = list(map(ctx.mpf,('0.62','0.37','0.83')))
    S0 = list(map(ctx.mpf,('3.234','1.34','4.14')))
    p = ctx.sqrt(alpha[2]-alpha[1])
    q = ctx.sqrt(alpha[0]-alpha[2])
    r = ctx.sqrt(alpha[1]-alpha[0])
    scales = [1/(q*r),1/(r*p),1/(p*q)]
    u0 = [S0[j]/scales[j] for j in range(3)]
    rho0 = sum(x*x for x in u0)/3
    delta = [x*x-rho0 for x in u0]
    roots = [-x for x in delta]
    g2 = -4*sum(delta[j]*delta[k] for j in range(3) for k in range(j+1,3))
    g3 = -4*ctx.fprod(delta)
    assert abs(g2**3-27*g3**2)>ctx.mpf('1e-20')
    omega1,omega2=ctx.omega1omega2from(g2=g2,g3=g3)
    lattice=dict(omega1=omega1,omega2=omega2)
    dp0=2*ctx.fprod(u0)
    z0=-ctx.weierpinv(rho0,weierp_prime=dp0,**lattice)
    assert abs(ctx.weierp(-z0,**lattice)-rho0)<ctx.mpf('1e-42')
    assert abs(ctx.weierpprime(-z0,**lattice)-dp0)<ctx.mpf('1e-42')
    # At wp'=0 the points are half-periods. Match the roots rather than
    # numerically inverting a branch point.
    candidates=[omega1,omega2,omega1+omega2]
    half_points=[min(candidates,key=lambda h:abs(ctx.weierp(h,**lattice)-e)) for e in roots]
    assert len(set(half_points))==3
    assert max(abs(ctx.weierp(h,**lattice)-e) for h,e in zip(half_points,roots))<ctx.mpf('1e-42')
    sigma=lambda x:ctx.weiersigma(x,**lattice)
    zetas=[ctx.weierzeta(h,**lattice) for h in half_points]
    sigma_h=[sigma(h) for h in half_points]
    eps=[u0[j]*sigma(-z0)*sigma_h[j]/sigma(-z0+half_points[j]) for j in range(3)]

    def one_mode(time,j,conjugate=False):
        h=half_points[j]
        if conjugate:
            return sigma(time-z0-h)*ctx.exp(time*zetas[j])/(eps[j]*sigma(time-z0)*sigma_h[j])
        return eps[j]*sigma(time-z0+h)*ctx.exp(-time*zetas[j])/(sigma(time-z0)*sigma_h[j])

    def sigma_modes(time):
        denominator=sigma(time-z0)
        us=[eps[j]*sigma(time-z0+half_points[j])*ctx.exp(-time*zetas[j])/(denominator*sigma_h[j]) for j in range(3)]
        vs=[sigma(time-z0-half_points[j])*ctx.exp(time*zetas[j])/(eps[j]*denominator*sigma_h[j]) for j in range(3)]
        return us+vs

    def top_rhs(state):
        return [(alpha[2]-alpha[1])*state[1]*state[2],
                (alpha[0]-alpha[2])*state[2]*state[0],
                (alpha[1]-alpha[0])*state[0]*state[1]]

    def canonical_rhs(state):
        a,b,c,d,e,f=state
        return [e*f,d*f,d*e,-b*c,-a*c,-a*b]

    end_time=abs(8*omega1)
    intervals=200
    subdivisions=40
    step=end_time/(intervals*subdivisions)

    def integrate(rhs,initial):
        state=initial[:]
        sampled=[state]
        for n in range(intervals*subdivisions):
            k1=rhs(state)
            k2=rhs([x+step*y/2 for x,y in zip(state,k1)])
            k3=rhs([x+step*y/2 for x,y in zip(state,k2)])
            k4=rhs([x+step*y for x,y in zip(state,k3)])
            state=[x+step*(p+2*q+2*r+s)/6 for x,p,q,r,s in zip(state,k1,k2,k3,k4)]
            if (n+1)%subdivisions==0:
                sampled.append(state)
        return sampled

    times=[end_time*j/intervals for j in range(intervals+1)]
    modes=[sigma_modes(time) for time in times]
    angular=[[scales[j]*state[j] for j in range(3)] for state in modes]
    angular_v=[[-scales[j]*state[j+3] for j in range(3)] for state in modes]
    numeric_top=integrate(top_rhs,S0)
    numeric_modes=integrate(canonical_rhs,u0+[-x for x in u0])
    residual=[]
    for time in [ctx.mpf('0.1'),end_time/5,end_time/2,end_time*ctx.mpf('0.83')]:
        rhs=canonical_rhs(sigma_modes(time))
        for j in range(6):
            derivative=ctx.diff(lambda t:one_mode(t,j%3,j>=3),time)
            residual.append(abs(derivative-rhs[j]))
    error=lambda left,right:max(abs(x-y) for xs,ys in zip(left,right) for x,y in zip(xs,ys))
    K0=sum(alpha[j]*S0[j]**2 for j in range(3))/2
    K2=sum(x*x for x in S0)
    metrics={
        'Sigma initial values':error([modes[0]],[u0+[-x for x in u0]]),
        'Six canonical sigma ODE residuals':max(residual),
        'Angular momentum from u versus from -v':error(angular,angular_v),
        'Sigma versus canonical integration':error(modes,numeric_modes),
        'Sigma versus Euler integration':error(angular,numeric_top),
        'Energy error in sigma solution':max(abs(sum(alpha[j]*S[j]**2 for j in range(3))/2-K0) for S in angular),
        'Squared angular-momentum error':max(abs(sum(x*x for x in S)-K2) for S in angular),
        'Imaginary part of angular momentum':max(abs(ctx.im(x)) for S in angular for x in S),
    }
    assert max(metrics.values())<ctx.mpf('1e-6'),metrics
    assert max(metrics[key] for key in ('Sigma initial values','Six canonical sigma ODE residuals','Angular momentum from u versus from -v','Energy error in sigma solution','Squared angular-momentum error','Imaginary part of angular momentum'))<ctx.mpf('1e-38'),metrics
    return dict(ctx=ctx,times=times,modes=modes,angular=angular,angular_v=angular_v,
                numeric_top=numeric_top,numeric_modes=numeric_modes,metrics=metrics,
                g2=g2,g3=g3,roots=roots,half_points=half_points,z0=z0,
                omega1=omega1,omega2=omega2,end_time=end_time)

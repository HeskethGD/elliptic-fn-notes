"""Duffing projection, sigma solutions, and independent numerical checks."""
import sympy as sp
import mpmath


def derive_duffing():
    u=sp.symbols('u_1:4')
    v=sp.symbols('v_1:4')
    alpha=sp.Symbol('alpha',positive=True)
    H=sp.prod(u)+sp.prod(v)
    field=[sp.diff(H,x) for x in v]+[-sp.diff(H,x) for x in u]
    restriction=dict(zip(v,[-x for x in u]))
    reduced=[f.subs(restriction,simultaneous=True) for f in field[:3]]
    assert all(sp.expand((field[j]+field[j+3]).subs(restriction,simultaneous=True))==0 for j in range(3))
    scale=sp.sqrt(2)*sp.I/sp.sqrt(alpha)
    U,V=scale*u[0],scale*u[1]*u[2]
    along=lambda f:sp.expand(sum(sp.diff(f,u[j])*reduced[j] for j in range(3)))
    constraint=2*u[0]**2-u[1]**2-u[2]**2-1
    assert along(constraint)==0
    assert sp.simplify(along(U)-V)==0
    assert sp.simplify(along(V)+U+alpha*U**3-scale*u[0]*(-constraint))==0
    energy=U**2/2+V**2/2+alpha*U**4/4
    assert sp.simplify(along(energy)-2*u[0]*u[1]*u[2]*constraint/alpha)==0
    U0,V0,D=sp.symbols('U_0 V_0 D',real=True)
    B=1+alpha*U0**2
    lift=[-sp.I*sp.sqrt(alpha/2)*U0,
          sp.sqrt(alpha)*V0/sp.sqrt(D+B),
          -sp.I*sp.sqrt((D+B)/2)]
    assert sp.simplify((U.subs(dict(zip(u,lift)),simultaneous=True)-U0))==0
    assert sp.simplify((V.subs(dict(zip(u,lift)),simultaneous=True)-V0))==0
    numerator=sp.factor(sp.together(constraint.subs(dict(zip(u,lift)),simultaneous=True)))
    assert sp.simplify(numerator-(D**2-B**2-2*alpha*V0**2)/(2*(D+B)))==0
    rho,K,w=sp.symbols('rho K w')
    roots=[-sp.Rational(1,3),sp.Rational(1,6)-D/2,sp.Rational(1,6)+D/2]
    g2=sp.Rational(4,3)+4*alpha*K
    g3=sp.Rational(8,27)+4*alpha*K/3
    cubic=sp.expand(4*sp.prod(w-e for e in roots)).subs(D**2,1+4*alpha*K)
    assert sp.simplify(cubic-(4*w**3-g2*w-g3))==0
    # Independent check from the oscillator energy and rho=-alpha*U^2/2-1/3.
    X=sp.Symbol('X')
    scalar=(alpha**2*X**2*(2*K-X**2-alpha*X**4/2)).subs(X**2,-2*(w+sp.Rational(1,3))/alpha)
    assert sp.simplify(scalar-(4*w**3-g2*w-g3))==0
    return dict(u=u,v=v,alpha=alpha,field=field,reduced=reduced,U=U,V=V,
                constraint=constraint,energy=energy,g2=g2,g3=g3)


def evaluate_duffing_example():
    ctx=mpmath.mp.clone()
    ctx.dps=50
    alpha=ctx.mpf('0.62')
    U0,V0=ctx.mpf('3.234'),ctx.mpf('1.34')
    K=(U0**2+V0**2)/2+alpha*U0**4/4
    D=ctx.sqrt(1+4*alpha*K)
    B=1+alpha*U0**2
    u0=[-ctx.j*ctx.sqrt(alpha/2)*U0,
        ctx.sqrt(alpha)*V0/ctx.sqrt(D+B),-ctx.j*ctx.sqrt((D+B)/2)]
    scale=ctx.j*ctx.sqrt(2/alpha)
    rho0=sum(x*x for x in u0)/3
    roots=[rho0-x*x for x in u0]
    g2=ctx.mpf(4)/3+4*alpha*K
    g3=ctx.mpf(8)/27+4*alpha*K/3
    omega1,omega2=ctx.omega1omega2from(g2=g2,g3=g3)
    lattice=dict(omega1=omega1,omega2=omega2)
    dp0=2*ctx.fprod(u0)
    z0=-ctx.weierpinv(rho0,weierp_prime=dp0,**lattice)
    assert abs(ctx.weierp(-z0,**lattice)-rho0)<ctx.mpf('1e-42')
    assert abs(ctx.weierpprime(-z0,**lattice)-dp0)<ctx.mpf('1e-42')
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
        den=sigma(time-z0)
        return ([eps[j]*sigma(time-z0+half_points[j])*ctx.exp(-time*zetas[j])/(den*sigma_h[j]) for j in range(3)]
                +[sigma(time-z0-half_points[j])*ctx.exp(time*zetas[j])/(eps[j]*den*sigma_h[j]) for j in range(3)])

    def project(state):
        return [scale*state[0],scale*state[1]*state[2]]

    def canonical_rhs(state):
        a,b,c,d,e,f=state
        return [e*f,d*f,d*e,-b*c,-a*c,-a*b]

    def oscillator_rhs(state):
        U,V=state
        return [V,-U-alpha*U**3]

    end_time=abs(8*omega1)
    intervals,subdivisions=200,40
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
            if (n+1)%subdivisions==0:sampled.append(state)
        return sampled

    # Jacobi form, with phase fixed by both U(0) and V(0).
    amplitude=ctx.sqrt((D-1)/alpha)
    frequency=ctx.sqrt(D)
    m=(D-1)/(2*D)
    phase=ctx.ellipf(ctx.acos(U0/amplitude),m)
    if V0>0:phase=-phase

    def jacobi(time):
        x=frequency*time+phase
        return [amplitude*ctx.ellipfun('cn',x,m),
                -amplitude*frequency*ctx.ellipfun('sn',x,m)*ctx.ellipfun('dn',x,m)]

    times=[end_time*j/intervals for j in range(intervals+1)]
    modes=[sigma_modes(t) for t in times]
    oscillator=[project(state) for state in modes]
    oscillator_v=[[-scale*state[3],scale*state[4]*state[5]] for state in modes]
    numeric_oscillator=integrate(oscillator_rhs,[U0,V0])
    numeric_modes=integrate(canonical_rhs,u0+[-x for x in u0])
    jacobi_values=[jacobi(t) for t in times]
    residual=[]
    projected_residual=[]
    for time in [ctx.mpf('0.1'),end_time/5,end_time/2,end_time*ctx.mpf('0.83')]:
        rhs=canonical_rhs(sigma_modes(time))
        for j in range(6):residual.append(abs(ctx.diff(lambda t:one_mode(t,j%3,j>=3),time)-rhs[j]))
        for j in range(2):projected_residual.append(abs(ctx.diff(lambda t:project(sigma_modes(t))[j],time)-oscillator_rhs(project(sigma_modes(time)))[j]))
    error=lambda left,right:max(abs(x-y) for xs,ys in zip(left,right) for x,y in zip(xs,ys))
    metrics={
        'Sigma initial values':error([oscillator[0]],[[U0,V0]]),
        'Six canonical sigma ODE residuals':max(residual),
        'Projected Duffing ODE residuals':max(projected_residual),
        'Projection from u versus from v':error(oscillator,oscillator_v),
        'Sigma versus canonical integration':error(modes,numeric_modes),
        'Sigma versus Duffing integration':error(oscillator,numeric_oscillator),
        'Sigma versus Jacobi solution':error(oscillator,jacobi_values),
        'Oscillator energy error':max(abs((U**2+V**2)/2+alpha*U**4/4-K) for U,V in oscillator),
        'Conserved projection constraint':max(abs(2*s[0]**2-s[1]**2-s[2]**2-1) for s in modes),
        'Imaginary part of oscillator variables':max(abs(ctx.im(x)) for S in oscillator for x in S),
    }
    assert max(metrics.values())<ctx.mpf('1e-6'),metrics
    assert max(v for k,v in metrics.items() if 'integration' not in k)<ctx.mpf('1e-38'),metrics
    return dict(ctx=ctx,times=times,modes=modes,oscillator=oscillator,oscillator_v=oscillator_v,
                numeric_oscillator=numeric_oscillator,numeric_modes=numeric_modes,
                jacobi_values=jacobi_values,metrics=metrics,K=K,g2=g2,g3=g3,end_time=end_time)

"""Jacobi functions as a half-period reduction of the canonical hierarchy."""
import sympy as sp
import mpmath


def derive_jacobi():
    m=sp.Symbol('m',positive=True)
    s,c,d=sp.symbols('s c d')
    u=sp.Matrix([-sp.sqrt(m)*s,sp.I*sp.sqrt(m)*c,sp.I*d])
    jacobi=sp.Matrix([c*d,-s*d,-m*s*c])
    mode_field=sp.Matrix([u[1]*u[2],u[0]*u[2],u[0]*u[1]])
    assert all(sp.simplify(x)==0 for x in u.jacobian([s,c,d])*jacobi-mode_field)
    # The two squared-function identities are exactly the mode invariants.
    identities={c**2:1-s**2,d**2:1-m*s**2}
    assert sp.expand((u[0]**2-u[1]**2).subs(identities)-m)==0
    assert sp.expand((u[0]**2-u[2]**2).subs(identities)-1)==0
    e=[-(1+m)/3,(2*m-1)/3,(2-m)/3]
    g2=4*(m*m-m+1)/3
    g3=4*(m-2)*(m+1)*(2*m-1)/27
    w=sp.Symbol('w')
    assert sp.expand(4*sp.prod(w-x for x in e)-(4*w**3-g2*w-g3))==0
    assert sp.expand(sum(e))==0
    # sn'(0)=1 fixes the sign of u1, including at its initial zero.
    assert mode_field.subs({s:0,c:1,d:1})==sp.Matrix([-sp.sqrt(m),0,0])
    return dict(m=m,u=u,mode_field=mode_field,g2=g2,g3=g3)


def evaluate_jacobi_example():
    ctx=mpmath.mp.clone()
    ctx.dps=50
    m=ctx.mpf('0.2')
    root_m=ctx.sqrt(m)
    omega1=ctx.ellipk(m)
    omega3=ctx.j*ctx.ellipk(1-m)
    # mpmath's omega2 keyword denotes the second generating half-period.
    lattice=dict(omega1=omega1,omega2=omega3)
    g2=4*(m*m-m+1)/3
    g3=4*(m-2)*(m+1)*(2*m-1)/27
    actual=ctx.g2g3from(**lattice)
    assert max(abs(a-b) for a,b in zip(actual,[g2,g3]))<ctx.mpf('1e-44')
    sigma=lambda x:ctx.weiersigma(x,**lattice)
    eta1=ctx.weierzeta(omega1,**lattice)
    eta3=ctx.weierzeta(omega3,**lattice)
    sigma1,sigma3,sigma13=sigma(omega1),sigma(omega3),sigma(omega1+omega3)

    def sigma_jacobi(time):
        denominator=sigma(time-omega3)
        return [-sigma3*sigma(time)*ctx.exp(-time*eta3)/denominator,
                sigma3*sigma(time-omega1)*ctx.exp(time*(eta1-eta3))/(sigma1*denominator),
                sigma3*sigma(time-omega1-omega3)*ctx.exp(time*eta1)/(sigma13*denominator)]

    z0=omega3
    half_points=[omega3,omega1+omega3,omega1]
    zetas=[ctx.weierzeta(h,**lattice) for h in half_points]
    sigma_h=[sigma(h) for h in half_points]
    u0=[ctx.mpf(0),ctx.j*root_m,ctx.j]
    # The first mode vanishes initially: normalise its derivative, not value.
    eps=[root_m*sigma3**2]
    eps.extend(u0[j]*sigma(-z0)*sigma_h[j]/sigma(-z0+half_points[j]) for j in (1,2))

    def one_mode(time,j,conjugate=False):
        if conjugate:
            return sigma(time-z0-half_points[j])*ctx.exp(time*zetas[j])/(eps[j]*sigma(time-z0)*sigma_h[j])
        return eps[j]*sigma(time-z0+half_points[j])*ctx.exp(-time*zetas[j])/(sigma(time-z0)*sigma_h[j])

    def modes(time):
        return [one_mode(time,j) for j in range(3)]+[one_mode(time,j,True) for j in range(3)]

    def project(state):
        return [-state[0]/root_m,-ctx.j*state[1]/root_m,-ctx.j*state[2]]

    def field(state):
        a,b,c,d,e,f=state
        return [e*f,d*f,d*e,-b*c,-a*c,-a*b]

    def jacobi_field(state):
        s,c,d=state
        return [c*d,-s*d,-m*s*c]

    intervals,subdivisions=200,40
    end_time=4*omega1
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

    times=[end_time*j/intervals for j in range(intervals+1)]
    sigma_values=[sigma_jacobi(t) for t in times]
    mode_values=[modes(t) for t in times]
    projected=[project(state) for state in mode_values]
    projected_v=[[state[3]/root_m,ctx.j*state[4]/root_m,ctx.j*state[5]] for state in mode_values]
    direct=[[ctx.ellipfun(name,t,m) for name in ('sn','cn','dn')] for t in times]
    integrated=integrate(jacobi_field,[ctx.mpf(0),ctx.mpf(1),ctx.mpf(1)])
    integrated_modes=integrate(field,u0+[-x for x in u0])
    residual_modes=[]
    residual_jacobi=[]
    for time in (ctx.mpf(0),ctx.mpf('0.31'),end_time/3,end_time*ctx.mpf('0.83')):
        for j,rhs in enumerate(field(modes(time))):
            residual_modes.append(abs(ctx.diff(lambda t:one_mode(t,j%3,j>=3),time)-rhs))
        for j,rhs in enumerate(jacobi_field(sigma_jacobi(time))):
            residual_jacobi.append(abs(ctx.diff(lambda t:sigma_jacobi(t)[j],time)-rhs))
    error=lambda left,right:max(abs(x-y) for xs,ys in zip(left,right) for x,y in zip(xs,ys))
    metrics={
        'Sigma versus native sn, cn, dn':error(sigma_values,direct),
        'Canonical projection versus sigma ratios':error(projected,sigma_values),
        'Projection from u versus from v':error(projected,projected_v),
        'Six canonical sigma ODE residuals':max(residual_modes),
        'Three Jacobi sigma derivative identities':max(residual_jacobi),
        'Sigma versus Jacobi integration':error(sigma_values,integrated),
        'Sigma versus canonical integration':error(mode_values,integrated_modes),
        'sn squared plus cn squared':max(abs(s*s+c*c-1) for s,c,d in sigma_values),
        'dn squared plus m sn squared':max(abs(d*d+m*s*s-1) for s,c,d in sigma_values),
    }
    assert max(metrics.values())<ctx.mpf('1e-6'),metrics
    assert max(v for k,v in metrics.items() if 'integration' not in k)<ctx.mpf('1e-38'),metrics
    return dict(ctx=ctx,m=m,times=times,sigma_values=sigma_values,projected=projected,
                projected_v=projected_v,direct=direct,integrated=integrated,metrics=metrics)

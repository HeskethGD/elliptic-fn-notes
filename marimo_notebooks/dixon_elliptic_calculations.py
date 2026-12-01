"""Dixon equal-mode reduction, third-period sigma solution and checks."""
import sympy as sp
import mpmath


def derive_dixon():
    s,c,alpha,p,w=sp.symbols('s c alpha p w')
    H=(s**3+c**3-p)/3-alpha*s*c
    field=sp.Matrix([sp.diff(H,c),-sp.diff(H,s)])
    assert field==sp.Matrix([c*c-alpha*s,alpha*c-s*s])
    u=sp.symbols('u_1:4'); v=sp.symbols('v_1:4')
    H3=sp.prod(u)+sp.prod(v)-alpha*sum(x*y for x,y in zip(u,v))-p
    equal=dict(zip(u+v,(s,s,s,c,c,c)))
    field3=[sp.diff(H3,x) for x in v]+[-sp.diff(H3,x) for x in u]
    assert [x.subs(equal) for x in field3]==[field[0]]*3+[field[1]]*3
    assert sp.expand(H3.subs(equal)-3*H)==0
    along=lambda f:sp.expand(sp.diff(f,s)*field[0]+sp.diff(f,c)*field[1])
    invariant=s**3+c**3-3*alpha*s*c
    assert along(invariant)==0
    assert along(s*c)==c**3-s**3
    scalar=(p+3*alpha*s*c)**2-4*(s*c)**3
    assert sp.expand((c**3-s**3)**2-scalar).subs(p,invariant).expand()==0
    d=3*alpha**2/4
    g2=27*alpha**4/4+6*alpha*p
    g3=-27*alpha**6/8-9*alpha**3*p/2-p*p
    assert sp.expand(scalar.subs(s*c,d-w)-(4*w**3-g2*w-g3))==0
    assert sp.simplify(4*d**3-g2*d-g3-p*p)==0
    second=sp.simplify(6*d*d-g2/2)
    assert second==-3*alpha*p
    assert sp.simplify(-2*d+(second/p)**2/4-d)==0
    # The rational logarithmic equations integrated in the tutorial.
    x,dx=sp.symbols('x dx')
    s_log=-alpha+(p+3*alpha*x+dx)/(2*x)
    c_log=alpha-(p+3*alpha*x-dx)/(2*x)
    assert sp.simplify(s_log.subs({x:d-w,dx:-sp.Symbol('wp_prime')})
        -(alpha/2+(sp.Symbol('wp_prime')-p)/(2*(w-d))))==0
    assert sp.simplify(c_log.subs({x:d-w,dx:-sp.Symbol('wp_prime')})
        -(-alpha/2+(sp.Symbol('wp_prime')+p)/(2*(w-d))))==0
    return dict(H=H,H3=H3,field=field,invariant=invariant,g2=g2,g3=g3)


def evaluate_dixon_example():
    ctx=mpmath.mp.clone(); ctx.dps=50
    alpha=ctx.mpf('0.4')
    d=3*alpha**2/4
    g2=27*alpha**4/4+6*alpha
    g3=-27*alpha**6/8-9*alpha**3/2-1
    assert abs(g2**3-27*g3**2)>ctx.mpf('1e-20')
    omega1,omega2=ctx.omega1omega2from(g2=g2,g3=g3)
    lattice=dict(omega1=omega1,omega2=omega2)
    xi=ctx.weierpinv(d,weierp_prime=1,**lattice)
    assert abs(ctx.weierp(xi,**lattice)-d)<ctx.mpf('1e-42')
    assert abs(ctx.weierpprime(xi,**lattice)-1)<ctx.mpf('1e-42')
    assert abs(ctx.weierp(2*xi,**lattice)-d)<ctx.mpf('1e-42')
    assert abs(ctx.weierpprime(2*xi,**lattice)+1)<ctx.mpf('1e-42')
    sigma=lambda t:ctx.weiersigma(t,**lattice)
    sigma_xi=sigma(xi)
    gamma=alpha/2-ctx.weierzeta(xi,**lattice)

    def sigma_dixon(time):
        den=sigma(time-xi)
        return [-sigma_xi*sigma(time)*ctx.exp(gamma*time)/den,
                -sigma(time+xi)*ctx.exp(2*gamma*time)/den]

    def canonical_cm(time):
        # Unsimplified canonical v formula, mu=2*z0=2*xi.
        return -sigma(time-2*xi)*ctx.exp(-gamma*time)/(sigma_xi**3*sigma(time-xi))

    def dixon_rhs(state):
        s,c=state
        return [c*c-alpha*s,alpha*c-s*s]

    def canonical_rhs(state):
        u1,u2,u3,v1,v2,v3=state
        return [-alpha*u1+v2*v3,-alpha*u2+v1*v3,-alpha*u3+v1*v2,
                alpha*v1-u2*u3,alpha*v2-u1*u3,alpha*v3-u1*u2]

    end_time=abs(2*omega1)
    intervals,subdivisions=200,40
    step=end_time/(intervals*subdivisions)

    def integrate(rhs,initial):
        state=initial[:]; sampled=[state]
        for n in range(intervals*subdivisions):
            k1=rhs(state)
            k2=rhs([x+step*y/2 for x,y in zip(state,k1)])
            k3=rhs([x+step*y/2 for x,y in zip(state,k2)])
            k4=rhs([x+step*y for x,y in zip(state,k3)])
            state=[x+step*(p+2*q+2*r+s)/6 for x,p,q,r,s in zip(state,k1,k2,k3,k4)]
            if (n+1)%subdivisions==0:sampled.append(state)
        return sampled

    times=[end_time*j/intervals for j in range(intervals+1)]
    values=[sigma_dixon(t) for t in times]
    numeric=integrate(dixon_rhs,[ctx.mpf(0),ctx.mpf(1)])
    numeric_modes=integrate(canonical_rhs,[ctx.mpf(0)]*3+[ctx.mpf(1)]*3)
    canonical_values=[[s]*3+[canonical_cm(t)]*3 for t,(s,c) in zip(times,values)]
    residual=[]; canonical_residual=[]
    for time in (ctx.mpf(0),ctx.mpf('0.2'),end_time/3,end_time*ctx.mpf('0.83')):
        pair=sigma_dixon(time)
        residual.extend(abs(ctx.diff(lambda t:sigma_dixon(t)[j],time)-f) for j,f in enumerate(dixon_rhs(pair)))
        derivatives=[ctx.diff(lambda t:sigma_dixon(t)[0],time)]*3+[ctx.diff(canonical_cm,time)]*3
        state=[pair[0]]*3+[canonical_cm(time)]*3
        canonical_residual.extend(abs(x-y) for x,y in zip(derivatives,canonical_rhs(state)))
    error=lambda left,right:max(abs(x-y) for xs,ys in zip(left,right) for x,y in zip(xs,ys))
    metrics={
        'Sigma initial values':error([values[0]],[[0,1]]),
        'Dixon sigma ODE residuals':max(residual),
        'Six canonical sigma ODE residuals':max(canonical_residual),
        'Canonical cm versus third-period sigma ratio':max(abs(canonical_cm(t)-c) for t,(s,c) in zip(times,values)),
        'Sigma versus Dixon integration':error(values,numeric),
        'Sigma versus canonical integration':error(canonical_values,numeric_modes),
        'Dixon cubic first integral':max(abs(s**3+c**3-3*alpha*s*c-1) for s,c in values),
        'Sigma product versus Weierstrass reduction':max(abs(s*c-(d-ctx.weierp(t-xi,**lattice))) for t,(s,c) in zip(times,values)),
        'Imaginary part of real Dixon solution':max(abs(ctx.im(x)) for pair in values for x in pair),
    }
    assert max(metrics.values())<ctx.mpf('1e-6'),metrics
    assert max(v for k,v in metrics.items() if 'integration' not in k)<ctx.mpf('1e-38'),metrics
    return dict(ctx=ctx,alpha=alpha,times=times,values=values,numeric=numeric,
                numeric_modes=numeric_modes,metrics=metrics,g2=g2,g3=g3,xi=xi)

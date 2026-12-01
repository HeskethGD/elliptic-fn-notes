"""Four-mode lemniscate reduction and quarter-period sigma checks."""
import sympy as sp
import mpmath


def derive_lemniscate():
    u,v,k=sp.symbols('u v k')
    J=-sp.I*(u**4+v**4)/16+sp.I*u*u*v*v/8+sp.I*u*v
    field=[sp.diff(J,v),-sp.diff(J,u)]
    us=sp.symbols('u_1:5'); vs=sp.symbols('v_1:5')
    X=sum(a*b for a,b in zip(us,vs))
    H4=-sp.I*(sp.prod(us)+sp.prod(vs))/4+sp.I*X+sp.I*X**2/32-4*k
    equal=dict(zip(us+vs,(u,)*4+(v,)*4))
    field4=[sp.diff(H4,x) for x in vs]+[-sp.diff(H4,x) for x in us]
    assert all(sp.simplify(f.subs(equal)-field[j//4])==0 for j,f in enumerate(field4))
    assert sp.simplify(H4.subs(equal)-4*(J-k))==0
    C,S=sp.symbols('C S',real=True)
    change={u:C+sp.I*S,v:C-sp.I*S}
    Cdot=sp.simplify((field[0]+field[1]).subs(change)/2)
    Sdot=sp.simplify((field[0]-field[1]).subs(change)/(2*sp.I))
    assert Cdot==-(1+C*C)*S
    assert Sdot==(1+S*S)*C
    invariant=C*C+S*S+C*C*S*S
    assert sp.simplify(J.subs(change)-sp.I*invariant)==0
    assert sp.expand(sp.diff(invariant,C)*Cdot+sp.diff(invariant,S)*Sdot)==0
    x,w=sp.symbols('x w')
    xdot=sp.expand(field[0]*v+u*field[1])
    assert sp.expand(xdot-sp.I*(u**4-v**4)/4)==0
    scalar=16*k*k-32*sp.I*k*x-4*sp.I*(k-4*sp.I)*x*x-4*x**3
    assert sp.expand((xdot**2-scalar.subs(x,u*v)).subs(k,J))==0
    assert sp.expand(scalar.subs({k:sp.I,x:-1-w})-(4*w**3-44*w-56))==0
    # The quarter-period point has wp(kappa)=-1 and wp'(kappa)=4i.
    d,dp=sp.Integer(-1),4*sp.I
    second=6*d*d-sp.Integer(44)/2
    doubled=sp.simplify(-2*d+(second/dp)**2/4)
    assert doubled==-2
    assert 4*doubled**3-44*doubled-56==0
    # sl'^2=1-sl^4 follows on the invariant level.
    assert sp.simplify((Sdot**2-(1-S**4)).subs(C**2,(1-S*S)/(1+S*S)))==0
    return dict(J=J,H4=H4,field=field,Cdot=Cdot,Sdot=Sdot,invariant=invariant)


def evaluate_lemniscate_example():
    ctx=mpmath.mp.clone(); ctx.dps=50
    lattice_pair=ctx.omega1omega2from(g2=44,g3=56)
    lattice=dict(omega1=lattice_pair[0],omega2=lattice_pair[1])
    kappa=ctx.weierpinv(-1,weierp_prime=4*ctx.j,**lattice)
    assert abs(ctx.weierp(kappa,**lattice)+1)<ctx.mpf('1e-42')
    assert abs(ctx.weierpprime(kappa,**lattice)-4*ctx.j)<ctx.mpf('1e-42')
    assert abs(ctx.weierp(2*kappa,**lattice)+2)<ctx.mpf('1e-42')
    assert abs(ctx.weierpprime(2*kappa,**lattice))<ctx.mpf('1e-42')
    z0=2*kappa
    sigma=lambda z:ctx.weiersigma(z,**lattice)
    rate=ctx.weierzeta(kappa,**lattice)+ctx.j
    norm=sigma(-z0)
    norm_u=sigma(-z0+kappa)
    norm_v=sigma(-z0-kappa)

    def sigma_pair(time):
        den=sigma(time-z0)
        return [sigma(time-z0+kappa)*norm*ctx.exp(-time*rate)/(den*norm_u),
                sigma(time-z0-kappa)*norm*ctx.exp(time*rate)/(den*norm_v)]

    def project(pair):
        u,v=pair
        return [(u-v)/(2*ctx.j),(u+v)/2]  # sl, cl

    def canonical_rhs(pair):
        u,v=pair
        return [ctx.j*u*u*v/4+ctx.j*u-ctx.j*v**3/4,
                ctx.j*u**3/4-ctx.j*u*v*v/4-ctx.j*v]

    def real_rhs(pair):
        S,C=pair
        return [(1+S*S)*C,-(1+C*C)*S]

    def four_rhs(state):
        us,vs=state[:4],state[4:]
        total=sum(u*v for u,v in zip(us,vs))
        result_u=[ctx.j*(1+total/16)*us[j]-ctx.j*ctx.fprod(vs[k] for k in range(4) if k!=j)/4 for j in range(4)]
        result_v=[-ctx.j*(1+total/16)*vs[j]+ctx.j*ctx.fprod(us[k] for k in range(4) if k!=j)/4 for j in range(4)]
        return result_u+result_v

    # Two real periods in the sl/cl normalisation, matching the source range.
    end_time=8*ctx.ellipk(-1)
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
    pairs=[sigma_pair(t) for t in times]
    projected=[project(pair) for pair in pairs]
    jacobi=[[ctx.ellipfun('sn',t,-1),ctx.ellipfun('cd',t,-1)] for t in times]
    numeric=integrate(real_rhs,[ctx.mpf(0),ctx.mpf(1)])
    numeric_pair=integrate(canonical_rhs,[ctx.mpf(1)]*2)
    numeric_four=integrate(four_rhs,[ctx.mpf(1)]*8)
    analytic_four=[[u]*4+[v]*4 for u,v in pairs]
    residual_pair=[]; residual_real=[]
    for time in [ctx.mpf(0),ctx.mpf('0.23'),end_time/3,end_time*ctx.mpf('0.83')]:
        residual_pair.extend(abs(ctx.diff(lambda t:sigma_pair(t)[j],time)-f) for j,f in enumerate(canonical_rhs(sigma_pair(time))))
        residual_real.extend(abs(ctx.diff(lambda t:project(sigma_pair(t))[j],time)-f) for j,f in enumerate(real_rhs(project(sigma_pair(time)))))
    error=lambda left,right:max(abs(x-y) for xs,ys in zip(left,right) for x,y in zip(xs,ys))
    metrics={
        'Canonical sigma ODE residuals':max(residual_pair),
        'sl and cl sigma derivative identities':max(residual_real),
        'Sigma versus native Jacobi sn and cd':error(projected,jacobi),
        'Sigma versus sl/cl integration':error(projected,numeric),
        'Sigma versus one-pair integration':error(pairs,numeric_pair),
        'Sigma versus eight canonical equations':error(analytic_four,numeric_four),
        'Lemniscate first integral':max(abs(S*S+C*C+S*S*C*C-1) for S,C in projected),
        'Conjugacy v = conjugate(u)':max(abs(v-ctx.conj(u)) for u,v in pairs),
        'Product versus Weierstrass reduction':max(abs(u*v+1+ctx.weierp(t-z0,**lattice)) for t,(u,v) in zip(times,pairs)),
    }
    assert max(metrics.values())<ctx.mpf('1e-6'),metrics
    assert max(v for k,v in metrics.items() if 'integration' not in k and 'eight canonical' not in k)<ctx.mpf('1e-38'),metrics
    return dict(ctx=ctx,times=times,pairs=pairs,projected=projected,jacobi=jacobi,
                numeric=numeric,metrics=metrics,kappa=kappa,z0=z0,end_time=end_time)

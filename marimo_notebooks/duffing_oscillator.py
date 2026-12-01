import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import numpy as np
    import matplotlib.pyplot as plt
    from marimo_notebooks.duffing_oscillator_calculations import derive_duffing, evaluate_duffing_example
    return derive_duffing, evaluate_duffing_example, mo, np, plt


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # The Duffing oscillator in the elliptic Hamiltonian hierarchy

    The conservative Duffing oscillator
    \[
    U'=V,\qquad V'=-U-\alpha U^3
    \]
    is a projection of the same three-mode reduction that gives the Euler
    top. Here the displacement is proportional to one mode and the velocity
    to the product of the other two. A conserved combination of mode squares
    fixes the coefficient of the linear restoring force.

    ## 1. Select the three-mode member

    Begin with the elliptic hierarchy
    \[
    H=c\left(\prod_{m=1}^N u_m^{\beta_m}+\prod_{m=1}^N v_m^{\beta_m}\right)
      -a_0-\sum_j a_ju_jv_j
      -\frac12\sum_{j,k}a_{j,k}u_jv_ju_kv_k,
    \qquad a_{j,k}=a_{k,j}.
    \]
    Choose $N=3$, $\beta_j=1$, $c=1$ and $a_j=a_{j,k}=0$.
    Hamilton's equations give
    $u_j'=v_kv_l$, $v_j'=-u_ku_l$, with
    $\{j,k,l\}=\{1,2,3\}$. Initial conditions $v_j(0)=-u_j(0)$ select an
    invariant family: on $v=-u$, the derivatives of $u_j+v_j$ vanish.
    The zero-energy condition then gives $a_0=0$, and
    \[
    u_1'=u_2u_3,\qquad u_2'=u_3u_1,\qquad u_3'=u_1u_2,
    \qquad v_j=-u_j.
    \]
    Derivatives throughout are with respect to the same variable $z$; no
    reparameterisation is needed.
    """)
    return


@app.cell
def _(derive_duffing):
    symbolic = derive_duffing()
    return (symbolic,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Derive the oscillator projection

    Seek a projection $U=\Lambda_1u_1$, $V=\Lambda_2u_2u_3$.
    The equation $U'=V$ requires $\Lambda_1=\Lambda_2=\Lambda$.
    The conserved differences
    \[
    c_{12}=u_1^2-u_2^2,\qquad c_{13}=u_1^2-u_3^2
    \]
    then give
    \[
    V'=\Lambda u_1(u_2^2+u_3^2)
       =\frac{2}{\Lambda^2}U^3-(c_{12}+c_{13})U.
    \]
    Comparing coefficients with $V'=-U-\alpha U^3$ yields
    \[
    \Lambda^2=-\frac2\alpha,\qquad c_{12}+c_{13}=1.
    \]
    For the real hardening oscillator take $\alpha>0$ and choose
    $\Lambda=i\sqrt{2}/\sqrt\alpha$. The required projection is
    \[
    \boxed{U=\frac{i\sqrt2}{\sqrt\alpha}u_1,\qquad
           V=\frac{i\sqrt2}{\sqrt\alpha}u_2u_3,\qquad
           2u_1^2-u_2^2-u_3^2=1.}
    \]
    The last relation is an invariant initial-data constraint, rather than
    an additional equation of motion. It fixes the unit coefficient of $U$
    in the restoring force. The energy
    \[
    K=\frac{U^2+V^2}{2}+\frac\alpha4U^4
    \]
    is constant because $K'=V(U+\alpha U^3+V')=0$.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Lift oscillator initial data to the modes

    Given real $U_0=U(0)$ and $V_0=V(0)$, put
    \[
    B=1+\alpha U_0^2,\qquad
    D=\sqrt{B^2+2\alpha V_0^2}=\sqrt{1+4\alpha K}.
    \]
    A consistent initial-data choice is
    \[
    \boxed{\begin{aligned}
    u_1(0)&=-i\sqrt{\frac\alpha2}\,U_0,\\
    u_2(0)&=\frac{\sqrt\alpha\,V_0}{\sqrt{D+B}},\\
    u_3(0)&=-\frac{i}{\sqrt2}\sqrt{D+B},\qquad v_j(0)=-u_j(0).
    \end{aligned}}
    \]
    Their product gives $\Lambda u_2(0)u_3(0)=V_0$.
    Moreover, $u_2(0)^2=(D-B)/2$ and $u_3(0)^2=-(D+B)/2$, so
    $2u_1(0)^2-u_2(0)^2-u_3(0)^2=1$.
    Thus arbitrary real initial data for $\alpha>0$ satisfy the required
    constraint through this lift; the canonical modes are generally complex.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Integrate the canonical sigma solution

    Define $\rho=\tfrac13\sum_j u_j^2$. Since all three squares have
    derivative $2u_1u_2u_3$, the constants
    $e_j=\rho(0)-u_j(0)^2$ satisfy $\sum_j e_j=0$, and
    \[
    u_j^2=\rho-e_j,\qquad
    \rho'^2=4\prod_j(\rho-e_j)=4\rho^3-g_2\rho-g_3.
    \]
    The initial lift gives the particularly simple roots
    \[
    e_1=-\frac13,\qquad e_2=\frac16-\frac D2,\qquad
    e_3=\frac16+\frac D2,
    \]
    and hence
    \[
    g_2=\frac43+4\alpha K,\qquad
    g_3=\frac8{27}+\frac43\alpha K.
    \]
    These are also obtained directly from the oscillator energy by using
    $\rho=-\alpha U^2/2-1/3$ and $\rho'=-\alpha UV$.
    Choose $z_0$ so that
    \[
    \wp(-z_0)=\rho(0),\qquad
    \wp'(-z_0)=2u_1(0)u_2(0)u_3(0).
    \]
    Then $\rho(z)=\wp(z-z_0)$. All elliptic functions below share these
    invariants. Let $h_j=\mu_j-z_0$ be the half-period with
    $\wp(h_j)=e_j$, $\wp'(h_j)=0$. The logarithmic mode equations become
    \[
    \frac{u_j'}{u_j}=
    \frac{\wp'(z-z_0)}{2[\wp(z-z_0)-\wp(h_j)]}
      =\zeta(z-z_0+h_j)-\zeta(z-z_0)-\zeta(h_j).
    \]
    Integrating with $\zeta=(\log\sigma)'$ gives
    \[
    F_j(z)=\frac{\sigma(z-z_0+h_j)}{\sigma(z-z_0)\sigma(h_j)}
              e^{-z\zeta(h_j)},\qquad
    u_j(z)=u_j(0)\frac{F_j(z)}{F_j(0)},\quad v_j(z)=-u_j(z).
    \]
    The oscillator solution follows immediately by projection:
    \[
    \boxed{U(z)=U_0\frac{F_1(z)}{F_1(0)},\qquad
    V(z)=V_0\frac{F_2(z)F_3(z)}{F_2(0)F_3(0)}.}
    \]
    Fixing the sign of $\wp'(-z_0)$ is essential: it makes the three sigma
    factors satisfy the coupled first-order mode equations, rather than
    merely their squared equations. The two projections from the full
    canonical solution agree:
    $U=\Lambda u_1=-\Lambda v_1$ and
    $V=\Lambda u_2u_3=\Lambda v_2v_3$.

    The normalised expressions assume $F_j(0)\ne0$. If an initial mode
    vanishes, use a limit or normalise at another regular point; in particular,
    the formula for $V$ must not be interpreted as identically zero when
    $V_0=0$. Sigma denominators are restricted to regular charts. The
    equilibrium and repeated-root cases require limits, as does the harmonic
    oscillator $\alpha\to0$.
    """)
    return


@app.cell(hide_code=True)
def _(mo, symbolic):
    assert len(symbolic['reduced']) == 3
    mo.md("**Symbolic checks:** the proportional-mode family and projection constraint are invariant, both Duffing equations hold on that constraint, the initial lift is consistent, and the oscillator and mode reductions give the same elliptic cubic.")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.accordion({'Equivalent Jacobi form':mo.md(r"""
    For $\alpha>0$ and $K>0$, set
    \[
    A=\sqrt{\frac{D-1}{\alpha}},\qquad
    \Omega=\sqrt D,\qquad m=\frac{D-1}{2D}.
    \]
    The same trajectory is
    \[
    U(z)=A\operatorname{cn}(\Omega z+\theta,m),\qquad
    V(z)=-A\Omega\operatorname{sn}(\Omega z+\theta,m)
                         \operatorname{dn}(\Omega z+\theta,m).
    \]
    Choose the phase using both initial values:
    $\operatorname{cn}(\theta,m)=U_0/A$ and
    $-A\Omega\operatorname{sn}(\theta,m)\operatorname{dn}(\theta,m)=V_0$.
    The identities $\Omega^2(1-2m)=1$ and
    $2m\Omega^2/A^2=\alpha$ verify the Duffing equation. Here $m$ is the
    Jacobi parameter, not the modulus. This form provides a separate numerical
    check on the projected sigma solution.
    """)})
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Numerical example

    Take $\alpha=0.62$, $U(0)=3.234$ and $V(0)=1.34$.
    The lifted mode data determine the elliptic lattice and sigma constants.
    Over $0\le z\le|8\omega_1|$, black solid and dashed curves show $U,V$
    projected from the $u$ modes; grey curves give the equivalent projection
    from $v$. Black circles and squares show an independent integration of
    the Duffing equations.
    """)
    return


@app.cell
def _(evaluate_duffing_example):
    numerical = evaluate_duffing_example()
    return (numerical,)


@app.cell(hide_code=True)
def _(mo, np, numerical, plt):
    from matplotlib.lines import Line2D
    _ts=np.array([float(t) for t in numerical['times']])
    _u=np.array([[float(x.real) for x in S] for S in numerical['oscillator']])
    _v=np.array([[float(x.real) for x in S] for S in numerical['oscillator_v']])
    _ode=np.array([[float(x.real) for x in S] for S in numerical['numeric_oscillator']])
    _styles=['-','--']
    _markers=['o','s']
    _labels=['$U(z)$','$V(z)$']
    _indices=np.linspace(0,len(_ts)-1,20,dtype=int)
    figure,_ax=plt.subplots(figsize=(11,5.5),constrained_layout=True)
    for _j in range(2):
        _ax.plot(_ts,_u[:,_j],color='black',linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts,_v[:,_j],color='gray',alpha=0.6,linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts[_indices],_ode[_indices,_j],color='black',linestyle='None',marker=_markers[_j],markersize=7)
    _handles=[Line2D([],[],linestyle='None',label='Analytic (u)')]
    _handles.extend(Line2D([],[],color='black',linestyle=_styles[j],lw=1,label=_labels[j]) for j in range(2))
    _handles.append(Line2D([],[],linestyle='None',label='Numeric'))
    _handles.extend(Line2D([],[],color='black',linestyle='None',marker=_markers[j],markersize=7,label=_labels[j]) for j in range(2))
    _ax.legend(handles=_handles,ncol=2,frameon=False)
    _ax.set_xlabel('z',fontsize=14)
    _ax.set_ylabel(r'$U(z),\ V(z)$',fontsize=14)
    _ax.grid(True,linestyle=':',color='gray',alpha=0.5)
    mo.vstack([figure])
    return (figure,)


@app.cell(hide_code=True)
def _(mo, numerical):
    _keys=['Projected Duffing ODE residuals','Projection from u versus from v',
           'Sigma versus Duffing integration','Sigma versus Jacobi solution',
           'Oscillator energy error']
    mo.vstack([
        mo.md("The sigma and Jacobi formulas are evaluated with 50-digit mpmath arithmetic at 201 points. The canonical and Duffing systems are integrated independently using 8000 Runge–Kutta steps. Their discretisation errors are separate from the analytic-evaluation errors."),
        mo.ui.table([{'Check':key,'Maximum absolute error':numerical['ctx'].nstr(numerical['metrics'][key],5)} for key in _keys],selection=None),
    ])
    return


if __name__ == '__main__':
    app.run()

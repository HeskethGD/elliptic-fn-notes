import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import numpy as np
    import matplotlib.pyplot as plt
    from marimo_notebooks.dixon_elliptic_calculations import derive_dixon, evaluate_dixon_example
    return derive_dixon, evaluate_dixon_example, mo, np, plt


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Dixon elliptic functions in the Hamiltonian hierarchy

    The Dixon family is defined here by
    \[
    \operatorname{sm}'=\operatorname{cm}^2-\alpha\operatorname{sm},\qquad
    \operatorname{cm}'=\alpha\operatorname{cm}-\operatorname{sm}^2,
    \qquad (\operatorname{sm},\operatorname{cm})(0)=(0,1).
    \]
    At $\alpha=0$ these are the classical Dixon functions. The linear terms
    retain the more general cubic curve. We derive the family from the
    canonical hierarchy, integrate its product equation, and obtain sigma
    ratios whose distinguished point is a third-period point.

    ## 1. Locate the system in the hierarchy

    Consider
    \[
    H=c\left(\prod_j u_j^{\beta_j}+\prod_j v_j^{\beta_j}\right)
      -a_0-\sum_j a_ju_jv_j
      -\frac12\sum_{j,k}a_{j,k}u_jv_ju_kv_k.
    \]
    Take one pair, $N=1$, weight $\beta_1=3$, coupling $c=1/3$,
    $a_1=\alpha$, $a_{1,1}=0$ and $a_0=p/3$:
    \[
    H_1(u,v)=\frac{u^3+v^3-p}{3}-\alpha uv.
    \]
    Hamilton's equations give
    \[
    u'=v^2-\alpha u,\qquad v'=\alpha v-u^2.
    \]
    The zero-energy condition is the conserved cubic
    \[
    u^3+v^3-3\alpha uv=p.
    \]
    Dixon's initial values set $p=1$, $u=\operatorname{sm}$ and
    $v=\operatorname{cm}$.

    Equivalently, start with the three-mode Hamiltonian
    \[
    H_3=u_1u_2u_3+v_1v_2v_3-\alpha\sum_j u_jv_j-p.
    \]
    Equal initial modes select the invariant family
    $u_1=u_2=u_3=u$, $v_1=v_2=v_3=v$. Deriving the six equations first and
    then identifying the modes gives the same two equations above.
    The restricted Hamiltonian is $H_3=3H_1$; the factor $1/3$ in the
    one-pair representation preserves the original independent variable $z$.
    """)
    return


@app.cell
def _(derive_dixon):
    symbolic = derive_dixon()
    return (symbolic,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Reduce the product to Weierstrass form

    Let $x=uv$. The equations and the conserved cubic give
    \[
    x'=v^3-u^3,\qquad u^3+v^3=p+3\alpha x,
    \]
    and therefore
    \[
    x'^2=(p+3\alpha x)^2-4x^3.
    \]
    Put $d=3\alpha^2/4$ and $x=d-W$. Removing the quadratic term yields
    \[
    W'^2=4W^3-g_2W-g_3,
    \]
    where
    \[
    \boxed{g_2=\frac{27}{4}\alpha^4+6\alpha p,\qquad
    g_3=-\frac{27}{8}\alpha^6-\frac92\alpha^3p-p^2.}
    \]
    Thus $W(z)=\wp(z-z_0)$ and $uv=d-\wp(z-z_0)$.
    For general initial modes, the shift is fixed by both coordinates:
    \[
    \wp(-z_0)=d-u(0)v(0),\qquad
    \wp'(-z_0)=u(0)^3-v(0)^3.
    \]
    All elliptic functions below use these same invariants.

    Choose the distinguished point $\xi$ with
    \[
    \wp(\xi)=d,\qquad \wp'(\xi)=p.
    \]
    When $p\ne0$, the elliptic equation gives
    $\wp''(\xi)=-3\alpha p$. The duplication formula consequently gives
    \[
    \wp(2\xi)=-2d+\frac14\left(\frac{\wp''(\xi)}{\wp'(\xi)}\right)^2=d,
    \qquad \wp'(2\xi)=-p.
    \]
    Hence $2\xi=-\xi$ modulo the period lattice: $3\xi$ is a period.
    This third-period condition replaces the half-period condition in the
    Jacobi reduction.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Integrate the sigma ratios

    Solving for $u^3$ and $v^3$ from their sum and difference gives
    \[
    \frac{u'}u=\frac\alpha2+
       \frac{\wp'(Z)-\wp'(\xi)}{2[\wp(Z)-\wp(\xi)]},\qquad
    \frac{v'}v=-\frac\alpha2+
       \frac{\wp'(Z)+\wp'(\xi)}{2[\wp(Z)-\wp(\xi)]},
    \quad Z=z-z_0.
    \]
    The zeta addition identity converts the fractions to logarithmic sigma
    derivatives. Writing $\gamma=\alpha/2-\zeta(\xi)$, integration gives
    \[
    \begin{aligned}
    u(z)&=\epsilon\frac{\sigma(Z+\xi)}{\sigma(Z)\sigma(\xi)}
                      e^{\gamma z},\\
    v(z)&=\frac1\epsilon\frac{\sigma(Z-\xi)}{\sigma(Z)\sigma(\xi)}
                      e^{-\gamma z}.
    \end{aligned}
    \]
    Their product is $\wp(\xi)-\wp(Z)$ by the sigma product identity.
    The constant $\epsilon$ is fixed by an initial value; the coupled cubic
    products fix its phase.

    Now impose $(u,v)(0)=(0,1)$, so $p=1$. We may choose $z_0=\xi$,
    since $\wp'(-\xi)=-1$. The initial slope $u'(0)=1$ fixes
    $\epsilon=-\sigma(\xi)^2$, yielding
    \[
    u=-\frac{\sigma(\xi)\sigma(z)}{\sigma(z-\xi)}e^{\gamma z},\qquad
    v=-\frac{\sigma(z-2\xi)}{\sigma(\xi)^3\sigma(z-\xi)}e^{-\gamma z}.
    \]
    The normalisation of $v$ follows from
    $\wp'(\xi)=-\sigma(2\xi)/\sigma(\xi)^4=1$.
    Thus the zero initial value of $u$ is handled by its derivative, without
    dividing by $u(0)$.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Use the third-period relation

    To simplify the second ratio, write
    $3\xi=2n\omega_1+2l\omega_3$ and
    $E=n\zeta(\omega_1)+l\zeta(\omega_3)$, with integers $n,l$.
    Zeta duplication and quasi-periodicity give
    \[
    \zeta(2\xi)=2\zeta(\xi)-\frac32\alpha
       =-\zeta(\xi)+2E,
    \qquad \gamma=-\frac23E.
    \]
    Sigma quasi-periodicity therefore converts the numerator
    $\sigma(z-2\xi)$ into a constant times
    $\sigma(z+\xi)e^{3\gamma z}$. Fixing that constant with $v(0)=1$ gives
    the compact Dixon formulas
    \[
    \boxed{\begin{aligned}
    \operatorname{sm}(z)&=-\frac{\sigma(\xi)\sigma(z)}{\sigma(z-\xi)}
                              e^{\gamma z},\\
    \operatorname{cm}(z)&=-\frac{\sigma(z+\xi)}{\sigma(z-\xi)}
                              e^{2\gamma z}.
    \end{aligned}}
    \]
    They satisfy
    \[
    \operatorname{sm}^3+\operatorname{cm}^3
       -3\alpha\operatorname{sm}\operatorname{cm}=1,
    \]
    which reduces to the Fermat cubic when $\alpha=0$. The same functions
    occupy all three $u$ modes and all three $v$ modes respectively, so these
    are also the equal-mode canonical sigma solutions.

    The formulas assume a nonsingular elliptic curve
    $g_2^3-27g_3^2\ne0$ and regular local charts. Zeros of
    $\sigma(z-\xi)$ are poles or require local limits; periods and
    exponential factors must be chosen consistently. No relation
    $v_j\propto u_j$ is imposed in this reduction.
    """)
    return


@app.cell(hide_code=True)
def _(mo, symbolic):
    assert len(symbolic['field'])==2
    mo.md("**Symbolic checks:** the one-pair and equal-mode Hamiltonian equations agree, the cubic first integral is conserved, the product substitution gives the stated invariants, and the distinguished point satisfies the duplication relation for a third-period point.")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Numerical example

    Take $\alpha=0.4$, $\operatorname{sm}(0)=0$ and
    $\operatorname{cm}(0)=1$. The inverse Weierstrass function fixes $\xi$
    using both $\wp(\xi)=3\alpha^2/4$ and $\wp'(\xi)=1$.
    Black solid and dashed lines show the sigma formulas for
    $\operatorname{sm},\operatorname{cm}$; circles and squares show an
    independent integration of their two equations on
    $0\le z\le|2\omega_1|$.
    """)
    return


@app.cell
def _(evaluate_dixon_example):
    numerical = evaluate_dixon_example()
    return (numerical,)


@app.cell(hide_code=True)
def _(mo, np, numerical, plt):
    from matplotlib.lines import Line2D
    _ts=np.array([float(t) for t in numerical['times']])
    _sigma=np.array([[float(x.real) for x in pair] for pair in numerical['values']])
    _ode=np.array([[float(x.real) for x in pair] for pair in numerical['numeric']])
    _styles=['-','--']; _markers=['o','s']
    _labels=[r'$\mathrm{sm}(z)$',r'$\mathrm{cm}(z)$']
    _indices=np.linspace(0,len(_ts)-1,20,dtype=int)
    figure,_ax=plt.subplots(figsize=(11,5.5),constrained_layout=True)
    for _j in range(2):
        _ax.plot(_ts,_sigma[:,_j],color='black',linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts[_indices],_ode[_indices,_j],color='black',linestyle='None',marker=_markers[_j],markersize=7)
    _handles=[Line2D([],[],linestyle='None',label='Sigma')]
    _handles.extend(Line2D([],[],color='black',linestyle=_styles[j],lw=1,label=_labels[j]) for j in range(2))
    _handles.append(Line2D([],[],linestyle='None',label='Numeric'))
    _handles.extend(Line2D([],[],color='black',linestyle='None',marker=_markers[j],markersize=7,label=_labels[j]) for j in range(2))
    _ax.legend(handles=_handles,ncol=2,frameon=False)
    _ax.set_xlabel('z',fontsize=14)
    _ax.set_ylabel('Amplitude',fontsize=14)
    _ax.grid(True,linestyle=':',color='gray',alpha=0.5)
    mo.vstack([figure])
    return (figure,)


@app.cell(hide_code=True)
def _(mo, numerical):
    _keys=['Dixon sigma ODE residuals','Canonical cm versus third-period sigma ratio',
           'Sigma versus Dixon integration','Sigma versus canonical integration',
           'Dixon cubic first integral']
    mo.vstack([
        mo.md("The sigma formulas use 50-digit mpmath arithmetic at 201 points. The two Dixon equations and six canonical equations are integrated independently using 8000 Runge–Kutta steps. The compact third-period formula is also checked against the unsimplified canonical sigma expression."),
        mo.ui.table([{'Check':key,'Maximum absolute error':numerical['ctx'].nstr(numerical['metrics'][key],5)} for key in _keys],selection=None),
    ])
    return


if __name__ == '__main__':
    app.run()

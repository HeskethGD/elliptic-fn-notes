import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import numpy as np
    import matplotlib.pyplot as plt
    from marimo_notebooks.euler_top_calculations import derive_euler, evaluate_euler_example
    return derive_euler, evaluate_euler_example, mo, np, plt


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # The Euler top in the elliptic Hamiltonian hierarchy

    The torque-free Euler top is obtained by restricting a three-mode
    canonical system to an invariant family with $v_j=-u_j$. A constant
    rescaling then gives the body angular-momentum components. The reduction
    also simplifies the canonical sigma solution: its distinguished elliptic
    points become half-periods.

    ## 1. Select the invariant three-mode system

    Start from the elliptic hierarchy
    \[
    H=c\left(\prod_{m=1}^N u_m^{\beta_m}+\prod_{m=1}^N v_m^{\beta_m}\right)
      -a_0-\sum_j a_ju_jv_j
      -\frac12\sum_{j,k}a_{j,k}u_jv_ju_kv_k,
    \qquad a_{j,k}=a_{k,j}.
    \]
    Choose $N=3$, $\beta_j=1$, $c=1$ and $a_j=a_{j,k}=0$. Hamilton's
    equations, derived before restricting the initial data, are
    \[
    u_j'=v_kv_l,\qquad v_j'=-u_ku_l,
    \qquad \{j,k,l\}=\{1,2,3\}.
    \]
    Now impose $v_j(0)=-u_j(0)$. On $v=-u$, the derivatives satisfy
    $(u_j+v_j)'=0$, so uniqueness preserves this relation. The two cubic
    mode products cancel, and the zero-energy condition gives $a_0=0$.
    The restricted equations are therefore
    \[
    \boxed{u_1'=u_2u_3,\qquad u_2'=u_3u_1,\qquad u_3'=u_1u_2,
           \qquad v_j=-u_j.}
    \]
    The modes may be complex even when the angular momentum is real.
    """)
    return


@app.cell
def _(derive_euler):
    symbolic = derive_euler()
    return (symbolic,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Project to the Euler top

    Let $\alpha_j=I_j^{-1}$ be the three inverse principal moments of
    inertia. The body angular momentum satisfies
    \[
    \dot S_1=(\alpha_3-\alpha_2)S_2S_3,\quad
    \dot S_2=(\alpha_1-\alpha_3)S_3S_1,\quad
    \dot S_3=(\alpha_2-\alpha_1)S_1S_2.
    \]
    To match these equations, choose square roots consistently and put
    \[
    p=\sqrt{\alpha_3-\alpha_2},\quad
    q=\sqrt{\alpha_1-\alpha_3},\quad
    r=\sqrt{\alpha_2-\alpha_1},\qquad
    d_1=\frac1{qr},\quad d_2=\frac1{rp},\quad d_3=\frac1{pq}.
    \]
    Then the required projection and its initial-data map are simply
    \[
    \boxed{S_j(t)=d_ju_j(t)=-d_jv_j(t),\qquad
           u_j(0)=\frac{S_j(0)}{d_j},\quad v_j(0)=-\frac{S_j(0)}{d_j}.}
    \]
    No time reparameterisation is needed: $z=t$. For example,
    $d_1/(d_2d_3)=p^2=\alpha_3-\alpha_2$, so
    $\dot S_1=d_1u_2u_3=(\alpha_3-\alpha_2)S_2S_3$; the other two equations
    follow cyclically.

    The constants
    \[
    K_0=\frac12\sum_{j=1}^3\alpha_jS_j^2,\qquad
    K_2=\sum_{j=1}^3S_j^2
    \]
    are the kinetic energy and squared angular-momentum magnitude. Both
    derivatives vanish after substitution of the reduced mode equations.
    The scalings assume distinct $\alpha_j$; the symmetric-top limits require
    a separate choice of coordinates.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Reduce the modes to one elliptic equation

    Each square satisfies $(u_j^2)'=2u_1u_2u_3$, so the differences
    $u_j^2-u_k^2$ are conserved. Define
    \[
    \rho=\frac13\sum_j u_j^2,\qquad
    e_j=\rho(0)-u_j(0)^2.
    \]
    Thus $\sum_j e_j=0$, $u_j^2=\rho-e_j$, and
    \[
    \rho'=2u_1u_2u_3,\qquad
    \rho'^2=4\prod_{j=1}^3(\rho-e_j)=4\rho^3-g_2\rho-g_3,
    \]
    with
    \[
    g_2=-4(e_1e_2+e_1e_3+e_2e_3),\qquad g_3=4e_1e_2e_3.
    \]
    Consequently $\rho(z)=\wp(z-z_0;g_2,g_3)$. The initial conditions fix
    the elliptic point through **both** its coordinates:
    \[
    \wp(-z_0)=\rho(0),\qquad
    \wp'(-z_0)=2u_1(0)u_2(0)u_3(0).
    \]
    The derivative chooses the sign of the inverse of $\wp$ and hence the
    direction of motion. All elliptic functions below use these same
    invariants; their arguments $g_2,g_3$ are suppressed.

    The distinguished points $\mu_j$ in the canonical sigma solution obey
    \[
    \wp(\mu_j-z_0)=u_j(0)v_j(0)+\wp(-z_0)=e_j,
    \qquad \wp'(\mu_j-z_0)=0.
    \]
    Write $h_j=\mu_j-z_0$. For a nonsingular cubic, the $h_j$ are the three
    nonzero half-periods, matched to the roots $e_j$; their labels need not
    coincide with an ordering of the real roots.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Integrate the sigma solution

    Since $u_j^2=\wp(z-z_0)-e_j$,
    \[
    \frac{u_j'}{u_j}=
    \frac{\wp'(z-z_0)}{2[\wp(z-z_0)-\wp(h_j)]}.
    \]
    At a half-period $\wp'(h_j)=0$, so the zeta addition identity gives
    \[
    \frac{u_j'}{u_j}
      =\zeta(z-z_0+h_j)-\zeta(z-z_0)-\zeta(h_j).
    \]
    Using $\zeta=(\log\sigma)'$, define
    \[
    F_j(z)=\frac{\sigma(z-z_0+h_j)}
                    {\sigma(z-z_0)\sigma(h_j)}e^{-z\zeta(h_j)}.
    \]
    The solutions, normalised directly by the initial modes, are
    \[
    \boxed{u_j(z)=u_j(0)\frac{F_j(z)}{F_j(0)},\qquad
           v_j(z)=-u_j(z),\qquad
           S_j(t)=S_j(0)\frac{F_j(t)}{F_j(0)}.}
    \]
    This is the half-period specialisation of the canonical sigma solution,
    with $a_j=0$ and $\mu_j=z_0+h_j$. In multiplicative-constant notation,
    \[
    \begin{aligned}
    u_j(z)&=\epsilon_j F_j(z),\\
    v_j(z)&=\frac1{\epsilon_j}
      \frac{\sigma(z-z_0-h_j)}{\sigma(z-z_0)\sigma(h_j)}
      e^{z\zeta(h_j)},\qquad
    \epsilon_j=\frac{u_j(0)}{F_j(0)}.
    \end{aligned}
    \]
    These two sigma expressions satisfy $v_j=-u_j$. The normalisation and the
    sign of $\wp'(-z_0)$ also fix the coupled product
    $u_1u_2u_3=\wp'(z-z_0)/2$, so the three formulas solve the first-order
    equations together. Independent square-root choices for
    $u_j=\sqrt{\wp-e_j}$ would lose that sign information.

    The displayed initial-value normalisation assumes $F_j(0)\ne0$.
    Initial zeros can be treated by taking limits or normalising at another
    regular point. The elliptic formula assumes $g_2^3-27g_3^2\ne0$;
    repeated-root cases require the corresponding limits. Sigma denominators
    are restricted to regular local charts.
    """)
    return


@app.cell(hide_code=True)
def _(mo, symbolic):
    assert len(symbolic['reduced']) == 3
    mo.md("**Symbolic checks:** the proportional-mode family is invariant, the projection gives all three Euler equations, both mechanical integrals are conserved, and the scalar cubic has the stated Weierstrass invariants.")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Numerical example

    Take
    \[
    (\alpha_1,\alpha_2,\alpha_3)=(0.62,0.37,0.83),\qquad
    \mathbf S(0)=(3.234,1.34,4.14).
    \]
    The lift $u_j(0)=S_j(0)/d_j$, $v_j(0)=-u_j(0)$ fixes the canonical data.
    Over $0\le t\le|8\omega_1|$, black lines show the sigma solution projected
    from $u$, and grey lines show the same projection from $-v$. Black circles,
    squares and triangles show an independent integration of Euler's equations.
    The solid, dashed and dotted curves correspond to $S_1,S_2,S_3$.
    """)
    return


@app.cell
def _(evaluate_euler_example):
    numerical = evaluate_euler_example()
    return (numerical,)


@app.cell(hide_code=True)
def _(mo, np, numerical, plt):
    from matplotlib.lines import Line2D
    _ts=np.array([float(x) for x in numerical['times']])
    _u=np.array([[float(x.real) for x in S] for S in numerical['angular']])
    _v=np.array([[float(x.real) for x in S] for S in numerical['angular_v']])
    _ode=np.array([[float(x.real) for x in S] for S in numerical['numeric_top']])
    _styles=['-','--',':']
    _markers=['o','s','^']
    _indices=np.linspace(0,len(_ts)-1,20,dtype=int)
    figure,_ax=plt.subplots(figsize=(11,5.5),constrained_layout=True)
    for _j in range(3):
        _ax.plot(_ts,_u[:,_j],color='black',linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts,_v[:,_j],color='gray',alpha=0.6,linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts[_indices],_ode[_indices,_j],color='black',linestyle='None',marker=_markers[_j],markersize=7)
    _handles=[Line2D([],[],linestyle='None',label='Analytic (u)')]
    _handles.extend(Line2D([],[],color='black',linestyle=_styles[j],lw=1,label=f'$S_{j+1}(t)$') for j in range(3))
    _handles.append(Line2D([],[],linestyle='None',label='Numeric'))
    _handles.extend(Line2D([],[],color='black',linestyle='None',marker=_markers[j],markersize=7,label=f'$S_{j+1}(t)$') for j in range(3))
    _ax.legend(handles=_handles,ncol=2,frameon=False)
    _ax.set_xlabel('t',fontsize=14)
    _ax.set_ylabel('$S(t)$',fontsize=14)
    _ax.grid(True,linestyle=':',color='gray',alpha=0.5)
    mo.vstack([figure])
    return (figure,)


@app.cell(hide_code=True)
def _(mo, numerical):
    _keys=['Six canonical sigma ODE residuals','Angular momentum from u versus from -v',
           'Sigma versus Euler integration','Energy error in sigma solution',
           'Squared angular-momentum error']
    mo.vstack([
        mo.md("The sigma formulas are evaluated with 50-digit mpmath arithmetic at 201 points. The six canonical equations and the three Euler equations are also integrated independently using 8000 Runge–Kutta steps. Integration error is distinct from sigma-evaluation error."),
        mo.ui.table([{'Check':key,'Maximum absolute error':numerical['ctx'].nstr(numerical['metrics'][key],5)} for key in _keys],selection=None),
    ])
    return


if __name__ == '__main__':
    app.run()

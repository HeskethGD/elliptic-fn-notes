import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import numpy as np
    import matplotlib.pyplot as plt
    from marimo_notebooks.jacobi_elliptic_calculations import derive_jacobi, evaluate_jacobi_example
    return derive_jacobi, evaluate_jacobi_example, mo, np, plt


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Jacobi elliptic functions in the Hamiltonian hierarchy

    The three Jacobi functions arise from a half-period specialisation of
    the canonical sigma solutions. We obtain their differential equations
    from the three-mode Hamiltonian, then reduce its sigma factors to the
    familiar expressions for $\operatorname{sn},\operatorname{cn},\operatorname{dn}$.
    We use the real Jacobi parameter $0<m<1$; the modulus is $k=\sqrt m$.

    ## 1. Select the three-mode reduction

    Start with the elliptic hierarchy
    \[
    H=c\left(\prod_{j=1}^N u_j^{\beta_j}+\prod_{j=1}^N v_j^{\beta_j}\right)
      -a_0-\sum_j a_ju_jv_j
      -\frac12\sum_{j,k}a_{j,k}u_jv_ju_kv_k,
    \qquad a_{j,k}=a_{k,j}.
    \]
    Choose $N=3$, $\beta_j=1$, $c=1$ and $a_j=a_{j,k}=0$.
    Hamilton's equations are $u_j'=v_kv_l$, $v_j'=-u_ku_l$ for
    $\{j,k,l\}=\{1,2,3\}$. The initial conditions $v_j(0)=-u_j(0)$ select
    an invariant family. On it, $H=0$ requires $a_0=0$ and
    \[
    u_1'=u_2u_3,\qquad u_2'=u_3u_1,\qquad u_3'=u_1u_2,
    \qquad v_j=-u_j.
    \]
    Take the particular initial data
    \[
    (u_1,u_2,u_3)(0)=(0,i\sqrt m,i).
    \]
    The two conserved differences are
    $u_1^2-u_2^2=m$ and $u_1^2-u_3^2=1$.
    """)
    return


@app.cell
def _(derive_jacobi):
    symbolic = derive_jacobi()
    return (symbolic,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Identify the Jacobi system

    Define
    \[
    s=-\frac{u_1}{\sqrt m},\qquad
    c=-\frac{iu_2}{\sqrt m},\qquad d=-iu_3.
    \]
    Substitution in the reduced equations gives
    \[
    s'=cd,\qquad c'=-sd,\qquad d'=-msc,
    \qquad (s,c,d)(0)=(0,1,1).
    \]
    These initial-value problems define the Jacobi functions, so
    \[
    \boxed{u_1=-\sqrt m\,\operatorname{sn}(z,m),\quad
    u_2=i\sqrt m\,\operatorname{cn}(z,m),\quad
    u_3=i\operatorname{dn}(z,m),\qquad v_j=-u_j.}
    \]
    In particular the minus sign in $u_1$ is fixed by
    $u_1'(0)=u_2(0)u_3(0)=-\sqrt m$ and
    $\operatorname{sn}'(0,m)=1$. No change of independent variable is needed.
    The conserved mode differences become
    \[
    \operatorname{sn}^2+\operatorname{cn}^2=1,\qquad
    m\operatorname{sn}^2+\operatorname{dn}^2=1.
    \]
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Fix the elliptic curve and its half-periods

    Put $\rho=\tfrac13\sum_j u_j^2$. Since
    $(u_j^2)'=2u_1u_2u_3$, the differences of the squares are constant.
    The chosen initial data give
    \[
    u_1^2=\rho-e_3,\qquad u_2^2=\rho-e_2,\qquad u_3^2=\rho-e_1,
    \]
    where
    \[
    e_1=\frac{2-m}{3},\qquad e_2=\frac{2m-1}{3},\qquad
    e_3=-\frac{1+m}{3}.
    \]
    Hence
    \[
    \rho'^2=4(\rho-e_1)(\rho-e_2)(\rho-e_3)=4\rho^3-g_2\rho-g_3,
    \]
    with
    \[
    g_2=\frac43(m^2-m+1),\qquad
    g_3=\frac4{27}(m-2)(m+1)(2m-1).
    \]
    Use the standard Jacobi normalisation
    \[
    \omega_1=K(m),\qquad \omega_3=iK(1-m),\qquad
    \omega_2=\omega_1+\omega_3,
    \]
    where $K$ is the complete elliptic integral of the first kind.
    The corresponding half-period values are
    $\wp(\omega_j)=e_j$. Since $\rho(0)=e_3$ and $\rho'(0)=0$,
    we may take $z_0=\omega_3$ and
    \[
    \rho(z)=\wp(z-\omega_3).
    \]
    In the canonical sigma solution, write $h_j=\mu_j-z_0$. The three
    points are the half-periods
    \[
    h_1=\omega_3,\qquad h_2=\omega_1+\omega_3,\qquad h_3=\omega_1.
    \]
    Their order follows the mode squares above. All elliptic functions in
    the following formulas use the same $g_2,g_3$.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Integrate the canonical sigma factors

    Each logarithmic mode equation has the form
    \[
    \frac{u_j'}{u_j}
    =\frac{\wp'(z-z_0)}{2[\wp(z-z_0)-\wp(h_j)]}
    =\zeta(z-z_0+h_j)-\zeta(z-z_0)-\zeta(h_j),
    \]
    using $\wp'(h_j)=0$. Integration with $\zeta=(\log\sigma)'$ gives
    \[
    F_j(z)=\frac{\sigma(z-z_0+h_j)}{\sigma(z-z_0)\sigma(h_j)}
                e^{-z\zeta(h_j)},\qquad u_j=\epsilon_jF_j.
    \]
    The other canonical solution is
    \[
    v_j=\frac1{\epsilon_j}
         \frac{\sigma(z-z_0-h_j)}{\sigma(z-z_0)\sigma(h_j)}
         e^{z\zeta(h_j)}.
    \]
    For $j=2,3$, fix $\epsilon_j=u_j(0)/F_j(0)$. The first mode vanishes
    initially, so its constant is fixed by its derivative instead:
    \[
    F_1'(0)=-\frac1{\sigma(\omega_3)^2},\qquad
    \epsilon_1=\sqrt m\,\sigma(\omega_3)^2.
    \]
    This avoids dividing by the zero initial value and retains the correct
    direction of motion. With these constants the full sigma solutions
    satisfy $v_j=-u_j$.

    To express the Jacobi functions directly, write
    $\eta_1=\zeta(\omega_1)$, $\eta_3=\zeta(\omega_3)$ and use
    \[
    \sigma(x+2\omega_a)=-e^{2\eta_a(x+\omega_a)}\sigma(x),\qquad
    \zeta(\omega_1+\omega_3)=\eta_1+\eta_3.
    \]
    Shifting the numerators of $F_2,F_3$ by $2\omega_1$ and fixing their
    initial values gives
    \[
    \boxed{\begin{aligned}
    \operatorname{sn}(z,m)
      &=-\frac{\sigma(\omega_3)\sigma(z)}{\sigma(z-\omega_3)}
          e^{-z\eta_3},\\
    \operatorname{cn}(z,m)
      &=\frac{\sigma(\omega_3)\sigma(z-\omega_1)}
              {\sigma(\omega_1)\sigma(z-\omega_3)}
          e^{z(\eta_1-\eta_3)},\\
    \operatorname{dn}(z,m)
      &=\frac{\sigma(\omega_3)\sigma(z-\omega_1-\omega_3)}
              {\sigma(\omega_1+\omega_3)\sigma(z-\omega_3)}
          e^{z\eta_1}.
    \end{aligned}}
    \]
    These are the same sigma ratios as the canonical modes, with the
    half-period specialisation and their initial amplitudes made explicit.
    The formulas hold on regular charts avoiding zeros of the denominator;
    for real $z$ and $0<m<1$ that denominator is nonzero. The trigonometric
    and hyperbolic cases $m=0,1$ are obtained by limits.
    """)
    return


@app.cell(hide_code=True)
def _(mo, symbolic):
    assert len(symbolic['u'])==3
    mo.md("**Symbolic checks:** the scaling gives the three Jacobi differential equations, the mode invariants give the two squared-function identities, and the cubic has the stated Weierstrass invariants.")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Numerical example

    Take $m=0.2$ and the canonical initial values $(0,i\sqrt{0.2},i)$.
    Over $0\le z\le4K(m)$, black curves show the sigma solution projected
    from $u$, and grey curves show the projection from $v$. Black circles,
    squares and triangles show native mpmath evaluations of
    $\operatorname{sn}$, $\operatorname{cn}$ and $\operatorname{dn}$.
    The direct sigma ratios are also checked against the canonical formulas,
    including their derivative identities at $z=0$.
    """)
    return


@app.cell
def _(evaluate_jacobi_example):
    numerical = evaluate_jacobi_example()
    return (numerical,)


@app.cell(hide_code=True)
def _(mo, np, numerical, plt):
    from matplotlib.lines import Line2D
    _ts=np.array([float(t) for t in numerical['times']])
    _u=np.array([[float(x.real) for x in S] for S in numerical['projected']])
    _v=np.array([[float(x.real) for x in S] for S in numerical['projected_v']])
    _direct=np.array([[float(x.real) for x in S] for S in numerical['direct']])
    _styles=['-','--',':']
    _markers=['o','s','^']
    _labels=[r'$\mathrm{sn}(z,m)$',r'$\mathrm{cn}(z,m)$',r'$\mathrm{dn}(z,m)$']
    _indices=np.linspace(0,len(_ts)-1,20,dtype=int)
    figure,_ax=plt.subplots(figsize=(11,5.5),constrained_layout=True)
    for _j in range(3):
        _ax.plot(_ts,_u[:,_j],color='black',linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts,_v[:,_j],color='gray',alpha=0.6,linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts[_indices],_direct[_indices,_j],color='black',linestyle='None',marker=_markers[_j],markersize=7)
    _handles=[Line2D([],[],linestyle='None',label='Sigma (u)')]
    _handles.extend(Line2D([],[],color='black',linestyle=_styles[j],lw=1,label=_labels[j]) for j in range(3))
    _handles.append(Line2D([],[],linestyle='None',label='Jacobi'))
    _handles.extend(Line2D([],[],color='black',linestyle='None',marker=_markers[j],markersize=7,label=_labels[j]) for j in range(3))
    _ax.legend(handles=_handles,ncol=2,frameon=False)
    _ax.set_xlabel('z',fontsize=14)
    _ax.set_ylabel('Amplitude',fontsize=14)
    _ax.grid(True,linestyle=':',color='gray',alpha=0.5)
    mo.vstack([figure])
    return (figure,)


@app.cell(hide_code=True)
def _(mo, numerical):
    _keys=['Sigma versus native sn, cn, dn','Canonical projection versus sigma ratios',
           'Six canonical sigma ODE residuals','Three Jacobi sigma derivative identities',
           'Sigma versus Jacobi integration']
    mo.vstack([
        mo.md("The sigma and native Jacobi formulas use 50-digit mpmath arithmetic at 201 points. The three Jacobi equations and six canonical equations are also integrated independently using 8000 Runge–Kutta steps; their discretisation error is separate from analytic-evaluation error."),
        mo.ui.table([{'Check':key,'Maximum absolute error':numerical['ctx'].nstr(numerical['metrics'][key],5)} for key in _keys],selection=None),
    ])
    return


if __name__ == '__main__':
    app.run()

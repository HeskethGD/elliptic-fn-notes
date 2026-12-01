import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import numpy as np
    import matplotlib.pyplot as plt
    from marimo_notebooks.lemniscate_calculations import derive_lemniscate, evaluate_lemniscate_example
    return derive_lemniscate, evaluate_lemniscate_example, mo, np, plt


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Lemniscate sine, cosine and exponential in the Hamiltonian hierarchy

    The equal-mode reduction of a four-mode Hamiltonian gives a pair of
    cubic equations. Writing its solutions as
    $u=\operatorname{cl}+i\operatorname{sl}$ and
    $v=\operatorname{cl}-i\operatorname{sl}$ produces lemniscate sine and
    cosine. This analogue of Euler's exponential formula has a sigma-ratio
    solution associated with a quarter-period point.

    ## 1. Select the four-mode system

    Begin with the elliptic hierarchy
    \[
    H=c\left(\prod_j u_j^{\beta_j}+\prod_j v_j^{\beta_j}\right)
      -a_0-\sum_j a_ju_jv_j
      -\frac12\sum_{j,l}a_{j,l}u_jv_ju_lv_l.
    \]
    Choose $N=4$, $\beta_j=1$, $c=-i/4$, $a_j=-i$,
    $a_{j,l}=-i/16$ for every pair of indices, and $a_0=4k$.
    With $X=\sum_j u_jv_j$, this is
    \[
    H_4=-\frac i4\left(\prod_j u_j+\prod_j v_j\right)
          +iX+\frac i{32}X^2-4k.
    \]
    Derive Hamilton's equations first, then select equal initial modes.
    The invariant family $u_j=u$, $v_j=v$ satisfies
    \[
    u'=iu+\frac i4u^2v-\frac i4v^3,\qquad
    v'=-iv-\frac i4uv^2+\frac i4u^3.
    \]
    On this family $H_4=4H_1$, where
    \[
    H_1=\mathcal K-k,\qquad
    \mathcal K=-\frac i{16}(u^4+v^4)+\frac i8u^2v^2+iuv.
    \]
    The one-pair Hamiltonian $H_1$ gives the same equations in the same
    variable $z$. It occupies the weighted $N=1$, $\beta_1=4$ member of the
    hierarchy, with $c=-i/16$, $a_1=-i$, $a_{1,1}=-i/4$ and $a_0=k$.
    Thus the four-mode and weighted one-pair descriptions are connected
    without changing the time variable.
    """)
    return


@app.cell
def _(derive_lemniscate):
    symbolic = derive_lemniscate()
    return (symbolic,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Project to lemniscate sine and cosine

    Set
    \[
    u=C+iS,\qquad v=C-iS,\qquad
    C=\frac{u+v}{2},\quad S=\frac{u-v}{2i}.
    \]
    The canonical equations become
    \[
    S'=(1+S^2)C,\qquad C'=-(1+C^2)S.
    \]
    Initial values $u(0)=v(0)=1$ give $S(0)=0$, $C(0)=1$, and define
    \[
    S=\operatorname{sl}(z),\qquad C=\operatorname{cl}(z).
    \]
    The conserved Hamiltonian is
    \[
    \mathcal K=i(C^2+S^2+C^2S^2),\qquad k=i.
    \]
    Therefore
    \[
    C^2+S^2+C^2S^2=1,\qquad
    C^2=\frac{1-S^2}{1+S^2},\qquad S'^2=1-S^4.
    \]
    This fixes the lemniscate normalisation, including $S'(0)=1$.
    The complex combinations
    \[
    \boxed{u=\operatorname{cl}(z)+i\operatorname{sl}(z),\qquad
           v=\operatorname{cl}(z)-i\operatorname{sl}(z)}
    \]
    are the lemniscate exponentials considered here. For real $z$ the
    solutions satisfy $v=\overline u$ and
    $|u|^2=C^2+S^2=1-C^2S^2$, so their modulus varies along the trajectory.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Reduce the product to its elliptic curve

    Put $x=uv$. Hamilton's equations give
    $x'=i(u^4-v^4)/4$. Eliminating the sum $u^4+v^4$ with
    $\mathcal K=k=i$ gives
    \[
    x'^2=-4x^3-12x^2+32x-16.
    \]
    The substitution $x=-1-W$ removes the quadratic term:
    \[
    W'^2=4W^3-44W-56,\qquad
    uv=-1-\wp(z-z_0;44,56).
    \]
    These invariants belong to the product $uv$. The initial values give
    $\wp(-z_0)=-2$ and $\wp'(-z_0)=0$.

    Define $\kappa$ by both coordinates of its elliptic point:
    \[
    \wp(\kappa)=-1,\qquad \wp'(\kappa)=4i.
    \]
    With $\wp''(\kappa)=6\wp(\kappa)^2-44/2=-16$, duplication gives
    \[
    \wp(2\kappa)=-2,\qquad \wp'(2\kappa)=0.
    \]
    Hence $2\kappa$ is a nonzero half-period and $4\kappa$ is a lattice
    period. We can choose $z_0=2\kappa$, satisfying the initial product
    conditions. All elliptic functions below use $(g_2,g_3)=(44,56)$.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Integrate the quarter-period sigma solution

    The Hamiltonian and the product derivative give
    \[
    \frac{u'}u=-i+\frac{4k+x'}{2x},\qquad
    \frac{v'}v=i+\frac{-4k+x'}{2x}.
    \]
    Substitute $x=\wp(\kappa)-\wp(Z)$, $k=i$ and $Z=z-z_0$:
    \[
    \frac{u'}u=-i+
       \frac{\wp'(Z)-\wp'(\kappa)}{2[\wp(Z)-\wp(\kappa)]},\qquad
    \frac{v'}v=i+
       \frac{\wp'(Z)+\wp'(\kappa)}{2[\wp(Z)-\wp(\kappa)]}.
    \]
    The zeta addition identity converts these fractions into
    \[
    \frac{u'}u=\zeta(Z+\kappa)-\zeta(Z)-\zeta(\kappa)-i,\qquad
    \frac{v'}v=\zeta(Z-\kappa)-\zeta(Z)+\zeta(\kappa)+i.
    \]
    Integrate with $\zeta=(\log\sigma)'$ and normalise at $z=0$:
    \[
    \boxed{\begin{aligned}
    u(z)&=\frac{\sigma(z-z_0+\kappa)\sigma(-z_0)}
                 {\sigma(z-z_0)\sigma(-z_0+\kappa)}
                 e^{-z[\zeta(\kappa)+i]},\\
    v(z)&=\frac{\sigma(z-z_0-\kappa)\sigma(-z_0)}
                 {\sigma(z-z_0)\sigma(-z_0-\kappa)}
                 e^{z[\zeta(\kappa)+i]},\qquad z_0=2\kappa.
    \end{aligned}}
    \]
    The real lemniscate functions follow from the projection:
    \[
    \operatorname{sl}(z)=\frac{u(z)-v(z)}{2i},\qquad
    \operatorname{cl}(z)=\frac{u(z)+v(z)}2.
    \]
    The derivative sign in $\wp'(\kappa)=4i$ is part of the solution; it
    determines the signs of the sigma shifts and exponentials. Period
    representatives must be used consistently, and denominators are
    restricted to regular local charts.
    """)
    return


@app.cell(hide_code=True)
def _(mo, symbolic):
    assert len(symbolic['field'])==2
    mo.md("**Symbolic checks:** the eight-mode equations restrict to the one-pair equations, the projection gives the lemniscate differential equations, the first integral is conserved, and the product substitution gives the cubic with invariants (44, 56).")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.accordion({'Independent Jacobi representation':mo.md(r"""
    In this normalisation,
    \[
    \operatorname{sl}(z)=\operatorname{sn}(z,-1),\qquad
    \operatorname{cl}(z)=\operatorname{cd}(z,-1)
       =\frac{\operatorname{cn}(z,-1)}{\operatorname{dn}(z,-1)}.
    \]
    For example, $\operatorname{dn}^2(z,-1)=1+\operatorname{sn}^2(z,-1)$,
    so the derivative of $\operatorname{sn}$ equals
    $(1+\operatorname{sl}^2)\operatorname{cl}$. The derivative of
    $\operatorname{cd}$ gives the second lemniscate equation.
    Both initial values agree, providing an independent analytic check.
    Here $-1$ is the Jacobi parameter $m$.
    """)})
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Numerical example

    Use $u(0)=v(0)=1$, or equivalently
    $\operatorname{sl}(0)=0$, $\operatorname{cl}(0)=1$.
    Over two real periods, $0\le z\le8K(-1)$, black solid and dashed
    lines show the sigma solutions for $\operatorname{cl}=\operatorname{Re}u$
    and $\operatorname{sl}=\operatorname{Im}u$. Circles and squares show an
    independent integration of the two real equations. The one-pair and
    full four-mode canonical systems are also integrated independently.
    """)
    return


@app.cell
def _(evaluate_lemniscate_example):
    numerical = evaluate_lemniscate_example()
    return (numerical,)


@app.cell(hide_code=True)
def _(mo, np, numerical, plt):
    from matplotlib.lines import Line2D
    _ts=np.array([float(t) for t in numerical['times']])
    _analytic=np.array([[float(pair[1].real),float(pair[0].real)] for pair in numerical['projected']])
    _numeric=np.array([[float(pair[1].real),float(pair[0].real)] for pair in numerical['numeric']])
    _styles=['-','--']; _markers=['o','s']
    _labels=[r'$\mathrm{cl}(z)$',r'$\mathrm{sl}(z)$']
    _indices=np.linspace(0,len(_ts)-1,20,dtype=int)
    figure,_ax=plt.subplots(figsize=(11,5.5),constrained_layout=True)
    for _j in range(2):
        _ax.plot(_ts,_analytic[:,_j],color='black',linestyle=_styles[_j],linewidth=1)
        _ax.plot(_ts[_indices],_numeric[_indices,_j],color='black',linestyle='None',marker=_markers[_j],markersize=7)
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
    _keys=['Canonical sigma ODE residuals','Sigma versus native Jacobi sn and cd',
           'Sigma versus sl/cl integration','Sigma versus eight canonical equations',
           'Lemniscate first integral','Conjugacy v = conjugate(u)']
    mo.vstack([
        mo.md("The sigma and native Jacobi formulas use 50-digit mpmath arithmetic at 201 points. The two real lemniscate equations, two one-pair canonical equations and eight four-mode equations each use 8000 independent Runge–Kutta steps. Discretisation errors are separate from analytic-evaluation errors."),
        mo.ui.table([{'Check':key,'Maximum absolute error':numerical['ctx'].nstr(numerical['metrics'][key],5)} for key in _keys],selection=None),
    ])
    return


if __name__ == '__main__':
    app.run()

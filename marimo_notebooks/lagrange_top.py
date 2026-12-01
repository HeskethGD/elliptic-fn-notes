import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import sympy as sp
    import numpy as np
    import matplotlib.pyplot as plt
    from marimo_notebooks.lagrange_top_derivation import derive_original
    from marimo_notebooks.lagrange_top_numeric import evaluate_case6
    return derive_original, evaluate_case6, mo, np, plt, sp


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # The Lagrange top in the elliptic Hamiltonian hierarchy

    The Lagrange top is a heavy rigid body with a fixed point and two equal
    principal moments of inertia. Its elliptic-function solution can be
    obtained from a three-mode canonical Hamiltonian. We first solve the
    canonical system in Weierstrass sigma functions, then identify the
    combinations of modes that give the angular momentum and orientation of
    the top.

    Throughout, $u_j,v_j$ are independent complex canonical variables.
    Primes denote differentiation with respect to $z$; for the top we take
    $z=t$. All elliptic functions in a given solution share the same invariants
    $g_2,g_3$, which are suppressed in their arguments.

    ## 1. Select the three-mode system

    Consider the elliptic hierarchy
    \[
    H=c\left(\prod_{m=1}^N u_m^{\beta_m}+\prod_{m=1}^N v_m^{\beta_m}\right)
      -a_0-\sum_j a_ju_jv_j
      -\frac12\sum_{j,k}a_{j,k}u_jv_ju_kv_k,
    \qquad a_{j,k}=a_{k,j}.
    \]
    The Lagrange top belongs to the member with $N=3$, $\beta_j=1$,
    $a_{j,k}=0$ and coupling $c=1$:
    \[
    H_3=u_1u_2u_3+v_1v_2v_3-a_0-\sum_{j=1}^3 a_ju_jv_j.
    \]
    Hamilton's equations give, for $\{j,k,l\}=\{1,2,3\}$,
    \[
    u_j'=-a_ju_j+v_kv_l,\qquad
    v_j'=a_jv_j-u_ku_l.
    \]
    We work on $H_3=0$, choosing $a_0$ from the initial data after deriving
    these equations. Unlike the Euler-top reduction, no proportionality
    condition between $u_j$ and $v_j$ is imposed.
    """)
    return


@app.cell(hide_code=True)
def _(derive_original):
    _, d = derive_original()
    return (d,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Integrate the canonical modes

    Put $x_j=u_jv_j$. All three powers satisfy
    $x_j'=v_1v_2v_3-u_1u_2u_3$, so the differences
    $c_{12}=x_1-x_2$ and $c_{13}=x_1-x_3$ are constant. Define
    \[
    b_1=a_1+a_2+a_3,\qquad b_2=-a_0+a_2c_{12}+a_3c_{13}.
    \]
    Since $H_3=0$, the sum of the two cubic mode products is
    $b_1x_1-b_2$. Squaring their difference therefore gives
    \[
    (x_1')^2=(b_1x_1-b_2)^2-4x_1(x_1-c_{12})(x_1-c_{13}).
    \]
    The substitution
    \[
    w=-x_1+\frac{c_{12}+c_{13}}3+\frac{b_1^2}{12}
    \]
    removes the quadratic term and gives $w'^2=4w^3-g_2w-g_3$.
    Coefficient comparison determines $g_2,g_3$, and
    $w(z)=\wp(z-z_0)$.

    Choose $z_0$ and $\mu_j$ by specifying both coordinates of their points
    on this elliptic curve:
    \[
    \begin{aligned}
    \wp(-z_0)&=-\tfrac13\sum_k x_k(0)+\tfrac{b_1^2}{12},&
    \wp'(-z_0)&=\prod_k u_k(0)-\prod_k v_k(0),\\
    \wp(\mu_j-z_0)&=x_j(0)+\wp(-z_0),&
    \wp'(\mu_j-z_0)&=a_0+\sum_k a_k[x_k(0)-x_j(0)].
    \end{aligned}
    \]
    In particular,
    $x_j(z)=\wp(\mu_j-z_0)-\wp(z-z_0)$.
    The logarithmic equation for $u_j$ becomes
    \[
    \frac{u_j'}{u_j}=-a_j+\frac{b_1}{2}
      +\frac{\wp'(z-z_0)-\wp'(\mu_j-z_0)}
             {2[\wp(z-z_0)-\wp(\mu_j-z_0)]}.
    \]
    Use the addition identity
    \[
    \frac{\wp'(X)-\wp'(Y)}{2[\wp(X)-\wp(Y)]}
      =\zeta(X+Y)-\zeta(X)-\zeta(Y),
    \qquad \zeta=\frac{d}{dz}\log\sigma.
    \]
    Integration gives the canonical solutions
    \[
    \boxed{\begin{aligned}
    u_j(z)&=\epsilon_j\frac{\sigma(z-2z_0+\mu_j)}
      {\sigma(z-z_0)\sigma(\mu_j-z_0)}
      e^{z[-\zeta(\mu_j-z_0)-a_j+b_1/2]},\\
    v_j(z)&=\frac1{\epsilon_j}\frac{\sigma(z-\mu_j)}
      {\sigma(z-z_0)\sigma(\mu_j-z_0)}
      e^{z[\zeta(\mu_j-z_0)+a_j-b_1/2]}.
    \end{aligned}}
    \]
    The constants $\epsilon_j$ are fixed by the initial modes. For example,
    when $v_j(0)\ne0$,
    \[
    \epsilon_j=\frac{\sigma(-\mu_j)}
      {v_j(0)\sigma(-z_0)\sigma(\mu_j-z_0)}.
    \]
    They are constrained by the cubic mode products; the three amplitudes
    cannot be chosen independently once all initial modes are prescribed.
    """)
    return


@app.cell
def _(d, mo, sp):
    # Verify the cubic substitution without expanding its long coefficients
    # in the tutorial. The resulting invariants are available for inspection.
    _x, _w, _b1, _b2, _c12, _c13 = sp.symbols('x w b1 b2 c12 c13')
    _f = (_b1*_x-_b2)**2-4*_x*(_x-_c12)*(_x-_c13)
    _shift = (_c12+_c13)/3+_b1**2/12
    _normal = sp.Poly(sp.expand(_f.subs(_x, _shift-_w)), _w)
    assert _normal.coeff_monomial(_w**3) == 4
    assert _normal.coeff_monomial(_w**2) == 0
    _rename = {_b1:d['b'][1], _b2:d['b'][2], _c12:d['c'][1,2], _c13:d['c'][1,3]}
    assert sp.simplify((-_normal.coeff_monomial(_w)).subs(_rename)-d['g2_eq'].rhs) == 0
    assert sp.simplify((-_normal.coeff_monomial(1)).subs(_rename)-d['g3_eq'].rhs) == 0
    mo.accordion({'Computed elliptic invariants':mo.vstack([
        mo.md('$$'+sp.latex(d['g2_eq'])+'$$'),
        mo.md('$$'+sp.latex(d['g3_eq'])+'$$'),
    ])})
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. The Lagrange variables and their elliptic points

    Let $S_j$ be the angular-momentum components and $R_j$ the body components
    of the vertical unit vector. Write $\alpha_1=I_1^{-1}=I_2^{-1}$,
    $\alpha_3=I_3^{-1}$ and $\beta_3=mg\ell$. Here $\beta_3$ denotes the
    gravity coefficient, distinct from the hierarchy weights already fixed
    to one. The equations are
    \[
    \dot{\mathbf S}=\mathbf S\times\boldsymbol\Omega
       +\beta_3\mathbf R\times\mathbf e_3,\qquad
    \dot{\mathbf R}=\mathbf R\times\boldsymbol\Omega,
    \quad \boldsymbol\Omega=(\alpha_1S_1,\alpha_1S_2,\alpha_3S_3).
    \]
    Their conserved quantities are
    \[
    K_0=\tfrac{\alpha_1}{2}(S_1^2+S_2^2)
       +\tfrac{\alpha_3}{2}S_3^2+\beta_3R_3,\quad
    K_1=\mathbf S\cdot\mathbf R,\quad \mathbf R^2=1,\quad S_3=s,
    \]
    where $s=S_3(0)$. To obtain the sigma solution, introduce
    \[
    T_1=S_1+iS_2,\quad T_2=S_1-iS_2,\qquad
    U_1=R_1-iR_2,\quad U_2=R_1+iR_2.
    \]
    With $q=R_3$, their products satisfy
    \[
    T_1T_2=\frac{2K_0-\alpha_3s^2-2\beta_3q}{\alpha_1},\quad
    U_1U_2=1-q^2,\quad
    T_1U_1=K_1-sq+\frac{i\dot q}{\alpha_1},\quad
    T_2U_2=K_1-sq-\frac{i\dot q}{\alpha_1}.
    \]
    Multiplying the last two expressions yields
    \[
    \dot q^2=\alpha_1(1-q^2)(2K_0-\alpha_3s^2-2\beta_3q)
       -\alpha_1^2(K_1-sq)^2.
    \]
    Set
    \[
    d_0=-\frac{\alpha_1(\alpha_1-\alpha_3)s^2}{12}
         -\frac{\alpha_1K_0}{6},\qquad
    q=\frac{2[\wp(t-t_0)-d_0]}{\alpha_1\beta_3}.
    \]
    This puts the nutation cubic into Weierstrass form. The points needed
    for the sigma factors are specified by
    \[
    \begin{array}{c|c|c}
    j&d_j=\wp(\bar\mu_j)&\wp'(\bar\mu_j)\\ \hline
    1&\alpha_1K_0/3-\alpha_1(\alpha_1+2\alpha_3)s^2/12
      &i\alpha_1^2(\alpha_3s^3-2sK_0+2\beta_3K_1)/4\\
    2&d_0+\alpha_1\beta_3/2&i\alpha_1^2\beta_3(K_1-s)/2\\
    3&d_0-\alpha_1\beta_3/2&i\alpha_1^2\beta_3(K_1+s)/2
    \end{array}
    \]
    Specifying $\wp'$ fixes the sign ambiguity in the inverse of $\wp$.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Integrate the Lagrange sigma factors

    The transformed equations are
    \[
    \begin{aligned}
    \dot T_1&=i(\alpha_1-\alpha_3)sT_1-i\beta_3U_2,&
    \dot T_2&=-i(\alpha_1-\alpha_3)sT_2+i\beta_3U_1,\\
    \dot U_1&=i\alpha_3sU_1-i\alpha_1qT_2,&
    \dot U_2&=-i\alpha_3sU_2+i\alpha_1qT_1.
    \end{aligned}
    \]
    Divide by $T_j$ or $U_j$, insert the product relations above and use
    partial fractions. For example, with $X=t-t_0$,
    \[
    \frac{\dot T_1}{T_1}
      =\lambda_1+\frac{\wp'(X)+\wp'(\bar\mu_1)}{2[\wp(X)-d_1]},
    \quad
    \frac{\dot U_1}{U_1}
      =\lambda_2+\lambda_3+
        \sum_{j=2}^3\frac{\wp'(X)+\wp'(\bar\mu_j)}{2[\wp(X)-d_j]},
    \]
    where
    \[
    \lambda_1=is(\alpha_1/2-\alpha_3),\qquad
    \lambda_2=\lambda_3=is(\alpha_3-\alpha_1)/2.
    \]
    The same zeta addition identity integrates each term. Define the compact
    sigma factors
    \[
    \Phi_j^\pm(t)=
      \frac{\sigma(t-t_0\pm\bar\mu_j)}
           {\sigma(t-t_0)\sigma(\bar\mu_j)}
      e^{\mp t\zeta(\bar\mu_j)}.
    \]
    Indeed,
    \[
    \frac{d}{dt}\log\Phi_j^\pm
       =\frac{\wp'(X)\mp\wp'(\bar\mu_j)}{2[\wp(X)-d_j]},
    \qquad \Phi_j^-\Phi_j^+=d_j-\wp(X).
    \]
    Thus all four components are obtained without further quadratures:
    \[
    \boxed{\begin{aligned}
    T_1&=\frac{2\xi_2}{\alpha_1}e^{\lambda_1t}\Phi_1^-,&
    T_2&=\frac{2}{\alpha_1\xi_2}e^{-\lambda_1t}\Phi_1^+,\\
    U_1&=\frac{2i\xi_4}{\alpha_1\beta_3}
           e^{(\lambda_2+\lambda_3)t}\Phi_2^-\Phi_3^-,&
    U_2&=\frac{2i}{\alpha_1\beta_3\xi_4}
           e^{-(\lambda_2+\lambda_3)t}\Phi_2^+\Phi_3^+.
    \end{aligned}}
    \]
    The prefactors follow from $T_1T_2$ and $U_1U_2$. The remaining product
    relations fix
    \[
    \xi_2\xi_4=
    \exp\!\left[t_0\left(\frac{i\alpha_1s}{2}
                         -\sum_{j=1}^3\zeta(\bar\mu_j)\right)\right].
    \]
    This is the compatibility condition for the triple sigma products in the
    Frobenius–Stickelberger identity; it also follows by comparing their
    leading terms as $t\to t_0$. The elliptic points obey
    $\sum_j\bar\mu_j=0$ modulo the period lattice. Their representatives
    and the exponential factors must be chosen consistently.

    Recover the physical components through
    \[
    S_1=\tfrac12(T_1+T_2),\quad S_2=\tfrac1{2i}(T_1-T_2),\quad S_3=s,
    \qquad
    R_1=\tfrac12(U_1+U_2),\quad R_2=\tfrac1{2i}(U_2-U_1),
    \]
    and either the expression for $q$ above or its equivalent sigma form
    \[
    R_3=-\frac{\Phi_2^-\Phi_2^++\Phi_3^-\Phi_3^+}{\alpha_1\beta_3}.
    \]
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Identify the canonical modes and the projection

    The factors in the Lagrange solution have the canonical form. Set
    \[
    \bar u_j=\iota_j e^{\lambda_jt}\Phi_j^-,\qquad
    \bar v_j=\iota_j^{-1}e^{-\lambda_jt}\Phi_j^+.
    \]
    In the canonical sigma formulas take
    \[
    z=t,\quad z_0=t_0,\quad \mu_j=z_0-\bar\mu_j,\quad
    \epsilon_j=-\iota_j.
    \]
    The sigma factors then coincide. Matching the exponents requires
    $-a_j+b_1/2=\lambda_j$, which gives
    \[
    \boxed{a_1=-i(\alpha_1-\alpha_3)s,\qquad
           a_2=a_3=-\tfrac i2\alpha_3s.}
    \]
    The barred and canonical modes are now identical. Choose
    $\iota_1=\xi_2$ and $\iota_2\iota_3=\xi_4$; the triple-product condition
    becomes $\iota_1\iota_2\iota_3=\xi_2\xi_4$. Substitution in $T,U$ gives
    the projection directly:
    \[
    \boxed{\begin{aligned}
    S_1&=(u_1+v_1)/\alpha_1,&
    S_2&=i(v_1-u_1)/\alpha_1,& S_3&=s,\\
    R_1&=i(u_2u_3+v_2v_3)/(\alpha_1\beta_3),&
    R_2&=(v_2v_3-u_2u_3)/(\alpha_1\beta_3),\\
    R_3&=-(u_2v_2+u_3v_3)/(\alpha_1\beta_3).
    \end{aligned}}
    \]
    Differentiating these expressions using Hamilton's equations gives the
    six Lagrange equations. The elliptic invariants also agree under this
    identification, so the two sigma constructions describe the same curve
    and the same time variable.

    To impose $\mathbf R^2=1$, note that
    \[
    \mathbf R^2=\frac{(u_2v_2-u_3v_3)^2}{(\alpha_1\beta_3)^2}.
    \]
    Choose the branch $u_2v_2-u_3v_3=-\alpha_1\beta_3$. For initial top data,
    a convenient local lift is
    \[
    \begin{aligned}
    u_1(0)&=\tfrac{\alpha_1}{2}[S_1(0)+iS_2(0)],&
    v_1(0)&=\tfrac{\alpha_1}{2}[S_1(0)-iS_2(0)],\\
    u_2(0)&=-\tfrac{\alpha_1\beta_3}{2}[iR_1(0)+R_2(0)],&
    v_2(0)&=\frac{R_3(0)+1}{iR_1(0)+R_2(0)},\\
    u_3(0)&=1,&v_3(0)&=\tfrac{\alpha_1\beta_3}{2}[1-R_3(0)].
    \end{aligned}
    \]
    Finally set $a_0=\prod_j u_j(0)+\prod_j v_j(0)-\sum_j a_ju_j(0)v_j(0)$.
    The choice $u_3(0)=1$ fixes a free mode normalisation; $u_3$ still evolves.
    This chart requires $\alpha_1\beta_3\ne0$ and $iR_1(0)+R_2(0)\ne0$.
    Sigma denominators must be nonzero on the selected local branches.
    """)
    return


@app.cell(hide_code=True)
def _(d, mo, sp):
    # Compare the canonical and Lagrange exponents and the two invariant pairs.
    _params = dict(eq.args for eq in d['a123_S03_alpha'])
    _rate = [sp.I*d['S'](0,3)*(d['alpha'][1]/2-d['alpha'][3]),
             sp.I*d['S'](0,3)*(d['alpha'][3]-d['alpha'][1])/2]
    for _j in range(1,4):
        assert sp.simplify((-d['a'][_j]+sum(d['a'][k] for k in range(1,4))/2).subs(_params)-_rate[min(_j-1,1)]) == 0
    assert all(d['epsilon_xi_j_checks'])
    assert sp.simplify(d['lagr_g2_b'].rhs-d['g2_eq_SRTU'].rhs) == 0
    assert sp.simplify(d['lagr_g3_b'].rhs-d['g3_eq_SRTU'].rhs) == 0
    # Check that the compact Phi notation is exactly the expanded sigma result.
    _t, _t0, _g2, _g3 = (d[k] for k in ('t','t0','g2','g3'))
    _sigma, _zeta, _mubar = (d[k] for k in ('sigma','zeta','mubar'))
    _alpha, _beta, _xi = (d[k] for k in ('alpha','beta','xi'))
    def _phi(j, sign):
        return (_sigma(_t-_t0+sign*_mubar[j],_g2,_g3)
                /(_sigma(_t-_t0,_g2,_g3)*_sigma(_mubar[j],_g2,_g3))
                *sp.exp(-sign*_t*_zeta(_mubar[j],_g2,_g3)))
    _compact = [2*_xi[2]/_alpha[1]*sp.exp(_rate[0]*_t)*_phi(1,-1),
                2/(_alpha[1]*_xi[2])*sp.exp(-_rate[0]*_t)*_phi(1,1),
                2*sp.I*_xi[4]/(_alpha[1]*_beta[3])*sp.exp(2*_rate[1]*_t)*_phi(2,-1)*_phi(3,-1),
                2*sp.I/(_alpha[1]*_beta[3]*_xi[4])*sp.exp(-2*_rate[1]*_t)*_phi(2,1)*_phi(3,1)]
    for _formula,_key in zip(_compact,['lagr_dlogT1_sigma','lagr_dlogT2_sigma','lagr_dlogU1_sigma','lagr_dlogU2_sigma']):
        assert sp.simplify(_formula/d[_key].rhs-1) == 0
    mo.md("**Symbolic checks:** the canonical exponents match, all six projected equations hold, and both elliptic invariants agree.")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 6. Numerical example

    Take $\alpha_1=0.62$, $\alpha_3=0.83$, $\beta_3=0.67$ and
    \[
    \mathbf S(0)=(3.234,1.34,4.14),\qquad
    \mathbf R(0)=(0.7,0.5,\sqrt{0.26}).
    \]
    The lift above fixes the canonical initial data. Evaluating the sigma
    solutions over four periods gives the black curves; direct integration
    of Hamilton's equations and the Euler–Poisson equations gives the markers.
    Solid, dashed and dotted lines distinguish components; circles, squares
    and triangles identify their corresponding numerical solutions.
    """)
    return


@app.cell
def _(d, evaluate_case6):
    numerical = evaluate_case6(d)
    return (numerical,)


@app.cell(hide_code=True)
def _(mo, np, numerical, plt):
    from matplotlib.lines import Line2D
    _ts=np.array([float(x) for x in numerical['times']])
    _top=np.array([[float(x.real) for x in ys] for ys in numerical['analytic_top']])
    _ode=np.array([[float(x.real) for x in ys] for ys in numerical['integrated_top']])
    _modes=np.array([[complex(x) for x in ys] for ys in numerical['analytic_modes']])
    _mode_ode=np.array([[complex(x) for x in ys] for ys in numerical['integrated_modes']])
    _indices=np.linspace(0,len(_ts)-1,20,dtype=int)
    _styles=['-','--',':']
    _markers=['o','s','^']
    figure, _axes=plt.subplots(2,2,figsize=(13,8),constrained_layout=True)
    _groups=[(_axes[0,0],_top[:,:2],_ode[:,:2],['$S_1(z)$','$S_2(z)$']),
             (_axes[0,1],_top[:,3:],_ode[:,3:],['$R_1(z)$','$R_2(z)$','$R_3(z)$']),
             (_axes[1,0],np.abs(_modes[:,:3]),np.abs(_mode_ode[:,:3]),['$|u_1(z)|$','$|u_2(z)|$','$|u_3(z)|$'])]
    for _ax,_analytic,_numeric,_labels in _groups:
        for _k,_label in enumerate(_labels):
            _ax.plot(_ts,_analytic[:,_k],linestyle=_styles[_k],linewidth=1,color='black')
            _ax.plot(_ts[_indices],_numeric[_indices,_k],linestyle='None',marker=_markers[_k],markersize=6,color='black')
        _handles=[Line2D([],[],linestyle='None',label='Analytic')]
        _handles.extend(Line2D([],[],color='black',lw=1,linestyle=_styles[k],label=label) for k,label in enumerate(_labels))
        _handles.append(Line2D([],[],linestyle='None',label='Numeric'))
        _handles.extend(Line2D([],[],linestyle='None',marker=_markers[k],color='black',markersize=6,label=label) for k,label in enumerate(_labels))
        _ax.legend(handles=_handles,ncol=2,frameon=False)
    _axes[0,0].set_title('Angular momentum')
    _axes[0,1].set_title('Vertical vector')
    _axes[1,0].set_title('Canonical modes')
    _axes[0,0].set_ylabel('$S(z)$')
    _axes[0,1].set_ylabel('$R(z)$')
    _axes[1,0].set_ylabel('$|u(z)|$')
    _axes[1,1].semilogy(_ts,np.maximum(np.max(np.abs(_top-_ode),axis=1),1e-18),color='black',linestyle='-',linewidth=1,label='top sigma vs ODE')
    _axes[1,1].semilogy(_ts,np.maximum(np.max(np.abs(_modes-_mode_ode),axis=1),1e-18),color='black',linestyle='--',linewidth=1,label='canonical sigma vs ODE')
    _axes[1,1].set_title('Integration discrepancies')
    _axes[1,1].set_ylabel('Maximum absolute error')
    _axes[1,1].legend(frameon=False)
    for _ax in _axes.flat:
        _ax.set_xlabel('z',fontsize=13)
        _ax.grid(True,linestyle=':',color='gray',alpha=0.5)
    mo.vstack([figure])
    return (figure,)


@app.cell(hide_code=True)
def _(mo, numerical):
    _metrics = numerical['metrics']
    _main = ['Canonical sigma ODE residual', 'Top sigma ODE residual',
             'Projected canonical sigma vs top sigma',
             'Top sigma vs integrated Euler-Poisson equations']
    mo.vstack([
        mo.md("The full sigma formulas are evaluated with 50-digit mpmath arithmetic at 201 points. The independent ODE solves use 8000 Runge–Kutta steps; their discretisation error is distinct from the sigma-evaluation error."),
        mo.ui.table([{'Check':key,'Maximum absolute error':numerical['ctx'].nstr(_metrics[key],5)} for key in _main],selection=None),
    ])
    return


if __name__ == '__main__':
    app.run()

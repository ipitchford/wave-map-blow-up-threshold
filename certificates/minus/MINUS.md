# The negative orbit of the one-turn wave map is regular at the vertex

[Replay instructions](README.md) · [Certificate output](expected.log) · [Polynomial data](../plus/sources/series.json)

## 1. Statement and scope

Let \(t\) be physical time and \(u\) the angle. For \(\psi_{\rm phys}=u/r\),
\[
 \psi_{{\rm phys},tt}=\Delta_5\psi_{\rm phys}+N(r,\psi_{\rm phys}),\qquad
 N(y,p)=(2yp-\sin(2yp))/y^3 .
\]
Fix a vertex time \(T\) and put \(\tau=-\log(T-t)\), \(y=r/(T-t)\), \(\psi_{\rm phys}=e^\tau\psi(\tau,y)\). Write \(D=y\partial_y\), \(q=\psi_\tau+\psi+D\psi\) for the scaled velocity and \(X=(\psi,q)\) for the state. The equation is
\[
 \psi_{\tau\tau}+3\psi_\tau+2D\psi_\tau+(D^2+3D+2)\psi-\Delta_5\psi-N(y,\psi)=0 .
\]
The residual \(R[\widetilde\psi]\) is the left side at an approximation \(\widetilde\psi\). Put \(V(\psi)=N_p(y,\psi)=(2-2\cos 2y\psi)/y^2\).

Let \(B\) be the unit ball of \(\mathbb R^5\) and \(\mathcal H_k=H^k_{\rm rad}(B)\times H^{k-1}_{\rm rad}(B)\). The profile \(\psi_1=f_1/y\), its state \(F_1\), the growing rate \(\mu\) and the mode \(E_*=(e_*,(\mu+1+D)e_*)\) with \(e_*(0)=1\) are those of the [positive-branch proof](../plus/PLUS.md), §2.

**Theorem A.** There is exactly one maximal solution \(X^-\) in the backward cone of \((T,0)\) with
\[
 e^{-\mu\tau}(X^-(\tau)-F_1)\to-E_*\quad\text{in }\mathcal H_3\text{ as }\tau\to-\infty .
\]
It is smooth and exists for all \(\tau\). Its physical field is bounded up to the vertex, and it extends smoothly to a neighborhood of \((T,0)\).

The calculation gives the following bounds, rounded outward.

| Quantity | Bound |
|---|---|
| Scaled source for all times up to departure | \(F\le6.8733\cdot10^{-17}\) |
| Accumulated error at arrival | \(Z\le4.01\cdot10^{-7},\ W\le3.37\cdot10^{-7}\) |
| Free wave of the arrival slice, gradient at time \(s\) | at most \(A+Bs\), \(A\le0.229073,\ B\le0.325857\) |
| Lifetime of the comparison solution | at least 1.72507, with the vertex at distance 1 |

Theorem A concerns one orbit. Section 7 describes nearby data. Nothing is asserted about global existence, dispersion, the size of the neighborhood of the vertex, or singularities elsewhere.

## 2. A positive kernel

For a radial function \(d\) on \(\mathbb R^5\) let \(E(x)=x\,d(|x|)\), \(x\in\mathbb R^3\). Then \(\nabla E=d\,I+rd_r\hat x\hat x^\top\), with operator norm
\[
 J(d)=\max(|d|,|d+rd_r|).
\]

**Lemma 1.** Let \(d_{tt}=\Delta_5d+S\) hold smoothly in the backward cone from time \(t_0\). Let \(\mathcal D(t),\mathcal S(t)\) be the suprema of \(J(d),J(S)\) over the slice at time \(t\). Then
\[
 \mathcal D(t)\le A+B(t-t_0)+\int_{t_0}^t(t-s)\mathcal S(s)\,ds,
\]
with \(A=\sup|\nabla E|\) and \(B=\sup_{|\nu|=1}|\partial_\nu\nabla E|+\sup|\nabla E_t|\) on the slice \(t_0\).

**Proof.** For radial \(d\), \(\Delta_3(xd)=x\Delta_5d\). So \(E\) solves the three-dimensional wave equation with source \(xS\), and \(G=\nabla E\) solves it with source \(\nabla(xS)\). With \(M_\rho\) the mean over a sphere of radius \(\rho=t-t_0\), the spherical mean formula reads
\[
 G(t)=M_\rho[G_0+\rho(\partial_\nu G_0+G_1)]+\int_{t_0}^t(t-s)M_{t-s}[\nabla(xS)(s)]\,ds .
\]
Means do not increase a norm, all spheres stay in the cone, and \(|\nabla(xS)|=J(S)\). ∎

**Error equation.** Let \(d=\psi-\widetilde\psi\), \(\widetilde u=\widetilde\psi+D\widetilde\psi\), \(\widetilde V=V(\widetilde\psi)\). The scaled source is \(S=\widetilde Vd+Q-R[\widetilde\psi]\), and
\[
 J(\widetilde Vd)\le V_1J(d),\quad V_1=\widetilde V+|D\widetilde V|,\qquad
 J(Q)\le(16|\widetilde\psi|+4|\widetilde u|)J(d)^2+\tfrac{20}3J(d)^3 .
\]

**Proof.** The first bound is the product rule with \(\widetilde V\ge0\). Put \(a=y\widetilde\psi,\ w=yd\) and \(G=\sin2a+2w\cos2a-\sin(2a+2w)\), so that \(Q=G/y^3\). Then
\[
 Q+DQ=\partial_y(G/y^2)=\frac{G_a\widetilde u+G_w(d+Dd)}{y^2}-\frac{2G}{y^3}.
\]
The Taylor formula and \(|\sin z|\le|z|\) give \(|G|\le y^3(4|\widetilde\psi|d^2+\tfrac43|d|^3)\), \(|G_w|\le y^2(8|\widetilde\psi||d|+4d^2)\) and \(|G_a|\le4y^2d^2\). The quadratic terms add to \(4|\widetilde u|+8|\widetilde\psi|+8|\widetilde\psi|\) and the cubic ones to \(4+\tfrac83\). ∎

With \(\widetilde\psi=0\) this reads \(J(N(\psi))\le\tfrac{20}3J(\psi)^3\).

The constants 16 and 20/3 are sharp in the following sense. For \(p=d=b(1-2y^{2m}/(2m+1))\) with small \(b\), the ratio at \(y=1\) of \(J(Q)\) to \(J(d)^2\max(|p|,|p+Dp|)\) tends to \(80/3\), which is \(16+4\) plus the cubic contribution \(20/3\). The replay uses this family with separate sizes for \(p\) and \(d\).

## 3. A maximum principle and all orders

Near the profile write \(\psi=\psi_1+\sum_{n\ge1}\theta^na_n\) with \(\theta=-e^{\mu\tau}\), \(a_1=e_*\), and
\[
 L_l=D^2+(2l+3)D+(l+1)(l+2)-\Delta_5-V(\psi_1).
\]
The coefficients satisfy \(L_{n\mu}a_n=\) (a polynomial expression in \(a_1,\dots,a_{n-1}\)), and \(L_\mu e_*=0\).

**Lemma 2.** Let \(l\ge0\), let \(e>0\) be smooth and even on \([0,1]\) with \(L_le\ge ce,\ c>0\). If \(\delta\) is smooth and even, then \(\sup(|\delta|/e)\le c^{-1}\sup(|L_l\delta|/e)\).

**Proof.** Put \(\delta=\beta e\). Then
\[
 \frac{L_l(\beta e)}e=-(1-y^2)\beta''-\frac{4\beta'}y+(2l+4)y\beta'-2(1-y^2)\frac{e'}e\beta'+\beta\frac{L_le}e .
\]
At a positive maximum \(y_0\) of \(\beta\) the derivative terms are nonnegative. This is clear for \(0<y_0<1\). At 0 they tend to \(-5\beta''(0)\ge0\). At 1 they add to \(2l\beta'(1)\ge0\), so no boundary condition is needed. Apply this to \(\pm\delta\). ∎

**The constants.** Let \(\widetilde e\) be the stored polynomial for \(e_*\). Since \(L_{n\mu}-L_\mu=(n-1)\mu(2D+(n+1)\mu+3)\), Lemma 2 applies for \(n\ge2\) with weight \(\widetilde e\) and
\[
 c_n=(n-1)\mu\bigl((n+1)\mu+3+\min(2D\widetilde e/\widetilde e)\bigr)-(\text{error of }\widetilde e),\qquad
 \min(2D\widetilde e/\widetilde e)\ge-9.01813 .
\]
Let \(y_m\) be the binary64 number nearest to 0.3. For \(n=1\) the weight is the constant 1 on \([y_m,1]\), where \(V\le4/y^2<(\mu+1)(\mu+2)\), and on \([0,y_m]\) a stored positive polynomial \(\zeta\) with \(L_\mu\zeta\ge0.00828\). The shooting value of the mode at \(y=y_m\) joins the two. For \(n=0\) the stored profile is compared directly with the certified power series of §2 of the positive-branch proof on closed pieces covering \([0,1]\).

**Equation for the errors.** Let \(\widetilde\Psi=\sum_{n\le110}\theta^n\widetilde a_n\) be the stored polynomial, \(a_0=\psi_1\), \(\delta_n=a_n-\widetilde a_n\), \(\rho_n\) the coefficients of \(R[\widetilde\Psi]\) and \(G_j\) those of \(N_p(y,\widetilde\Psi)\). Then
\[
 L_{n\mu}\delta_n=(V(\widetilde\psi_1)-V(\psi_1))\delta_n+\sum_{j=1}^nG_j\delta_{n-j}+Q_n-\rho_n, \tag{3.1}
\]
where \(Q_n\) is the \(\theta^n\) coefficient of \(\delta^2\int_0^1(1-\xi)N_{pp}(y,\widetilde\Psi+\xi\delta)d\xi\). Since \(\delta_0\ne0\), \(Q_n\) contains \(\delta_n\) itself. The recursion therefore does not close by induction on \(n\) alone.

Let \(b_0=17.0738131031\) and \(r=b_0/2\). The number \(b_0\) only sets a scale. No radius of convergence is assumed.

**Lemma 2a.** For \(S_\nu(s)=\sum_{n=0}^\nu s^n\sup(|\delta_n|/\widetilde e)\) and the trial radius \(\mathsf D\approx2.662\cdot10^{-24}\) of the program, \(S_\nu(s)<\mathsf D\) for all \(\nu\) and \(0\le s\le r\). At \(s=r\) the sum is at most \(1.332\cdot10^{-24}\).

**Proof.** Fix \(\nu\). \(S_\nu\) is continuous and nondecreasing, with \(S_\nu(0)<\mathsf D\). Suppose \(S_\nu(s_1)=\mathsf D\) for a first \(s_1\le r\).

1. For \(n\le\nu\), \(Q_n\) involves only \(\delta_0,\dots,\delta_\nu\). The absolute power series of \(N_{pp}\) bounds its coefficients. In each of 700 boxes in \(y\) the numbers \(s_1^n|Q_n|/\widetilde e\) have majorants, valid on the whole box, whose sum over \(n\) is at most \(\kappa=\tfrac12Q_M\mathsf D^2\sup\widetilde e\). Here \(Q_M\) bounds \(N_{pp}\) for arguments up to \(\sum r^n|\widetilde a_n|+1\), and \(\mathsf D\sup\widetilde e<1\) is checked. This includes the terms with \(\delta_n\).
2. For \(2\le n\le\min(220,\nu)\) put \(x_n=s_1^n\sup(|\delta_n|/\widetilde e)\). Lemma 2 gives
\[
 c_nx_n\le s_1^n\sup(|\rho_n|/\widetilde e)+\sum_{j=1}^ns_1^j\sup|G_j|\,x_{n-j}+\kappa .
\]
With \(\kappa\) fixed this is a recursion in \(n\). The orders 0 and 1 are bounded directly.
3. For \(220<n\le\nu\) sum (3.1) over \(n\), using \(1/c_n\le1/c_{221}\). Sources and kernels beyond order 220 have geometric majorants from the disk \(|\theta|\le0.7b_0\). The sum over \(n\) of suprema in \(y\) is at most the sum of the 700 box majorants, so \(\kappa\) enters 700 times. The unknown finite tail returns with a factor at most 0.00298 and is absorbed.
4. The total is at most \(1.332\cdot10^{-24}<\mathsf D\), a contradiction.

The same bounds at \(s=r\) do not depend on \(\nu\). Let \(\nu\to\infty\). ∎

All these bounds are nondecreasing in \(|\theta|\), so they hold on the whole disk \(|\theta|\le r\).

## 4. The first derivative

**Lemma 3.** Let \(l\ge1\), \(\delta\) smooth and even, \(h=(1-y^2)\delta''+(4/y-(2l+4)y)\delta'\). For every \(0<y_0<1\),
\[
 \sup|D\delta|\le\sup|h|\,\max\Bigl(\tfrac15y_0^2(1-y_0^2)^{-l},\ \frac1{2l}+\frac3{4l^2y_0^2}+\frac3{8l^3y_0^4}\Bigr).
\]

**Proof.** With \(m=y^4(1-y^2)^l\), \((m\delta')'=mh/(1-y^2)\), and \(m\delta'\) vanishes at 0 and 1. Integration from 0 gives \(|D\delta|\le\tfrac15y^2(1-y^2)^{-l}\sup|h|\), increasing in \(y\). For the integral from 1 put \(I_k=\int_y^1s^k(1-s^2)^{l-1}ds\) and \(P=(1-y^2)^l\). Integration by parts gives \(I_4\le y^3P/(2l)+(3/2l)I_2\), \(I_2\le yP/(2l)+I_0/(2l)\), and \(I_0\le P/(2ly)\). This gives the second expression, decreasing in \(y\). Use the first for \(y\le y_0\) and the second beyond. ∎

For \(\delta_n\), \(h=((l+1)(l+2)-V(\psi_1))\delta_n-L_l\delta_n\) with \(l=n\mu\). Insert (3.1). The two potential terms combine to \(-V(\widetilde\psi_1)\delta_n\), and every term is bounded in §3. For \(n=0\) the derivative is bounded by direct comparison with the power series.

*The tail.* The program uses the values at \(n=221\) for all \(n>220\), with \(y_0^2=1.35/l\). Both expressions in Lemma 3 are then decreasing in \(l\), since \((1-1.35/l)^{-l}\) decreases. The remaining factor is \(p/q\) with \(p=(l+1)(l+2)+V_0\) and \(q=l^2+(3+g)l-{\rm const}\), \(g\ge-9.01813\). Here \(p-q=\alpha l+\beta\) with \(\alpha,\beta>0\), and \(q/l\) increases, so \(p/q\) decreases.

| Quantity on \(\lvert\theta\rvert\le b_0/2\) | Bound |
|---|---|
| \(\sum r^n\sup\lvert\delta_n\rvert\) | \(1.34\cdot10^{-24}\) |
| \(\sum r^n\sup\lvert D\delta_n\rvert\) | \(1.16\cdot10^{-21}\) |
| \(J\) of the residual, summed | \(2.86\cdot10^{-17}\) |

Let \(M\) be the sum of the unrounded enclosures behind the first two rows. With the unrounded enclosures of \(V_1\), \(c\) and the residual \(\rho\), the scaled source of \(\psi^--\widetilde\Psi\) is at most \(F=V_1M+cM^2+\tfrac{20}3M^3+\rho\le6.8733\cdot10^{-17}\), with suprema over the whole disk.

## 5. From the infinite past to arrival

With \(\theta=-e^{\mu\tau}\) the departure amplitude \(-r\) is reached at \(\tau_0=\mu^{-1}\log(b_0/2)=0.33857\ldots\). The programs and tables use the time \(\tau-\tau_0\) since departure.

### 5.1 The orbit in every \(\mathcal H_k\)

Write \(X=F_1+U\). The equation is \(U'=L_1U+N_1(U)\), or \(U'=L_0U+G(U)\) with the free generator \(L_0\) and \(G(U)=(0,V(\psi_1)U_1)+N_1(U)\).

**Lemma 6.** For some \(r_0>0\) there is an analytic map \(z\mapsto U(z),\ |z|<r_0\), into every complexified \(\mathcal H_k\), with \(U(z)=zE_*+O(z^2)\), such that \(F_1+U(ze^{\mu\tau})\) solves the equation. Every solution with \(e^{-\mu\tau}(X-F_1)\to zE_*\) in \(\mathcal H_3\) is this one. Its first component is \(\psi_1+\sum z^na_n\) with the smooth coefficients of §3.

**Proof.** *\(k=3\).* \(H^3(B)\) is an algebra, so \(N_1\) is holomorphic with quadratic vanishing. By \(\|e^{\tau L_1}\|\le Ke^{\mu\tau}\) the map
\[
 U(z)\mapsto zE_*+\int_{-\infty}^0e^{-\sigma L_1}N_1(U(ze^{\mu\sigma}))d\sigma
\]
contracts on analytic functions with finite \(\sup\|U(z)\|/|z|\) for small \(r_0\). A solution with the stated limit satisfies the same integral equation. To see this, start the variation of constants formula at \(\tau_0\to-\infty\), where the initial error contributes \(o(e^{\mu\tau_0})Ke^{\mu(\tau-\tau_0)}\). This gives uniqueness far back, then forward.

*Higher \(k\).* The free evolution \(S_0\) decays exponentially on every \(\mathcal H_k,\ k\ge3\), and \(U(ze^{\mu\sigma})=O(e^{\mu\sigma})\). So
\[
 U(z)=\int_{-\infty}^0S_0(-\sigma)G(U(ze^{\mu\sigma}))d\sigma .
\]
From \(U_1\in H^3\) follows \(G(U)\in\{0\}\times H^3\subset\mathcal H_4\), analytic in \(z\) with size \(O(|z|e^{\mu\sigma})\). The integral converges in \(\mathcal H_4\), uniformly on compact subsets of the same disk. Repeat for every \(k\).

*Coefficients.* Differentiation along the orbit gives \(\mu zU'(z)=L_1U+N_1(U)\), the recursion of §3. The coefficients lie in every \(\mathcal H_k\), hence are smooth, and Lemma 2 makes the smooth solution unique for \(n\ge2\). ∎

Since \(H^5(B)\subset C^2\) and \(H^4(B)\subset C^1\), \(X^--F_1\to0\) in \(C^2\times C^1\) as \(\tau\to-\infty\).

### 5.2 Persistence of smoothness

**Lemma 7.** Let \(\psi\) be a smooth physical solution for \(t_0\le t<t_1\) in a cone \(|x|\le R_0-t\) with \(R_0>t_1\). If \(\sup J(\psi)\) is bounded there, all derivatives are bounded and \(\psi\) continues past \(t_1\).

**Proof.** \(E=x\psi\) solves the three-dimensional wave equation with source \(xN=E\psi^2g(|E|^2)\), \(g\) entire. From \({\rm div}E=r^{-2}(r^3\psi)_r\),
\[
 \psi(x)=\int_0^1s^2({\rm div}E)(sx)\,ds . \tag{5.1}
\]
Let \(e_m\) be the supremum on a slice of the derivatives of \(E\) of order \(m\). By (5.1), derivatives of \(\psi\) of order \(m\) are at most \(Ce_{m+1}\). Suppose \(e_1,\dots,e_m\) are bounded, \(m\ge1\), and apply \(\partial^\alpha,\ |\alpha|=m+1\), to the source.

* Terms with at most \(m-1\) derivatives on each \(\psi\) are at most \(C(1+e_{m+1})\).
* If all \(m+1\) derivatives fall on one \(\psi\), the term is \(2\psi^2g\cdot x\,\partial^\alpha\psi\), and \(x\,\partial^\alpha\psi=\partial^\alpha E-\sum_j\alpha_j\mathbf e_j\partial^{\alpha-\mathbf e_j}\psi\). Again the bound is \(C(1+e_{m+1})\), without loss of a derivative.
* If \(m\) derivatives fall on one \(\psi\) and one elsewhere, the other factors are bounded unless \(m=1\) and both factors are derivatives of \(\psi\). In that case \(E\,\partial_i\psi\,\partial_j\psi=\psi(x\,\partial_i\psi)\partial_j\psi\), and \(x\,\partial_i\psi=\partial_iE-\mathbf e_i\psi\) is bounded.

The spherical mean formula gives \(e_{m+1}(t)\le C+C\int(t-s)(1+e_{m+1}(s))ds\), and the integral growth inequality bounds \(e_{m+1}\). Time derivatives follow from the time derivative of the formula and from the equation. So \(\psi\) is smooth up to the closed slice \(t_1\). Extend that slice smoothly, solve locally and use finite speed. ∎

### 5.3 The series is the orbit

**Lemma 8.** \(X^-\) exists while \(e^{\mu\tau}\le r\), and there \(\psi^-=\psi_1+\sum\theta^na_n\), \(\theta=-e^{\mu\tau}\).

**Proof.** Let \((-z_*,0)\) be the largest interval on which the orbit \(\mathcal W(z)=F_1+U(z)\) continues as a smooth solution.

1. Take \(z_0\) in the disk of Lemma 6 and \(z=z_0e^{\mu s}\). For complex \(\zeta\) near 1, \(\mathcal W(\zeta z_0)\) is analytic in \(\zeta\), and \(\mathcal W(\zeta z)\) is its image under the flow for the time \(s\). The nonlinearity is holomorphic on \(\mathcal H_3\), so by finitely many steps of the contraction argument the flow is holomorphic in the data. Hence \(\mathcal W\) is analytic near every point of \((-z_*,0)\).
2. For fixed \(y\), point evaluation is continuous on \(H^3\). By Lemma 2a, \(\sum z^na_n(y)\) is analytic for \(|z|<r\). The two agree near 0 and therefore on \((-\min(z_*,r),0]\).
3. By §§3–4, \(\sum r^n\sup|a_n|\) and \(\sum r^n\sup|Da_n|\) are finite. So \(\sup J(\psi^-)\) stays bounded for \(|z|<\min(z_*,r)\). If \(z_*\le r\), Lemma 7 continues the solution past \(-z_*\), a contradiction. Continuity gives the endpoint \(|z|=r\). ∎

### 5.4 One scalar system

**Lemma 4.** Suppose the scaled source satisfies \(J(S)\le F\) for all \(\tau\le\tau_0\), and \(d\) and the scaled velocity error are bounded in \(C^2\) and \(C^1\) as \(\tau\to-\infty\). Then for \(t\ge t_0\)
\[
 \mathcal D(t)\le\tfrac12Fe^{\tau_0}+\tfrac12Fe^{2\tau_0}(t-t_0)+\int_{t_0}^t(t-s)\mathcal S(s)ds .
\]

**Proof.** Apply Lemma 1 from \(\tau_1\to-\infty\). In physical units \(A=O(e^{\tau_1})\), \(B=O(e^{2\tau_1})\) and \(t-t_1\le e^{-\tau_1}\), so the free part vanishes in the limit. The physical source is at most \(Fe^{3\tau}\) and \(dt=e^{-\tau}d\tau\). Now \(\int_{-\infty}^{\tau_0}e^{2\tau}d\tau=e^{2\tau_0}/2\) and \(\int_{-\infty}^{\tau_0}(e^{-\tau}-e^{-\tau_0})e^{2\tau}d\tau=e^{\tau_0}/2\). ∎

Both factors \(\tfrac12\) are attained by \(d=F/(2(T-t))\). The boundedness hypothesis holds by Lemma 6 with \(k=5\). No quantitative bound on second derivatives of the departure error is needed.

**Comparison.** Let \(x(t)\) be the majorant and \(Z=e^{-\tau}x,\ W=e^{-2\tau}x'\). Then \(J(d)\le Z\) in scaled units, where
\[
 Z'=-Z+W,\qquad W'=-2W+(v+cZ+\tfrac{20}3Z^2)Z+\rho,\qquad Z(\tau_0)=W(\tau_0)=F/2, \tag{5.2}
\]
with \(v\ge\sup V_1\), \(c\ge\sup(16|\widetilde\psi|+4|\widetilde u|)\), \(\rho\ge\sup J(R[\widetilde\psi])\). Positivity of the kernel makes the comparison valid and monotone in \(v,c,\rho\).

On each quarter step these are constants. Replace \(cZ+\tfrac{20}3Z^2\) by its value at a trial bound \(Z_m\). The linear system has nonnegative off-diagonal entries, so \(Z,W\ge0\), and \((e^\tau Z)'=e^\tau W\ge0\) gives \(Z(s)\le e^\eta Z(\eta)\) for \(0\le s\le\eta\). The test \(e^\eta Z(\eta)<Z_m\) excludes a first crossing of \(Z_m\).

**Approximation.** On each of 80 steps of length 0.02, \(\widetilde\psi=\sum_{k\le46}p_k(x)(\tau-\tau_i)^k\) with \(p_k\) of degree 80 in \(x\), where \(y^2=\epsilon\vartheta/(1+\epsilon-\vartheta),\ \vartheta=(1+x)/2,\ \epsilon=0.08\). It does not matter how \(p_k\) was found. The residual is bounded with the following estimate.

**Lemma 9.** Let \(f\) be analytic on the closed ellipse with foci \(\pm1\) and semiaxis sum \(1/\kappa>1\), with \(|f|\le\mathsf E\) there and \(|f|\le\mathsf m\) at the \(K\) zeros of \(T_K\). Put \(\Lambda=1+\tfrac2\pi\log K\). Then on \([-1,1]\)
\[
 |f|\le\Lambda\mathsf m+4\mathsf E\sum_{k\ge K}\kappa^k,\qquad |f'|\le K^2\Lambda\mathsf m+4\mathsf E\sum_{k\ge K}k^2\kappa^k .
\]

**Proof.** The interpolant of degree \(K-1\) is at most \(\Lambda\mathsf m\), and its derivative at most \((K-1)^2\Lambda\mathsf m\). The coefficients of \(f=\sum c_kT_k\) satisfy \(|c_k|\le2\mathsf E\kappa^k\). At the nodes \(T_k,\ k\ge K\), agrees with 0 or \(\pm T_j\) for some \(j<K\). So the interpolation error is at most \(\sum_{k\ge K}2|c_k|\), and its derivative at most \(\sum_{k\ge K}2k^2|c_k|\). ∎

Both \(\mathsf m\) and \(\mathsf E\) must bound the same function. Write \(R=R_M+T\), where \(R_M\) contains the powers of \(t=\tau-\tau_i\) up to \(M=90\). Since \(M\ge46\), \(T\) comes only from \(N(y,\widetilde\psi)\). The lemma is applied to \(f=R_M(\tau,\cdot)\) at each fixed time of the step, with \(K=260\) and \(1/\kappa=1.2\). Two estimates are used, both from \(|z-\sin z|\le\tfrac16|z|^3\cosh|z|\) and the bounds for the coefficients of a power series on a circle.

* *At the nodes* the coefficients of \(R_M\) are enclosed, and the sum of their absolute values times \(h^n\) gives \(\mathsf m\).
* *On the ellipse*, covered by 400 arcs, \(|R|\) is bounded on each arc for all \(0\le t\le h\) at once, with the whole function \(N\). On the circle \(|t|=2h\), \(|\widetilde\psi|\le P_2=\sum_k(2h)^k\sup_{\rm arc}|p_k|\). With \(Y_2=\sup_{\rm arc}|y|\) this gives for \(0\le t\le h\)
\[
 |T|\le\sum_{n>M}2^{-n}\,\tfrac43P_2^3\cosh(2Y_2P_2)=2^{-M}\,\tfrac43P_2^3\cosh(2Y_2P_2) .
\]
\(\mathsf E\) is the largest sum of the two bounds over the arcs, so \(|R_M|\le\mathsf E\) on the ellipse.
* *The rest on \([0,1]\).* On \(|t|=3h\) let \(P\) and \(P'\) bound \(|\widetilde\psi|\) and \(|D\widetilde\psi|\). There \(|N|\le\tfrac43P^3\cosh2P\). The derivative satisfies \(|D[N(y,\widetilde\psi)]|\le(4P^2P'+4P^3)\cosh2P\), because \(|N_p|\le4P^2\cosh2P\) and the explicit derivative \(D N\) at fixed \(\widetilde\psi\) is \(y^{-3}\) times a series in \(z=2y\widetilde\psi\) starting with \(-z^5/60\), with coefficients \((2j-2)/(2j+1)!\) in absolute value. So \(T_0=2P^3\cosh(2P)3^{-M-1}\) and \(T_1=6(P^2P'+P^3)\cosh(2P)3^{-M-1}\) bound \(|T|\) and \(|DT|\) for \(0\le t\le h\).

With \(\sup|R_M|\) and \(\sup|\partial_xR_M|\) from the lemma,
\[
 J(R)\le\sup|R_M|+(1+\epsilon)\sup|\partial_xR_M|+T_0+T_1,
\]
since \(0\le y\,dx/dy\le1+\epsilon\).

At the start of a step the mismatch \((j_0,j_1)\) of field and velocity is a free wave. Lemma 1 adds \(\sup|\nabla(xj_0)|\) to \(Z\) and \(\sup_\nu|\partial_\nu\nabla(xj_0)|+\sup|\nabla(xj_1)|\) to \(W\).

| \(\tau-\tau_0\) | \(\widetilde\psi(0)\) | \(\sup V_1\) on the step | \(Z\le\) | \(W\le\) |
|---:|---:|---:|---:|---:|
| 0.02 | 15.393 | 1369.4 | \(9.14\cdot10^{-13}\) | \(8.90\cdot10^{-11}\) |
| 0.22 | 9.537 | 549.5 | \(6.67\cdot10^{-10}\) | \(1.55\cdot10^{-8}\) |
| 0.52 | 3.412 | 69.3 | \(4.61\cdot10^{-8}\) | \(4.15\cdot10^{-7}\) |
| 1.02 | 0.698 | 3.35 | \(3.08\cdot10^{-7}\) | \(7.53\cdot10^{-7}\) |
| 1.60 | 0.179 | 0.23 | \(4.01\cdot10^{-7}\) | \(3.37\cdot10^{-7}\) |

### 5.5 Arrival

Use units in which the remaining time at the arrival slice \(\tau-\tau_0=1.60\) is 1, and let \(s\) be the time from arrival. Let \(E^{\rm fr}\) be the free wave whose data at \(s=0\) are those of the exact \(E=x\psi^-\). Put
\[
 t_*(A,B)=\int_A^\infty\frac{d\mathsf Y}{\sqrt{B^2+\frac{10}3(\mathsf Y^4-A^4)}},
\]
the lifetime of \(\mathsf Y''=\tfrac{20}3\mathsf Y^3,\ \mathsf Y(0)=A,\ \mathsf Y'(0)=B\). It is continuous in \(A,B>0\).

**Lemma 5a.** Let \(\widetilde E=x\widetilde\psi\) at arrival, \(A=\sup|\nabla\widetilde E|+Z\) and \(B=\sup_\nu|\partial_\nu\nabla\widetilde E|+\sup|\nabla\widetilde E_s|+W\). Then
\[
 \sup_{|x|\le1-s}|\nabla E^{\rm fr}(s,x)|\le A+Bs\qquad(0\le s\le1). \tag{5.3}
\]

**Proof.** \(E^{\rm fr}\) is the free wave of \(\widetilde E\), bounded by Lemma 1, plus the free wave of the error \(xd\). Start the integral formula for \(xd\) at a time tending to \(-\infty\), where the free part vanishes as in Lemma 4. The gradient of its free continuation from arrival is
\[
 \int_{-\infty}^0(s-\sigma)M_{s-\sigma}[\nabla(xS)(\sigma)]d\sigma
\]
plus the gradients of the free waves of the earlier jumps. The norm of the integral is at most \(\int(s-\sigma)\mathcal S(\sigma)d\sigma\), and each jump contributes an affine function of \(s\). The total is at most the affine function with the value and slope of the majorant at arrival, \(Z+Ws\). All spheres lie in the cone. ∎

Estimate (5.3) does not bound the second derivatives of the error by \(W\), and no such bound is used. For the approximation, \(|\partial_\nu\nabla\widetilde E|\le\sqrt{\max(|a|,|b|)^2+b^2}\) with \(b=\widetilde\psi_r\), \(a=2\widetilde\psi_r+r\widetilde\psi_{rr}\).

**Lemma 5.** If (5.3) holds and \(t_*(A,B)>1\), then \(\psi^-\) is bounded in the cone up to its vertex.

**Proof.** As long as the solution exists, the spherical mean formula and §2 give
\[
 \mathcal D(s)\le A+Bs+\tfrac{20}3\int_0^s(s-\sigma)\mathcal D(\sigma)^3d\sigma .
\]
Compare with the solution \(\mathsf Y_\varepsilon\) starting at \(A+\varepsilon\). At a first contact the integral equation would give \(\mathcal D(s)\le\mathsf Y_\varepsilon(s)-\varepsilon\). So \(\mathcal D\le\mathsf Y_\varepsilon\), and \(\varepsilon\to0\). By Lemma 7, applied on slices \(s\le1-\varepsilon'\), the solution exists for \(s<1\), with \(|\psi^-|\le\mathsf Y(1)<\infty\). ∎

**Lemma 5b.** Under the same hypotheses \(\psi^-\) extends smoothly to a neighborhood of the vertex.

**Proof.** The arrival slice is smooth on the closed unit ball. Extend its data to smooth radial data of compact support. By finite speed the new \(E^{\rm fr}\) agrees with the old one on the closed cone. Let \(K_\eta=\{0\le s\le1+\eta,\ |x|\le1+\eta-s\}\). Each point of \(K_\eta\) lies within \(2\eta\) of a point of the old cone whose time is not larger. By (5.3) and uniform continuity, for every \(\varepsilon>0\) there is \(\eta>0\) with
\[
 |\nabla E^{\rm fr}(s,x)|\le A+\varepsilon+Bs\quad\text{on }K_\eta .
\]
Choose first \(\varepsilon\), then \(\eta\), so that \(t_*(A+\varepsilon,B)>1+\eta\). The proof of Lemma 5 applies in \(K_\eta\), so \(\mathcal D\) is bounded there. By Lemma 7 the solution is smooth on \(K_\eta\) for \(s<1+\eta\), a region with \((1,0)\) in its interior. ∎

The solution outside the original cone depends on the extension. Inside it does not.

**Proof of Theorem A.** Lemma 6 gives \(X^-\), its uniqueness and its smoothness near \(-\infty\). Lemmas 8 and 4 give the initial values in (5.2). While \(X^-\) exists, \(J(d)\le Z\) bounds \(J(\psi^-)\), so Lemma 7 continues it to arrival. The calculation gives \(t_*(0.229073,0.325857)\ge1.72507>1\). Apply Lemmas 5a, 5 and 5b. ∎

## 6. Inputs

1. **Free evolution.** For every integer \(k\ge3\) the free evolution in similarity variables decays exponentially on \(\mathcal H_k\), and the evolutions agree on common elements. See [Theorem B.1 and Proposition 3.1](https://arxiv.org/abs/2409.14733v2).
2. **Linearized evolution.** The semigroup and splitting estimates on \(\mathcal H_3\) listed in [§8 of the positive-branch proof](../plus/PLUS.md). The accompanying paper proves them. Only the growth bound \(\|e^{\tau L_1}\|\le Ke^{\mu\tau}\) enters Theorem A, through Lemma 6. The [spectral counts](../spectrum/README.md) alone do not establish it.

Everything else is proved above or checked by the calculation. The profile and mode enclosures here are recomputed from the slopes and the rate, and are contained in the intervals of the spectral calculation.

## 7. Nearby data

Take \(Y=H^4_{\rm rad}(B_{1+\eta})\times H^3_{\rm rad}(B_{1+\eta})\), the corrected lifetime \(T(v)\) and the coordinate \(a(v)\) of §8 of the positive-branch proof.

**Theorem B.** There is \(\varepsilon>0\) such that for every \(v\) in the open set \(\{v\in Y:\|v\|_Y<\varepsilon,\ a(v)<0\}\) the solution with physical data \(F_1+v\) extends regularly to a neighborhood of \((T(v),0)\).

**Proof.** The uniform exit estimate of that section brings the solution, as \(v\to0\) with \(a(v)<0\), to within any prescribed distance in \(\mathcal H_3\) of the reference orbit at a fixed small amplitude. By Theorem A the reference orbit continues smoothly from there, through the amplitude \(-b_0/2\) and arrival, to a cone strictly larger than the original one. The exit time depends on \(v\) and tends to infinity as \(a(v)\to0\). The time \(\Delta\) from exit to a chosen slice of the reference orbit does not depend on \(v\). So continuous dependence in \(\mathcal H_3\) applies over the interval of length \(\Delta\) after the exit time. The extension past the vertex is the collar argument at the end of that section. The set is open because \(a\) is continuous on \(Y\). ∎

Regular means bounded in \(H^3\times H^2\) on slices, with the higher regularity of the data. Smooth data give a smooth extension. The open set is described in the topology of \(Y\), and convergence at the exit is in \(\mathcal H_3\). There is no lower bound on \(|a(v)|/\|v\|_Y\). The test of Lemma 5 is applied only to the reference orbit, since distance in \(\mathcal H_3\) does not control the quantities \(A,B\).

Theorem B gives no size for \(\varepsilon\), no uniform size for the neighborhood of the vertex, and no statement about later times, other singularities or maps without the symmetry.

## 8. What the calculation checks

The calculation uses balls that contain the exact values. Bounds are decided by comparisons between such balls. Other checks are equalities of exact numbers, containment tests and comparisons with exact rational numbers, and some tests of sharpness allow a stated tolerance. Decimals passed from the disk to the propagation are balls that contain their parents, and printed bounds are rounded outward in exact rational arithmetic. The decimal nodal values are converted to balls, and the dyadic midpoints define the trial coefficients. A poor approximation makes an inequality fail and cannot make it wrong.

The arrival margin is wide. A wrong constant in the error equation could therefore leave the final inequality true. For this reason the functions that carry the proof are tested separately against exact solutions.

| Test | Comparison |
|---|---|
| 1 | \(d=F/(2(T-t))\) for the history from the infinite past and its later evolution |
| 2 | the constants 16 and 4 by equality, 20/3 by containment of the exact rational in a ball of radius below \(10^{-80}\), and all three on the family of §2 and two variants |
| 3 | a constant velocity jump, a displacement jump and an explicit second derivative |
| 4 | \(T_n'(1)=n^2\) for the derivative bounds |
| 5 | explicit solutions of (5.2) with only linear, only quadratic and only cubic terms, and a lower bound for quadratic growth |
| 6 | containment and dominance of the exported decimals |
| 7 | \(\widetilde V+\lvert D\widetilde V\rvert\) from independent power series |
| 8 | \(J(R)\) of two fields that do not solve the equation, one dominated by its derivative |
| 9 | \(A\) and the bound used for \(B\), for \(E=x\lvert x\rvert^2\), and the lifetime of \(\sqrt{0.3}/(T-t)\) |
| 10 | the three bounds for \(T\) and \(DT\) against enclosures of the exact remainder for two polynomials in \(\tau\) that are constant in \(y\), at 40 points of \((0,1]\) and 40 points of the ellipse. For such fields \(DN=\widetilde\psi N_p-3N\), which gives \(DT\) without differencing. Also their use in the residual bound |

Twenty-six wrong versions of these functions must fail in 29 checks, each with a stated message. They include half the history, a missing potential, quadratic term, residual or jump, a missing bound for \(T\) or \(DT\), half the quadratic term, and the constants 6.666 and \(20/3-10^{-82}\) for 20/3, 15.999 and 32/3 for 16. Further runs with wrong inputs must be rejected for the stated reason. They change the rate, the starting error, the sign of the amplitude, a Taylor coefficient, the state in mid-course, the equation, the arrival time, the step size and the record passed from the disk. The propagation accepts that record only if its numbers have the digest fixed in the program. These runs test the programs. They do not test the lemmas.

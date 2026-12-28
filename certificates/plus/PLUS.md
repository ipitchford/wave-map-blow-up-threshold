# The positive orbit of the one-turn wave map enters the ground-state ball

[Replay instructions](README.md) · [Certificate output](expected.log) · [Polynomial data](sources/series.json)

## 1. Statement and scope

**Proved here.** Use the locally specified profile and mode in §2. The positive trajectory on the strong unstable manifold exists from the infinite past to the departure slice and enters the direct ground-state test after **5.76** units of the new logarithmic clock. By the [ground-state trapping theorem](../f0/F0.md) §§1–6, this gives blowup with \(f_0(y)=2\arctan y\) in an earlier cone. If \(s_d\) denotes departure, \(T\) the reference vertex and \(\widehat T\) the selected vertex, then
\[
 0.14730299677<\frac{\widehat T-s_d}{T-s_d}<0.14730513199 .
\]
The trial ratio is 0.147306. A signed bracket selects the actual lifetime.

**Two-sided theorem.** Section 8 combines this result with the [negative orbit](../minus/MINUS.md) in a local two-sided theorem. The estimates for the linearized evolution that it uses are listed there and proved in the accompanying paper. The programs check only the stated finite computations. The proof gives no numerical size for the data neighborhood or global threshold result. It does not require uniqueness among all one-turn profiles.

Let \(s\) be physical time and \(u\) the angle. For \(\psi_{\rm phys}=u/r\),
\[
 u_{ss}=u_{rr}+2u_r/r-\sin(2u)/r^2,\qquad
 \psi_{{\rm phys},ss}=\Delta_5\psi_{\rm phys}+N(r,\psi_{\rm phys}),\quad
 N(y,p)=(2yp-\sin(2yp))/y^3 .
\]
All quotients at zero have their regular limits. At remaining time \(d\) put
\(X=(d\psi_{\rm phys}(s,dy),d^2\partial_s\psi_{\rm phys}(s,dy))=(p,k)\).
Use \(D=y\partial_y\), \(\tau=-\log d\) up to an additive constant and \(\Delta_5=\partial_y^2+4y^{-1}\partial_y\). Substitution gives
\[
 k=(\partial_\tau+1+D)p,\qquad
 R[p]=[(\partial_\tau+D+2)(\partial_\tau+D+1)-\Delta_5]p-N(y,p)=0.
\]
This defines the residual for any approximant. In particular the velocity includes spatial transport. Let \(F_i=(f_i/y,f_i')\), \(e_*(0)=1\) for the scalar mode and \(E_*=(e_*,(\mu+1+D)e_*)\). The branch constructed below has
\[
 X^+(\tau)=F_1+e^{\mu\tau}E_*+O(e^{2\mu\tau}).
\]
Here \(\mu=\lambda_*\) and the phase is fixed by the leading coefficient. Departure means \(\theta=e^{\mu\tau}=b_d=0.36428\,b_0=6.219648637197268,\ b_0=17.0738131031\). These are exact decimals. The number \(b_0\) sets the scale.

The supplied nodal values define trial polynomials. Sections 2–7 bound their errors by shooting, coefficient estimates and direct evaluation of the continuous residual. No computed trajectory or assumed radius of convergence is required.

## 2. Shooting the profile and its real mode

The stationary equation for \(f=f_1\) is \((y^2 f')'=\sin(2f)/(1-y^2)\), with \(f(0)=0,\ f(1)=\pi/2\). The slope pair \((c,b)=(f'(0),-f'(1))\) is within \(10^{-59},2\cdot10^{-61}\) respectively of
\[
 (21.7574141818783788336972776548941469847187253609746240060253,\
 0.305664411406801704432259612604392122956512305607113034716027).
\]
At fixed slopes the regular analytic germs are unique. The interval inclusion below gives uniqueness in a box of radius at least \(10^{-28}\) containing the displayed rectangle. It also contains the slope enclosures in the [spectrum calculation](../spectrum/expected.log), so both calculations select the same profile.

For angle mode \(v=y e_*\), substitution gives
\[
 (1-y^2)v''+(2/y-2(\lambda+1)y)v'
       -(\lambda(\lambda+1)+2\cos(2f)/y^2)v=0.
\]
The two solutions used for matching have \(v'(0)=1\) with \(v(0)=0\), and \(v(1)=\lambda\) respectively. The code verifies opposite signs of the matching determinant about
\(6.33362532561945580975120280364780688460159137952436132946509\)
at offset \(10^{-50}\), with dyadic centers and endpoints enclosed as in `manifold.py`. Use any intervening zero. The mode is regular on both ends and nonzero by normalization. The estimates below are uniform for any such zero. No count of the remaining spectrum enters the transition.

### How the shooting enclosures work

`base.py` retains degrees through \(N=140\). Here are the majorants for the recurrences, to specify their analytic justification. Write \(\|a\|_r=\sum |a_j|r^j\). A bound \(C\) on each weighted coefficient costs at most
\[
 C q^{N+1}/(1-q),\qquad (C/r)[(N+1)q^N/(1-q)+q^{N+1}/(1-q)^2]
\]
in value and first derivative at distance at most \(qr,\ 0\le q<1\).

* At zero, reflection gives oddness, and the diagonal after removing \(2f\) is \(n(n+1)-2\ge10\) from order three. With \(r=.036\) the code checks invariance at an upper bound \(H\) for the norm, using
\[
 |c|r+[\sinh(2H)-2H+r^2\sinh(2H)/(1-r^2)]/10<H.
\]
* At one use \(z=1-y,\ f=\pi/2+p\). The equation is \((2z-5z^2+4z^3-z^4)p''+(-4z+6z^2-2z^3)p'=-\sin(2p)\). Dividing at order \(n-1\) by \(2n(n-1)\), the shift multipliers are bounded by \(5/2,2,1/2\), the sine multiplier by \(1/4\). This gives the test \(|b|r+(5r/2+2r^2+r^3/2)H+(r/4)\sinh(2H)<H\).
* In the interior propagate \((f,g)=(f,y^2f')\) with \(f'=g/y^2,\ g'=\sin(2f)/(1-y^2)\). At center \(a\), write \(I=((1-a-r)^{-1}+(1+a-r)^{-1})/2\). For increment norm at most \(H\), \(g\) costs at most \(G=|g(a)|+r I(|\sin 2f(a)|\cosh 2H+|\cos 2f(a)|\sinh 2H)\). Require \(r G/(a-r)^2<H\) inside the two poles. These inequalities bound successive finite prefixes by induction, hence prove convergence. Differentiating sine and cosine gives the incremental coefficient updates. Radii and centers proposed with machine arithmetic are dyadic choices. Actual lengths, pole separation, norm tests and tails use balls. The chains end at the same dyadic \(a\) given by the binary64 value of 0.3, starting at .01 and .95.
* For modes write \(A=\lambda(\lambda+1), B=2(\lambda+1)\). At zero the diagonal is again \(n(n+1)-2\). The shifted numerator is \([(n-2)(n-3)+B(n-2)+A]v_{n-2}\) plus the convolution with \(2(\cos(2f)-1)\). For \(n=N+1\) the check on the multiplier of the largest preceding weighted coefficient is
\[
 r^2(1+(|B|n+|A|)/(n(n+1)-2))+2\|\cos(2f)-1\|_r/(n(n+1)-2)<1 .
\]
At one multiply by \(y^2\). The second derivative polynomial is the one for \(p\), the first derivative polynomial in \(z\) has coefficients \(2\lambda,2-3B,3B,-B\), the potential is \(C=2\cos(2p)-A(1-z)^2\). Thus \(v_1=-C_0/2\) with \(v_0=\lambda\), continuing through \(\lambda=0\). For \(n\ge2\) divide by \(2n(n-1+\lambda)\). With \(l=n-1+\min(0,\Re\lambda)>0\) the tail multiplier is bounded by
\[
 (5r/2+2r^2+r^3/2)(n-1)/l+
 (|2-3B|r+3|B|r^2+|B|r^3)/(2l)+r\|C\|_r/(2nl).
\]
These bounds decrease weakly for later indices. In the interior write \(v''=P v'+Q v\), where \(P=(By-2/y)/(1-y^2)\) and \(Q=(A+2\cos(2f)/y^2)/(1-y^2)\). Partial fractions and the trigonometric majorants give the norms in `prep`. The multiplier is at most \(r\|P\|_r/(N+1)+r^2\|Q\|_r/(N(N+1))\). All are checked below one. Induction now permits the prefix maximum in the geometric tails. Propagating two fundamental columns bounds arbitrary input pairs.
* The endpoint majorants are strict and work also on sufficiently small complex parameter neighborhoods by the same absolute bounds. On smaller spatial disks the series differentiate in the slope parameters by normal convergence. At zero spectral parameter these variations solve the mode equation. The right solution starts with \(-z\), giving the negative derivative required for the left-minus-right gap. Multiply the second row of both columns by \(a^2\). For center \(x\), gap \(m\), the code excludes zero from the determinant of the interval derivative matrix and puts \(x-[J]^{-1}m(x)\) strictly inside the box. The map replacing \([J]\) by the averaged derivative matrix from \(x\) to its argument is continuous into that box. The fixed point theorem for continuous self-maps of a compact convex box gives a fixed point, hence a zero. Averaging between two zeros gives uniqueness. The image encloses the zero and supplies the narrower shooting input. Continuity in \(\lambda\) follows from the same series bounds.


### One-turn identification

At \(r=.036\) the origin majorant works also with \(H=1\) since \(c<22,\ \sinh 2<4\). Hence \(f<\pi/2\) up to .036. The derivative of \(y^2(1-y^2)f'^2/2-\sin^2 f\) is \(-y f'^2\), so \(0<f<\pi\) in the interior. Write \(x=1/y-1,\ h=f-\pi/2\). Then \(h(0)=0,\ h_x(0)=b>0,\ h_{xx}=-\sin(2h)/(x(x+2))\). Until its first subsequent zero, \(0<h\le bx\), whence \(h_{xx}\ge-2b/(x+2)\). Integrating twice yields
\[
 h\ge b[3x-2(x+2)\log(1+x/2)] .
\]
The bracket is concave, vanishes at zero and is positive at \(7/3\) by \(\log(13/6)<.8\). Thus \(f>\pi/2\) for \(.3\le y<1\).

On \([.036,.3]\) set \(t=\log y,\ w=\sqrt y(f-\pi/2)\). Then \(w_{tt}+Qw=0\), where \(Q=\sin(2h)/(h(1-y^2))-1/4\le 2/.91-1/4<2\), with continuous quotient. Multiply by \(w\) between consecutive zeros separated by \(d\). Integration by parts and \(\int |w_t|^2\ge(\pi/d)^2\int|w|^2\) for zero endpoint values require a gap of at least \(\pi/\sqrt2\). The available interval has length \(\log(25/3)<2.13<\pi/\sqrt2\). Both logarithm bounds follow by the first nine terms of the exponential series. Thus there is exactly one interior equator crossing. The derivative of \(y^2 f'\) is positive and then negative, with \(f'(1)=-b\), proving exactly one turn.


## 3. Continuum bounds for the local disk

Here and in the trial frame the spatial polynomial coordinate is
\[
 s_y=y^2,\quad t=(1+x)/2=(1+\epsilon)s_y/(\epsilon+s_y),\quad q=1+\epsilon-t,\quad
 D=\alpha\partial_x,\quad \partial_{s_y}=\gamma\partial_x,\qquad
 \alpha=4tq/(1+\epsilon),\quad \gamma=2q^2/[\epsilon(1+\epsilon)].
\]
Thus \(\Delta_5=4s_y\partial_{s_y}^2+10\partial_{s_y}\), \(|\alpha|\le1+\epsilon,\ |\alpha'|\le2\) on the real interval. The local disk uses \(\epsilon=.08\).

### Interpolation rule used throughout

Write \(T_k(\cos\phi)=\cos(k\phi)\). For an analytic function bounded by \(E\) on and inside the ellipse \(x=(w+w^{-1})/2,\ |w|=R\) of parameter \(R>1\), the coefficients of the cosine expansion of positive order are bounded by \(2ER^{-k}\) by contour integration. At the \(K\) roots of \(T_K\), each higher cosine aliases to zero or a signed cosine of degree below \(K\). The interpolant of samples bounded by \(m\) has coefficient sum at most \(\sqrt{2K}m\), by discrete cosine orthogonality and the inner product inequality. For derivative order \(j\), iterating the polynomial inequality \(\|p'\|_\infty\le(\deg p)^2\|p\|_\infty\) on \([-1,1]\) costs at most \(k^{2j}\) for \(T_k\). Thus `bounds.interpolate` uses
\[
 K^{2j}\left(\sqrt{2K}m+\frac{4E R^{-K}}{1-R^{-1}(1+1/K)^{2j}}\right)
\]
after a ratio check. For the error alone at order zero use \(4ER^{-K}/(1-1/R)\). No polynomial interpolation assumption is made about the exact wave. For a polynomial at complex \(x\), use \(T_i(x)=(w^i+w^{-i})/2,\ w=x+\sqrt{x^2-1}\), bounding both signs even across square-root cuts.

### Residual and the first two coefficients

Write \(\widetilde p=\sum_{n=0}^{110}\theta^n p_n(x)\). The nodal numbers are the 480-bit midpoints read in `manifold.py`, transformed by the endpoint-halved cosine transform of degree 200. This defines polynomials exactly. The file's candidate eigenvalue is ignored by the proof. Set
\(r=.37b_0,\ R=.70b_0,\ M=220\), with \(R\) now an amplitude radius. At \(\partial_\tau=\mu\theta\partial_\theta\) let \(r_n\) bound \(r^n\|[\theta^n]R[\widetilde p]\|_\infty\). Evaluate the coefficients through \(M\) at 760 roots and on 1500 closed arcs of the 1.2 ellipse, using sine series arithmetic in amplitude. The pole \(x=1+2\epsilon\) is exterior. The nonlinear expression is entire in \(s_y,p\) by cancellation at zero. Either square root gives the same value where division is used. Interpolate each coefficient, also bounding \(D,D^2\) by the chain rule. The ellipse arcs use the cosine and sine formulas at complex argument for every polynomial \(T_k\).

For the profile comparison the code covers \([0,1]\) by 513 local series intervals with inward endpoint checks. At the origin divide the odd series by \(y\) and shift its tail. Elsewhere compare the angle against \(y p_0\), including degree 101 from multiplying the degree-100 local expansion by \(y\). The nonconstant increment on each ordinary shooting disk is bounded by 2. Its geometric tail and the right endpoint tail are taken out to 1.001 times the step, covering the enlarged pieces. For the rationally composed polynomial use a complex circle of radius \(z h\) at piece center \(a\) with half-width \(h\), checking \((zh)^2<a^2+\epsilon\). On 60 arcs of half-width .0525 sum the complex polynomial majorant above and apply the two geometric tail bounds at \(1/z\). Divide the angle error by the lower radius and use \(D(f/y)=f'-f/y\). This gives
\(\|\delta_0\|_\infty<4\cdot10^{-46},\ \|D\delta_0\|_\infty<2\cdot10^{-45}\)
for \(\delta_0=f_1/y-p_0\).

For the higher coefficients put
\[
 V=N_p(y,f_1/y),\qquad L_l=D^2+(2l+3)D+(l+1)(l+2)-\Delta_5-V .
\]
If \(w>0,\ L_l w\ge c w,\ c>0,\ l\ge0\), then
\(\|b/w\|_\infty\le\|(L_lb)/w\|_\infty/c\) for smooth even real data. At a positive maximum of \(b/w\) the second derivative contributes nonnegatively. At zero the limiting derivative term is \(-5(b/w)''\). At one only \(2l(b/w)'\ge0\) survives. Apply also to the negative. With a prescribed interior endpoint, include its absolute ratio in the maximum.

Use \(w=p_1\). Boxes in \(\arccos x\) (6000) enclose polynomials by midpoint evaluation plus the displacement in \(x\) times a cosine enclosure of the derivative. They give
\(w_{\min}>.00036,\ w_{\max}<1.001,\ \min 2Dw/w>-10\).
Write \(d_V=8(|c|+1)\|\delta_0\|_\infty\) with the numerical ceiling for the latter. The bound on both profiles by \(|c|+1\) using the computed center is checked. Since \(|N_{pp}|\le8|p|\), the potential error costs at most \(d_V\). Thus \(\|L_\mu w\|_\infty\le r_1/r+d_Vw_{\max}\).

To enclose \(\delta_1=e_*-w\), shoot from zero to the match \(a\) with the whole mode interval. Use the stored polynomial \(Z_b\) as positive weight to the left. Interpolate the defect of \(L_6 Z_b\) with the polynomial potential \(N_p(y,p_0)\) relative to a chosen signed \(y^4\). Boxwise add
\((\mu-6)(2D+\mu+9)Z_b\) and deduct \(d_V|Z_b|\) and the interpolation defect. This proves \(L_\mu Z_b>.008\) there. The comparison costs the larger of the match error divided by \(Z_b(a)\) and the forcing bound divided by the positive lower bound, times \(\max Z_b\). To the right use 1 since \(V\le4/a^2\). The resulting error is below \(7\cdot10^{-42}\).

### All orders and existence

The exact coefficients \(a_0=f_1/y,\ a_1=e_*\), then \(a_n\) for \(n\ge2\), are obtained by equating powers in the equation. For \(l=n\mu\) the diagonal is \(L_l\) and the forcing uses only lower orders. The identity
\[
 L_{n\mu}w=L_\mu w+(n-1)\mu(2D+(n+1)\mu+3)w
\]
gives a positive comparison constant. Local analytic inhomogeneous solutions with one free value at each endpoint exist. For example in \(s_y\) the leading derivative expression with sign reversed is
\(4s_y(1-s_y)\partial_{s_y}^2+[10-(4l+10)s_y]\partial_{s_y}\).
At order \(j-1\) the diagonals for order \(j\ge1\) are \(j(4j+6)\) at zero and \(4j(j-1+l)\) at one in \(1-s_y\). The recursions converge on small disks. Indeed the shift from differentiated terms after division has bounded multiplier, the analytic lower coefficient and forcing have finite absolute sums on a small disk, and each input is shifted at least one degree. Reducing the radius makes the resulting prefix multiplier less than one. Match the two regular solutions in the interior. The homogeneous matching matrix is invertible by the maximum principle. This proves existence separately from estimates on approximations.

Let \(\delta_n=a_n-p_n\) with missing \(p_n=0\), and bound \(r^n\|\delta_n/w\|_\infty\) by \(D_n\). Take \(G_j\) bounding the scaled sup norms of the coefficients of \(N_p(y,\widetilde p)\). The code works on 700 spatial boxes. For \(U=\widetilde p(r\,\cdot)\), \(W=4s_y U^2\), the derivative series is
\[
 4U^2\sum_{k\ge0}\frac{2(-W)^k}{(2k+2)!}.
\]
Use 40 terms and bound the scalar series remainder in absolute coefficient sum by \(2W_m^{40}e^{W_m}/82!\), \(W_m=4\sup s_y\,P^2\) on the box, with \(P\) the sum of the boxwise absolute scaled coefficients. At radius \(R\) use its corresponding \(P_R\). By the entire series, bounds on \(N,N_p\) are
\((4P_R^3/3,4P_R^2)\cosh(2yP_R)\) with upper radii. Their maxima times \((r/R)^{M+1}/(1-r/R)\) give the omitted sums \(t_F,t_G\) by contour integration, each a sum of spatial suprema.

Bootstrap \(\sum D_n\) in the sense of the **actual** weighted errors at a trial ceiling \(B\), with \(Bw_{\max}<1\). The second-order remainder about \(\widetilde p\), divided by \(w\), costs
\[
 q_b=Q B^2 w_{\max},\qquad Q=\max_{\rm boxes}4(P+1)\cosh(2y(P+1)).
\]
Indeed the absolute power series for \(N_{pp}\) at the intermediate argument is dominated by twice this \(Q\) in coefficient norm on each box. Use \(B w(y)\) for one error factor at each point and the box supremum for the other. Equivalently divide one factor coefficientwise by \(w\) before taking box suprema. This bounds every individual coefficient. For the infinite sum of global suprema use **\(700 q_b\)**, summing over boxes.

The discrepancy in the diagonal potential is absorbed on the left. With \(\eta\) at least \(\|L_\mu w\|_\infty/w_{\min}+d_V\), checked below 1, take
\[
 K_n^{-1}=(n-1)\mu((n+1)\mu+3+\inf 2Dw/w)-\eta .
\]
Starting with the two bounds above divided by \(w_{\min}\) and scaled, compute for \(2\le n\le M\)
\[
 B_n=r_n/w_{\min}+\sum_{j=1}^n G_jD_{n-j}+q_b,\qquad D_n=K_n B_n .
\]
For \(S=\sum_{0}^M D_n,\ G=\sum_0^M G_j+t_G,\ k=K_{M+1}\), the remaining sum costs at most
\[
 X=k\,B_{\rm tail},\qquad B_{\rm tail}=t_F/w_{\min}+G(S+X)+700q_b .
\]
Solve this scalar relation with \(kG<.0021\). The check is \(S+X<B\). It holds at the trial ceiling \(B=3.104\cdot10^{-29}\), which returns less than \(1.553\cdot10^{-29}\). For any finite prefix, increase the radius continuously from zero to \(r\). At first contact with \(B\), apply the same majorants to that prefix, including its same-order remainder terms, to contradict contact. At zero the only error is the profile error and lies strictly inside. Monotone passage gives the full bound
\(\sum r^n\|\delta_n\|_\infty<1.56\cdot10^{-29}\).


## 4. Identification and departure derivatives

Uniform convergence in displacement alone would leave an identification gap. For \(n\ge1\), write the derivative part of the error equation as
\[
 (1-y^2)\delta_n''+(4/y-(2l+4)y)\delta_n'=H_n,\qquad l=n\mu .
\]
Here \(H_n\) is the mass term \((l+1)(l+2)\delta_n\) minus the nonlinear difference coefficient and **plus** the residual coefficient. The integrating factor \(m=y^4(1-y^2)^l\) gives \((m\delta_n')'=m H_n/(1-y^2)\) with zero flux at both ends. Integration from zero gives the factor \(y^2(1-y^2)^{-l}/5\) for \(|D\delta_n|\) relative to \(\sup|H_n|\). From one integrate \(\int_y^1 s^4(1-s^2)^{l-1}ds\) twice by parts, lowering 4 to 2 to 0. Bound the last integral by \((1-y^2)^l/(2ly)\). The factor is then \(1/(2l)+3/(4l^2y^2)+3/(8l^3y^4)\). Split at \(y^2=1/l\). Both bounds are below 2 on their respective pieces since \(l\ge6\).

The mass term for \(n\ge2\) costs at most \(3 w_{\max}(\sum B_n+B_{\rm tail})\), since \((n\mu+1)(n\mu+2)K_n\le3\). On replacing the log derivative by \(-10\) and \(\eta\) by 1, the difference of three denominators and the numerator is at least \((2n^2-3)\mu^2+(21-24n)\mu-5>0\). Add the mode error times \(r(\mu+1)(\mu+2)\), the full residual sum, \(G\sum r^n\|\delta_n\|_\infty\) and \(700Q B^2 w_{\max}^2\). Twice this result plus the separately enclosed order-zero derivative yields
\[
 \sum r^n\|D\delta_n\|_\infty<5.58\cdot10^{-24}.
\]

For smooth convergence on **every strictly smaller disk**, differentiate the equation for \(a_n\) in \(s_y\) a fixed \(j\) times. For \(v=\partial_{s_y}^{j+1}a_n\), putting \(s=s_y,\ A=5/2+j,\ B'=l+j\), this gives
\[
 (s^A(1-s)^{B'}v)'=\tfrac14 s^{A-1}(1-s)^{B'-1}H_{n,j},
\]
where \(H_{n,j}\) is the \(j\)-th derivative of the mass minus nonlinear coefficient plus \(j(4l+6+4j)\partial_s^j a_n\). For fixed \(j\) and \(n\ge1\), \(\|v\|_\infty\le C_j\|H_{n,j}\|_\infty\) uniformly. Up to \(s=2A/(B'+2A)\) integrate from zero at cost at most \(e^{2A}/(4A)\). Farther out use the negative derivative of the weight, which dominates \(A s^{A-1}(1-s)^{B'-1}\), and integrate from one. Thus induction gives absolute convergence of every fixed number of spatial derivatives on smaller disks. Use a slightly larger intermediate disk to absorb polynomial factors in \(n\), the analytic \(a_0\), and the entire series of \(N(s^{1/2},p)\) in \(s,p\) for the differentiated compositions. The same radius slack absorbs any fixed time derivatives.

Consequently the constructed series solves the PDE with its full velocity, uniformly including an open interval about departure. Its asymptotic holds in every fixed smooth norm. It is unique as an analytic germ with this leading mode by coefficient uniqueness. Under the growth bound of §8 it is also the unique orbit with this normalized asymptotic in \(\mathcal H_3\). Indeed sending the initial similarity time to \(-\infty\) in the variation of constants formula eliminates the remainder by \(\|S(t)\|\le K e^{\mu t}\). The resulting integral from the infinite past contracts in the weighted sup norm \(e^{-\mu\tau}\|X-F_1\|\) sufficiently far back, by the locally quadratic difference estimate. This identifies both signs with the comparison trajectories of §8 without a higher-order spectral assumption.

### Backward uniqueness in the exit topology

The following direct energy argument removes even the growth hypothesis from the identification. The mode transformation is related to [equations (18)–(20)](https://arxiv.org/pdf/1608.07707#page=5). Put
\[
 C=1-y^2,\quad \sigma=\mu-1,\quad
 \mathscr A=-C^2\Delta_5+C(2-V)-1,\quad dm=y^4 C^{-2}dy .
\]
Direct conjugation gives
\(C^{1+l/2}L_l C^{-l/2}=\mathscr A+(l-1)^2\).
Indeed the logarithmic derivative \(ly/C\) of \(C^{-l/2}\) cancels the \(2ly\) drift. By §3, \(u_*=C^{\mu/2}e_*>0\) inside, and \(\mathscr A u_*=-\sigma^2 u_*\). Two distinct real zeros in the shooting bracket would give positive eigenfunctions orthogonal in \(dm\), impossible. For this integration by parts the determinant of the two solutions and their derivatives times \(y^4\) vanishes at both ends by the powers of \(C\) and origin regularity.

For two solutions with the same normalized asymptotic in \(\mathcal H_3\), let \(d\) be the field difference. Thus the pair difference is \(o(e^{\mu\tau})\) as \(\tau\to-\infty\). Set
\[
 h=\tau-\tfrac12\log C,\qquad U(h,y)=e^{-h}d(h+\tfrac12\log C,y).
\]
The same identity with \(l=\partial_h+1\), or the chain rule, gives
\[
 U_{hh}+\mathscr A U=B U,\qquad
 B=C\left(\int_0^1 N_p(y,p_2+\xi d)d\xi-V\right),
\]
where \(p_2\) is the second solution's field and the right side uses the indicated old time. In particular \(\|B\|_\infty=O(e^{\mu h})\) sufficiently far back by the embedding \(H^3(B^5)\subset C^0\). Writing \(U=u_*v\) gives the nonnegative spatial form of \(\mathscr A+\sigma^2\) as \(\int y^4 u_*^2 |v'|^2dy\) up to the vanishing boundary term \([y^4(u_*'/u_*)U^2]_0^1\).

Indeed on \(y\ge1/2\) radial \(\mathcal H_3\) norms control ordinary first derivatives of the field and velocity values. Thus \(U,U_h,CU_y\) are \(o(e^{\sigma h})C^{\mu/2}\) there. Near zero embedding bounds the field, while velocity and field derivative cost \(O(y^{-3/2})\) times the state norm by integrating their derivatives from \(1/2\) using the inner product inequality with weight \(y^4\). These estimates give finite energy and vanishing flux \(y^4U_hU_y\) at both ends. The bounds are uniform on compact past slabs with the little-oh at \(-\infty\). The identities follow first on truncated annuli where the radial regularity and the equation give classical derivatives, then by limits in time-integrated identities.

Set \(\mathcal E^2=\|U_h\|_{dm}^2+\langle(\mathscr A+2\sigma^2)U,U\rangle_{dm}\), interpreted by the form. This dominates \(\|U_h\|_{dm}^2+\sigma^2\|U\|_{dm}^2\), and \(\mathcal E=o(e^{\sigma h})\). Thus
\[
 \tfrac12(\mathcal E^2)'=\langle U_h,(2\sigma^2+B)U\rangle_{dm}
 \le(\sigma+\|B\|_\infty/(2\sigma))\mathcal E^2 .
\]
The extra coefficient is integrable at the past end. Sending initial time to \(-\infty\) forces zero energy. The solutions therefore agree through a spacelike hyperboloid \(h=h_0\). To cover the rest of a common sufficiently early slice, any interior point to its future has a compact past-cone cut on that hyperboloid. Indeed the surface is \((T-s)^2-r^2=e^{-2h_0}\) for the unshifted clock, and \(T-s-r\) stays bounded below by a positive number on the past cone. Both traces agree on the cut. Integrate the physical difference energy current with the squared field added above this cut, discard the nonnegative null flux, and use the integral growth inequality on horizontal slice energies. The divided difference is bounded on this compact region and the identity follows by smooth approximation in \(\mathcal H_3\). This gives equality throughout an early slice and forward uniqueness finishes the identification.


### Derivatives of the continuous residual

For the amplitude tail beyond 220 use \(D N=V_p U-3N\), where in this paragraph \(V_p=N_p(y,p),\ U=(1+D)p\), and
\[
 D^2 N=N_{pp} U^2+V_p(1+D)^2p-6DN-9N.
\]
At complex amplitude modulus \(R\) use the above bounds for \(N,V_p\), and \(8P_R\cosh(2y P_R)\) for \(N_{pp}\). Bound \(Dp,D^2p\) by absolute sums of cosine coefficients using \(i^2,i^4\) and the \(\alpha,\alpha'\) bounds. Multiply by the same geometric tail factor as in §3. Combining with the finite coefficients gives respective upper bounds on \(|R[\widetilde p]|,|D R[\widetilde p]|,|D^2 R[\widetilde p]|\) of \(3.0\cdot10^{-28},1.85\cdot10^{-22},1.16\cdot10^{-16}\) on the smaller real disk through departure.

## 5. Propagation estimates in either frame

Use \((d,k)\) for **errors** from now on, and \(p\) for the approximate field, always using its induced scaled physical velocity. Write
\[
 H=N(y,p+d)-N(y,p)-R[p],\qquad
 J(f)=\max(|f|,|(D+1)f|).
\]
All pointwise bounds below hold on a whole spatial slice, with suprema implicit. This section derives the error budget.

### The two accumulated scalar components

In physical variables set \(E(x)=x d_{\rm phys}(|x|)\) in three dimensions. Then \(\Delta_3 E=x\Delta_5 d_{\rm phys}\). The operator norm of \(\nabla E\) is \(J(d_{\rm phys})\) by its tangential and radial eigenvalues. Apply the spherical mean formula to \(\nabla E\). A source at physical time \(s\) contributes at most \((t-s)J(H_{\rm phys}(s))\,ds\) at time \(t\). The free contribution of a jump \((f,q)\) in physical field and velocity is bounded by
\[
 \sup J(f)+(t-s)(3\|f'\|_\infty+\|r f''\|_\infty+\sup J(q)).
\]
Indeed differentiate the radius times the spherical mean, and bound \(\partial_\nu\nabla(x f)\) by differentiating \(f I+rf'\hat x\hat x^\top\). The derivative of the projector has norm at most \(1/r\). Every integration sphere stays inside the backward cone.

For the real source write \(V=N_p(y,p),\ U=(1+D)p,\ v\ge\sup(V+|DV|)\). If \(J(d)\le E_0,\ |p|\le P,\ |U|\le U_0\), and the residual has \(J\le\rho\), then
\[
 J(H)\le F=(v+(16P+4U_0)E_0+(20/3)E_0^2)E_0+\rho .
\]
The linear estimate uses the product rule and \(V\ge0\). For the nonlinear part put \(a=yp,\ w=yd\), \(G=\sin(2a)+2w\cos(2a)-\sin(2a+2w)\). Expansion with integral remainder gives \(|G|/y^3\le4P E_0^2+4E_0^3/3,\ |G_w|/y^2\le8P E_0+4E_0^2,\ |G_a|/y^2\le4E_0^2\). Differentiate \(G/y^2\). This proves the stated bound including the cubic term.

On the past disk use §4's \(J(d)\) bound and \(v\le16P^2+8P U_0\) from \(DV=8pU\,{\rm sinc}(2yp)-2V\), with \({\rm sinc}(x)=\sin(x)/x\). Send the physical initial slice to the infinite past. Its free term vanishes, since the scaled data and needed derivatives are bounded and the two free costs scale as inverse lifetime and inverse lifetime squared. If \(L_s=T-s\), a uniform old-frame \(F\) costs \(F/L_s^3\) physically. At departure the integrated majorant \(X\) and its physical derivative are at most
\[
 X(s_d)\le F/(2L_{s_d}),\qquad X'(s_d)\le F/(2L_{s_d}^2),
\]
by integrating the kernel and its derivative. This past contribution continues affinely. In particular no estimate on a derivative of the actual displacement is inferred from \(X'\).

For remaining time \(l\) in the active frame put \(Z=l X,\ W=l^2X'\). The nonnegative retarded kernel gives the comparison equations in that frame's logarithmic time
\[
 Z'=-Z+W,\qquad W'=-2W+(v+(16P+4U_0)Z+(20/3)Z^2)Z+\rho.
\]
Use jumps in both components. A rigorous comparison follows by iterating the positive integral inequality, or bounding the positive part of the difference with a uniform difference bound on any bounded interval and applying the integral growth inequality.

### Two transport bounds

Put
\[
 A=y(D+3)d,\quad P_d=A'=(D+1)(D+3)d,\quad Q_d=y(D+3)k,\quad
 M_1=\max_\pm\|P_d\pm Q_d\|_\infty,\quad M_2=\max_\pm\|P_d'\pm Q_d'\|_\infty ,
\]
with primes here denoting radial derivatives. Direct differentiation gives
\((\partial_\tau+D)A=Q_d,\ (\partial_\tau+D+1)Q_d=P_d'+y(D+3)H\).
Taking sums and differences and then differentiating gives transport speeds \(y\mp1\), damping 1 and 2, with source magnitudes bounded by \(3F\) and \(\|D^2H\|_\infty+11F\), respectively. Indeed \(|DH|\le2F\). Extend by parity to \([-1,1]\) and backward characteristics stay inside. Each norm therefore takes its damped initial bound plus a convolution against the corresponding decaying exponential and the damped jumps.

To see the second source bound quantitatively, \(|D^2d|\le M_1+11E_0\). In \(N(y,p+d)-N(y,p)=d\int_0^1 N_p(y,p+\xi d)d\xi\) put \(a=P+E_0,\ b=U_0+E_0,\ c=\sup|D^2p|+M_1+11E_0\). The first three bounds on the integrand and its \(D\)-derivatives are
\[
 v_0=4a^2,\quad v_1=8ab+2v_0,\quad
 v_2=8b^2+8a(c+2b+a)+4v_1+4v_0.
\]
These follow by twice differentiating \(y^2N_p=2-2\cos(2yp)\) at the intermediate field. Thus
\[
 \|D^2H\|_\infty\le v_0(M_1+11E_0)+4v_1E_0+v_2E_0+\sup|D^2 R[p]|.
\]
On the old disk let initial time tend to \(-\infty\), using §4. Take \(M_1\le3F\), then half the uniform second source bound for \(M_2\). The replay verifies the rounded envelopes
\[
 F\le1.34\cdot10^{-19},\qquad M_1\le4.02\cdot10^{-19},\qquad M_2\le9\cdot10^{-16}.
\]

Continuation up to any finite trial slice is justified within these estimates. Indeed \((D+j)^{-1}f=\int_0^1 t^{j-1}f(ty)dt\) on regular functions. We have \(P_d'=(D+2)(D+4)d'\), \(Q_d'=(D+1)(D+3)k\). Thus \(|d'|\le M_2/8,\ |k|\le M_2/3\), and successive inversions also control \(D d',D^2d',Dk,D^2k\). These bound the radial \(H^3\times H^2\) norm by the five-dimensional volume factor \(y^4\) and the radial tensor formulas in F0 §3. On bounded time intervals restart the physical wave on the current ball after bounded extension in \(H^3\times H^2\). The analytic source has a bounded first derivative as a map \(H^3\to H^3\) on each bounded ball by the algebra property and the factorial series. Free energy estimates give uniform local time for bounded states and persistence at the next order, then by iteration smooth persistence. Finite speed follows from shrinking-ball energy for the difference with bounded divided difference potential. This excludes premature loss of the smooth solution used in the estimates.


## 6. Smaller cone and finite propagation

Put \(L=0.147306,\ l_d=L(T-s_d)\), \(T_c=s_d+l_d\). Starting at departure use \(l=T_c-s,\ t=\log(l_d/l)\) and the unit ball of this frame. It stays strictly inside the old cone. Write
\(\mathcal A_z(f,q)=(z f(z\,\cdot),z^2q(z\,\cdot))\).
At the change of frame apply \(\mathcal A_L\) to the two actual rows. Their errors from the old polynomial have, on this smaller ball, the following costs before reinterpolation.

| Quantity | Upper bound |
|---|---:|
| \(J(d)\) from the past, \(Z\) | \(9.87\cdot10^{-21}\) |
| Accumulated slope \(W\) | \(1.46\cdot10^{-21}\) |
| \(M_1\) | \(5.93\cdot10^{-20}\) |
| \(M_2\) | \(1.96\cdot10^{-17}\) |
| \(\sup\lvert d'\rvert\) | \(2.45\cdot10^{-18}\) |
| \(\sup\lvert k\rvert\) | \(6.51\cdot10^{-18}\) |

Indeed the entries for \(Z,W\) are \(LF/2,L^2F/2\). Transport quantities of order one scale by \(L\), those of order two by \(L^2\) by direct substitution. The same laws hold at every later restriction to a smaller cone.

### Projection and jumps

In `orbit.first` take \(\epsilon=.75\) in the trial frame. Evaluate the old field and \((1+D)\widetilde p+\mu\theta\partial_\theta\widetilde p\) directly after radial scaling. As a function of the new \(x\) the old argument is
\[
 2(1+.08)\epsilon L^2t_x/[.08(1+\epsilon-t_x)+\epsilon L^2 t_x]-1,
 \qquad t_x=(1+x)/2.
\]
Use an intermediate degree-68 pair. For the difference against the pullback use §3 with 370 roots, ellipse 1.5, 512 arcs, checking the pole by the triangle inequality. At real nodes evaluate midpoint coefficients and add the sum of their radii, valid since \(|T_i|\le1\). This avoids interval growth from unnecessary recurrence dependence. Convert the resulting \(x\) derivatives to ordinary radial derivatives via \(\gamma,\gamma',\gamma''\). Specifically the third \(s_y\) derivative is
\(\gamma^3 f_{xxx}+3\gamma^2\gamma' f_{xx}+(\gamma(\gamma')^2+\gamma^2\gamma'')f_x\).
The third radial derivative is \(12y f_{s_y s_y}+8y^3 f_{s_y s_y s_y}\).
The field reinterpolation errors of orders 0–3 are below
\((2.8\cdot10^{-35},3.57\cdot10^{-29},4.56\cdot10^{-23},5.83\cdot10^{-17})\).
The velocity costs through order two are below
\((1.18\cdot10^{-33},1.50\cdot10^{-27},1.92\cdot10^{-21})\).

For field jump jet bounds \((a,b,c,d_3)\) and velocity bounds \((u,v,w)\) the four additions in order \(Z,W,M_1,M_2\) are
\[
 a+b,\qquad 3b+c+u+v,\qquad
 3a+5b+c+3u+v,\qquad 8b+7c+d_3+3u+5v+w.
\]
These follow from §5 and expansion of the two transports. The intermediate pair costs less than
\((3.57\cdot10^{-29},4.56\cdot10^{-23},4.56\cdot10^{-23},5.83\cdot10^{-17})\).
At **every** step, including the first, subtract the preceding pair from the new starting pair. Use absolute sums after differentiation in the polynomial basis, then the same conversion. The largest separate jump additions after projection are below
\((4.05\cdot10^{-72},3.39\cdot10^{-32},3.39\cdot10^{-32},9.73\cdot10^{-28})\).

### Between steps

The trial field on a step is \(\sum_{n=0}^{40}p_n(x)t_{\rm loc}^n\) on \([0,h]\), \(h=.04\), each \(p_n\) a polynomial of degree at most 68 with dyadic coefficients in the \(T_k\) basis. The collocation recurrence in `spec.step_poly` merely proposes these coefficients. Only the field and its **induced** velocity go into the proof. No stability or consistency theorem for chaining the collocated operator is used.

At each of 250 spatial roots expand the full residual through degree 80 in \(t_{\rm loc}/h\), summing absolute coefficient bounds. The linear coefficient at order \(n\) before scaling is
\[
 (n+2)(n+1)p_{n+2}+(n+1)(3+2D)p_{n+1}
 +(D^2+3D+2-\Delta_5)p_n .
\]
With \(P=\sum\|p_n\|_{\rm coeff,1}(4h)^n\), add
\((4/3)P^3\cosh(2P)4^{-81}/(1-1/4)\) for the nonlinear time tail **before** spatial interpolation. For the full residual on the spatial ellipse of parameter 1.55 use the triangle bound on each polynomial with weights \(1.55^i\) at spatial degree \(i\), summing with \(h^n\) or its time derivatives. For the coefficients in the spatial operators use
\(t_*=(1+(1.55+1/1.55)/2)/2\),
\(|q|\le1+\epsilon+t_*,\ |s_y|\le\epsilon t_* /(1+\epsilon-t_*)\).
If \(p_*\) bounds the field there, bound \(N\) by \((4/3)p_*^3\cosh(2\sqrt{|s_y|_{\max}}p_*)\).
Use §3 through second order. Over the 144 steps the largest bounds for \(J(R[p])\) and \(|D^2R[p]|\) are below \(1.84\cdot10^{-23},2.01\cdot10^{-18}\), respectively.

Use four closed time subintervals per step and 540 closed angular cells in \(\arccos x\). Evaluate the polynomial and its \(x\) derivative with interval time powers and cosine ranges. Bound \(D^2p\) by coefficient sums of the differentiated polynomials. At each box compute
\[
 V=4p^2{\rm sinc}^2(yp),\quad B=8pU\,{\rm sinc}(2yp),\quad
 V+|DV|=\max(B-V,3V-B).
\]
Take **signed upper endpoints** of the last two expressions. Elsewhere use absolute bounds when bounding magnitudes. If the division in sinc is inconvenient, \(|{\rm sinc}(z)-1|\le z^2/6\) follows by integrating cosine.

For a proposed cap \(E_0\) freeze the coefficient \(a=v+(16P+4U_0)E_0+(20/3)E_0^2\) on the subinterval. Apply the interval matrix exponential to \((Z,W,1)\) with matrix
\[
 \Delta t\begin{pmatrix}-1&1&0\\a&-2&\rho\\0&0&0\end{pmatrix}.
\]
The system preserves positivity and the physical comparison displacement is nondecreasing. Consequently \(e^{\Delta t}Z_{\rm end}<E_0\) closes the cap on the **whole** interval by first contact. Take \(F=aE_0+\rho\). In the second derivative source use the intermediate bound \(M_1+3F\Delta t\). At the end damp each incoming transport norm as in §5 and charge the full source supremum times \(\Delta t\). No state component is reset.

At \(t=5.76\) the resulting bounds are
\[
 (Z,W,M_1,M_2)<(1.54\cdot10^{-9},6.42\cdot10^{-9},4.82\cdot10^{-8},9.06\cdot10^{-7}).
\]
The product of the homogeneous two-by-two blocks has row sums bounded by \(1.671\cdot10^{11}\) and \(7.006\cdot10^{11}\). Their base-ten logarithms are about **11.223 and 11.845 digits**. These are losses in the scalar comparison for a common absolute perturbation of the two starting components in scaled units. They are not measurements of the true flow derivative. The actual budget includes different initial sizes, residual forcing, jumps and the transport conversions.

## 7. Direct entry and the physical conclusion

Use \(z\in[.99353,.99813]\) at the arrival slice \(s_a=T_c-l_d e^{-5.76}\). The final candidate cone starts at radius \(z l_d e^{-5.76}\). No collar is needed since the direct test varies the vertex only inside the available ball.

For the error-free polynomial endpoint evaluate F0 (3)–(5) on \((\phi,\chi)=\mathcal A_z X_{\rm poly}-F_0\). In particular \(\ell=\phi(1)+\int_0^1 y^4g(\chi-g\phi)dy,\ g=2/(1+y^2)\), and \(S^2=\int_0^1(p_F^2+q_F^2+1.2y p_Fq_F)dy\) with the two ordinary jet expressions of F0 (4). `bracket.py` evaluates the jets by §6, with factors \(z^{i+j}\) in row \(i=1,2\) at derivative order \(j\). For the profile differentiate \(yF_{0,1}=2\arctan y\), whose derivative is \(g\). All radial nodes are interior.

### Integration and uniformity in scale

Integrate the interpolant at 270 roots mapped to \([0,1]\). The exact integrals of \(T_i(2y-1)\) are zero for odd \(i\) and \(1/(1-i^2)\) otherwise. Discrete cosine inversion gives `weights`. Enclose both radial integrals by adding the §3 interpolation error for ellipse 1.5. For the integral defining \(S^2\), interpolate again in \(z\) at 30 mapped roots using ellipse 32. Bound by the upper constant coefficient plus the absolute sum of the others plus the ellipse error. The radial integration errors are in the balls used for this transformation. Compute \(\ell\) at the actual endpoints separately.

Here is a common complex bound for those two applications. For real bracket \(z\) and radial ellipse, or real \(y\) and scale ellipse, \(|z|,|y|<1.05\). Indeed the radial real part is in \([-1/24,25/24]\), the imaginary part within \(5/24\), and the modulus at most \(25/24\) by the triangle inequality. The scale ellipse has half-span below .0025 before applying the ellipse map, so the deviation from its center is below .041. The disks of radius .02 around \(w=zy\) fit inside \([-1/16,9/8]+i[-1/4,1/4]\). On this rectangle \(e+w^2\) with \(e=.75\) stays away from zero. Cover the upper half by the 76 by 16 boxes in `analytic_budget` and reflect. Bound the polynomial compositions by \(H\) via both roots \(x\pm\sqrt{x^2-1}\) as in §3. The circle estimate costs at most \(j!\,50^j H\) for derivatives through order three. On the enlarged radial disks, \(|\Im y|\le5/24+.02<1/4\), so \(\Re(1+t^2 y^2)>15/16\) for \(0\le t\le1\). Both \(g(y)\) and \(\int_0^1g(ty)\,dt\) are bounded by \(32/15\). Their derivatives cost at most \((32/15)j!50^j\), at most \(1.6\cdot10^6\) through order three. The polynomial terms cost at most \(1.05^4\,3!\,50^3H\) including scale factors. Thus \(B=2\cdot10^6(1+H)\) bounds each difference jet. With \(|g|<3,\ |y^2g|<3.31\), termwise sums in F0 (4) give \(|p_F|,|q_F|\le1000B\). Both integrands are bounded by \(4(1000B)^2\), using analytic squares without complex conjugation. The same bound holds for the integral on the scale ellipse. The two interpolation allowances are below \(10^{-24}\) each.

### Adding orbit error

For \(h_0=y^2g\), substitute the error pair directly into (4). Its contributions are
\[
\begin{aligned}
 p_F&=Q_d'+ygQ_d-h_0^2 k-gP_d+g h_0(D+3)d,\\
 q_F&=P_d'-gQ_d+yg[P_d+(6-3h_0)Dd+(18-17h_0+4h_0^2)d+h_0 k].
\end{aligned}
\]
The inverse averages give \(|(D+3)d|\le M_1,\ |d|\le M_1/3,\ |Dd|\le2M_1,\ |k|\le M_2/3\). Dilation by \(z\le1\) only decreases each budget. Since \(yg,gh_0\le1\), the stable and gauge additions are at most
\[
 \sqrt{1.6[(4M_1+4M_2/3)^2+(21M_1+4M_2/3)^2]},\qquad 3M_1/5+2M_2/15.
\]
The first uses the largest metric eigenvalue. The second follows by bounding the trace and integrating \(y^4\). The checker adds less than \(3.32\cdot10^{-6}\) and \(1.50\cdot10^{-7}\), respectively.

| Exact data after all allowances | Certified inequality | Required |
|---|---:|---:|
| Stable norm throughout the bracket | \(S<.29424\) | \(S<.35\) |
| Lower endpoint | \(\ell<-.001949\) | \(\ell<-.00175\) |
| Upper endpoint | \(\ell>.002398\) | \(\ell>.00175\) |

The stable margin exceeds \(0.05576\). Both endpoint inequalities include the entire gauge error. The bound on \(S\) covers every intermediate scale.

### Why this gives blowup

We use the written ground-state theorem in [F0](../f0/F0.md) §§1–6. For clarity, its input is the full scaled physical pair in radial \(H^3\times H^2(B^5_1)\), with the same \(D,\Delta_5,N\) and time direction. The scalar functional evolves as \(\ell'=\ell+\int y^4g N_{\rm rem}\), where \(N_{\rm rem}\) is the second-order and higher remainder about \(F_0\). In the complementary coordinates (4) the linear coupling is the triangular kernel \(8(1+s^2)^2/(1+y^2)^3\) for \(s<y\). The energy estimate (11) with \(\beta=.6,\omega=.45\) reduces by completing the square to a positive cell matrix bound below \(7.29\). The replay checks the upper bound \(7.19\). This bound uses cell \(L^2\) norms of arbitrary inputs. The inverse averages and evaluation kernels in F0 §§3 and 5 give the nonlinear estimates (12) by integration on closed boxes, also replayed. These are bounds on the continuous space. Norm equivalence, differential identities and the argument below are analytic parts of that theorem.

In its norm \(m=\max(S,200|\ell|)\), use the decreasing envelope \(B'=-.45 B+(17/14)B^2,\ B(0)=.35\). Until contact with \(S=B\) or \(|\ell|=B/200\), variation of constants on the stable part gives \(S\le B-e^{-.45 t}(.35-S(0))\). The gauge faces are strictly outward since \((9/1000)B<1/200\). The two sets of scales exiting each face, including those starting beyond it, are open by strict crossing and continuous dependence. The signed tests make both nonempty. Connectedness and continuation leave an interior scale \(z_*\) trapped for all finite logarithmic times. Hence
\[
 \widehat T=s_d+L(T-s_d)[1+(z_*-1)e^{-5.76}]<T_c<T.
\]
In its own shrinking cone the rescaled pair converges to \(F_0\) in \(\mathcal H_3\) with F0 (6). In particular \((\widehat T-s)u_r(s,0)\to2\) by the continuous representative of the first row. This is a singularity of the actual solution determined by these data, by finite speed.


## 8. Transfer and two-sided theorem

Set \(\mathcal H_k=H^k_{\rm rad}(B^5_1)\times H^{k-1}_{\rm rad}(B^5_1)\), with the intrinsic topology given by these norms. The underlying physical data at time zero are for the reduced field and its physical velocity. Continue \(F_1\) analytically across 1 by §2. Fix a sufficiently small \(\eta>0\) and
\[
 Y=H^4_{\rm rad}(B^5_{1+\eta})\times H^3_{\rm rad}(B^5_{1+\eta}).
\]

**Inputs.** The linearization about the identified profile generates a strongly continuous semigroup on \(\mathcal H_3\), with bounded commuting spectral projections onto the two simple real modes \(E_g=(f_1',2f_1'+yf_1'')\), \(E_*\), growth bound \(\|S(t)\|\le K e^{\mu t}\) and complementary bound \(\|S(t)(I-P)\|\le M e^{-t/64}\), where \(P\) is the sum of the two projections. The [spectral counts](../spectrum/README.md) alone do not establish these evolution estimates. The accompanying paper proves them from the counts and a compactness argument. For the minus conclusion the normalized negative trajectory continues smoothly from the local disk to a fixed amplitude \(-\theta_m\), \(\theta_m>0\). After rescaling that comparison slice to remaining time 1, its data have an extension with a regular physical solution of order \(\mathcal H_3\) in a cone of lifetime strictly greater than 1, through a time strictly greater than 1 inside it. This follows from Theorem A and Lemmas 5a, 5 and 5b of the [negative-orbit proof](../minus/MINUS.md), as shown below.

**Conclusion.** In some open neighborhood of zero in \(Y\) there is a \(C^1\) chart with corrected lifetime \(T(v)\) close to 1 and scalar \(a(v)\). For the actual datum \(F_1+v\) the following hold.

* The hypersurface \(a=0\) has codimension one. There is blowup at \((T(v),0)\) with the scaled state tending to \(F_1\) in \(\mathcal H_3\).
* On \(a>0\) the actual solution blows up earlier at \((\widehat T(v),0)\) with the scaled state tending to \(F_0\) in \(\mathcal H_3\) in the adjusted cone. The ratio bracket in §1 holds relative to the comparison departure slice defined below.
* On \(a<0\) the actual solution extends regularly to a spacetime neighborhood of \((T(v),0)\), with the given data's higher regularity. The size of the neighborhood may depend on the data.

These are two nonempty open sides in the topology of the indicated reduced data, within a single local chart. The transverse coordinate may be arbitrarily small compared with \(\|v\|_Y\). There is no asserted size for the chart. Off its central hypersurface \(T(v)\) is the lifetime of a **corrected** datum. There is no assertion of a global basin boundary, dispersion, absence of other singularities or subsequent global behavior.

### Chart and uniform exit

Let \(P_j=E_j\ell_j\) be the spectral projections, \(P=P_g+P_*\), and let \(N_1\) be the nonlinear remainder about \(F_1\) in the second component. It is analytic with quadratic vanishing on \(\mathcal H_3\). For small initial difference \(U\) solve
\[
 Z(t)=S(t)(I-P)U+\int_0^t S(t-s)(I-P)N_1(Z(s))ds
 -\sum_j\int_t^\infty e^{\lambda_j(t-s)} P_j N_1(Z(s))ds .
\]
In the continuous sup norm with weight \(e^{\omega t},\ \omega=1/128\), the integral operator on the source costs at most \(M/(1/64-\omega)+\sum_j\|P_j\|/(\lambda_j+\omega)\). Contraction on a small ball gives \(C^1\) dependence by the implicit function theorem. The two missing initial coordinates are
\(C_j(U)=\ell_j U+\int_0^\infty e^{-\lambda_j s}\ell_j N_1(Z(s))ds\), with derivatives \(\ell_j\) at zero.

Choose a smooth extension \(h\in Y\) of \(E_*\). Solve \(C_j(\mathcal A_T(F_1+v+\alpha h)-F_1)=0\) for \(T,\alpha\) near \(1,0\), and put \(a=-\alpha\). Dilation is jointly \(C^1\) to the lower space by the one extra derivative and approximation by smooth data. Its \(T\)-derivative on \(F_1\) is \(E_g\). The two columns of the implicit derivative matrix are thus the coordinate vectors. Uniqueness gives \(T(v+ch)=T(v),\ a(v+ch)=a(v)+c\) locally. This proves the open-side description, and decay of the corrected solution proves the first conclusion since \(f_1'(0)>0\).

Write \(\delta=\|v\|_Y\), and let \(\Phi_v\) denote the uncorrected perturbation in this **same** frame with clock \(\tau=\log(T(v)/(T(v)-s))\). The decaying corrected perturbation satisfies \(\|Z_v(t)\|\le C\delta e^{-\omega t}\). The difference initially is \(a\mathcal A_{T(v)}h=a E_*+O(|a|\delta)\). For fixed sufficiently small \(\rho>0\) and \(0<|a|<\rho\), put
\[
 b(t)=|a|e^{\mu t},\qquad \tau_a=\mu^{-1}\log(\rho/|a|).
\]
Use the analytic solution of §§3–4 at signed amplitude \({\rm sgn}(a)b(t)\) minus \(F_1\) as \(V(t)\). It has size \(O(b)\). For \(E=\Phi_v-Z_v-V\) the initial remainder is \(O(|a|(\delta+|a|))\). On \(\|E\|\le b\), the nonlinear forcing is bounded by \(C(\|Z_v\|b+(\|Z_v\|+b)\|E\|)\) by the bounded second derivative and the difference estimate. The variation of constants formula divided by \(b(t)\) cancels the growing exponential. The integrals of \(\|Z_v\|\) and \(b\) cost at most \(C\delta/\omega,\rho/\mu\). The integral growth inequality gives \(\|E\|/b\le C'(\delta+|a|)\), closing the bootstrap through \(\tau_a\) for small \(\delta\). The exit difference from \(F_1+V\) is at most
\[
 C\delta (|a|/\rho)^{\omega/\mu}+C'\rho(\delta+|a|).
\]

Convergence is uniform on compact amplitude intervals about \(\rho\) in the local chart. On the positive side it extends over the fixed additional interval to
\[
 \tau_d=\tau_a+\mu^{-1}\log(b_d/\rho),\qquad
 s_d=T(v)(1-e^{-\tau_d}).
\]
Indeed §§3–4 give a bounded smooth exact reference curve on a slightly larger compact amplitude interval. Finitely many local continuous-dependence steps on that interval work for the entire neighborhood. Thus small phase changes near departure are harmless too. On the positive side apply the bounded restriction and dilation \(\mathcal A_L\) **at departure**, then follow the trial solution for the fixed 5.76 units of its own clock. This requires no further continuation on the full old ball. The uniform bracket bound and both signed inequalities are open in \(\mathcal H_3\) by F0 §3 and uniform boundedness of the bracket dilations. Continuous dependence along the compact reference segment gives the same strict tests after shrinking the chart. This proves the positive conclusion. It also shows why a single certified departure amplitude suffices. The convergence used here is as \(v\to0\), with no fixed-phase limit claimed when approaching another point of the hypersurface.

### Lifetime law on the positive side

Keep the chosen extension \(h\) of \(E_*=(e_*,(\mu+1+D)e_*)\), where \(e_*(0)=1\) for the **reduced field**. The coordinate is \(a(v)=-\alpha(v)\), so that \(a(ch)=c\) near zero. For \(a(v)>0\) in this chart, the comparison slice satisfies \(a(v)e^{\mu\tau_d}=b_d\). Hence
\[
 T(v)-s_d=T(v)\bigl(a(v)/b_d\bigr)^{1/\mu}.
\]
For the interior scale \(z_*(v)\) selected by trapping, put
\[
 \kappa(v)=\frac{\widehat T(v)-s_d}{T(v)-s_d}
 = L\,[1-(1-z_*(v))e^{-5.76}].
\]
Subtraction gives the lifetime law
\[
 T(v)-\widehat T(v)=C(v)\,a(v)^{1/\mu}T(v),\qquad
 \boxed{0.63895162<C(v)=(1-\kappa(v))b_d^{-1/\mu}<0.63895323}.
\]
The factor is enclosed uniformly. The selected scale may depend on the datum. No equality to a single universal decimal coefficient is needed. For this enclosure the checker uses \(L=0.147306\), the **exact** \(b_d\) of §1 and the entire signed-root bracket for \(\mu\) from §2. As \(z\) increases, \(\kappa\) increases and the coefficient decreases. Both endpoint evaluations use interval powers. The strict tests, and hence this same enclosure, transfer to the neighborhood by the preceding continuity argument.

### Actual data on the minus side

Use a separate comparison time on \(a<0\). For \(0<\rho<\theta_m\), put
\[
 \tau_m=\tau_a+\mu^{-1}\log(\theta_m/\rho),\qquad
 s_m=T(v)(1-e^{-\tau_m}).
\]
Here the signed amplitude is \(-\theta_m\). The negative-branch proof uses \(\theta_m=b_0/2\), beyond the radius \(.37b_0\) used in §3. The negative-branch disk estimate and identification supply that segment. Continuous dependence over the fixed interval starting at \(\tau_a\) gives convergence at \(\tau_m\) to the negative reference data. All lengths at \(s_m\) are measured in units of \(T(v)-s_m\).

To see why the stated input follows from the negative-branch result, note that its Lemma 5b gives a smooth extension at **arrival** on a cone \(0\le t<1+\eta_1,\ |x|\le1+\eta_1-t\), \(\eta_1>0\), in arrival units. Extend the smooth data at the comparison slice to a larger ball. The finite regular segment from comparison to arrival persists on a slightly larger cone by continuous dependence under dilation and finite speed. The arriving data therefore have a collar. They agree on the unit ball with the data of Lemma 5b. The collar construction below, applied at arrival to this difference, gives regular development in a slightly larger arrival cone through time 1 and a little beyond. Joining the two segments and reducing the enlargement if necessary gives a cone of lifetime greater than 1 in **comparison** units. This argument uses finite-time openness only on compact subsets of the enlarged cone.

For the actual datum at \(s_m\), the normalized unit-ball solution likewise has a spatial collar. Enlarge \(T(v)\) slightly within \(1+\eta\). The initial dilation varies continuously and the logarithmic time needed to reach \(s_m\) decreases. Finite-time openness and finite speed give the collar, whose width need not be uniform.

Fix a regular reference extension \(B\) at the minus comparison slice \(s_m\). For nearby unit-ball data add a bounded radial \(H^3\times H^2\) extension of their difference to \(B\), obtaining \(B'\). By continuous dependence this still has regular development through time 1 with some spatial margin. Take whole-space extensions with cutoffs far enough out for this argument. If \(A\) agrees with the actual data on the slightly larger available ball, \(D_0=A-B'\) vanishes on the unit ball. The pair
\[
 B'+D_0-D_0(\,\cdot\,/(1+\gamma))
\]
agrees with the actual data up to \(1+\gamma\) within the collar and tends to \(B'\) in \(H^3\times H^2\) as \(\gamma\downarrow0\). Choose \(\gamma\) small enough for existence inside the larger reference cone through time 1 and a little beyond. By finite speed the agreement cone \(r<1+\gamma-t\) then supplies an actual neighborhood of the reference vertex. Higher regularity follows by restricting slightly inside the agreement cone and using persistence. In particular this argument uses no openness of an \(L^\infty\) derivative test in the lower exit topology.


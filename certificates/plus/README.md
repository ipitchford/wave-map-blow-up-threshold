# Positive orbit and capture

The [proof](PLUS.md) follows the positive branch from the one-turn profile to a smaller backward cone. The [common driver](../README.md) in full mode recomputes [these bounds](expected.log) from the [nodal data](sources/series.json). The [controls](../controls.log) are separate from the numerical bounds.

| Quantity | Certified bound |
|---|---:|
| Time in the smaller cone | 144 steps of 0.04, ending at 5.76 |
| All-orders disk | trial radius \(3.104\cdot10^{-29}\), returned less than \(1.553\cdot10^{-29}\) |
| Scale bracket | \([0.99353,0.99813]\) |
| Stable norm, including error | \(S<0.29424\) |
| Left and right gauges, including error | \(\ell_-<-0.001949\), \(\ell_+>0.002398\) |
| Ratio \(\kappa=(\widehat T-s_d)/(T-s_d)\) | \(0.14730299677<\kappa<0.14730513199\) |
| Lifetime coefficient | \(0.63895162<(1-\kappa)b_d^{-1/\mu}<0.63895323\) |

Here \(e_*(0)=1\) for the reduced field, \(b_d=0.36428\cdot17.0738131031\) exactly, and \(\mu\) ranges over the enclosed growing root. The lifetime law uses the coordinate \(a=-\alpha\) with the fixed extension \(h\) in §8. Its transfer to nearby data uses the evolution estimates listed there, which the accompanying paper proves. The opposite side uses the [negative orbit](../minus/README.md).

### Reading the signed bounds

The final line of intervals uses rounded centers and radii. The preceding two lines also give the signs directly. The gauge error is at most \(1.49665\cdot10^{-7}+3.87\cdot10^{-13}<1.50\cdot10^{-7}\). Rounding outward from the polynomial endpoint intervals therefore gives
\[
 \ell_- \le -0.00194933+1.14\cdot10^{-9}+1.50\cdot10^{-7}<-0.001949,
\]
\[
 \ell_+ \ge 0.00239889-2.66\cdot10^{-9}-1.50\cdot10^{-7}>0.002398.
\]
The checker tests the stated inequalities before formatting the intervals.

## Reproduction

1. [base.py](base.py) encloses the profile and matches the mode. [spec.py](spec.py) supplies polynomial arithmetic. The trial coefficients have 111 amplitude rows of 201 spatial values. The barrier is a separate row. The decimal eigenvalue in the data file is unused.
2. [manifold.py](manifold.py) bounds the coefficient errors and infinite tail, then supplies the history estimates and the certified mode interval. [bounds.py](bounds.py) gives the interpolation and second-derivative bounds.
3. [orbit.py](orbit.py) rescales both rows. Each step charges jumps and the continuous residual, then propagates four error bounds. The column V is the linear ceiling on the last time cell of that step. The two defect columns bound the gradient cost and the second dilation derivative.
4. [bracket.py](bracket.py) checks both endpoint gauges and bounds the energy over every scale by interpolation with a uniform remainder. The final inequalities include all orbit errors. The coefficient uses the whole mode interval and both scale endpoints.

## Checks with known answers

[examples.py](examples.py) compares the production formulas with algebraic identities and solutions on manufactured inputs. It tests the gauge symbolically, obtains the profile jets by integrating a rational power series and integrates the energy for \(P=1+y,\ Q=2y-1\) exactly. The result is \(46/15\).

For the residual, \(p(t,x)=t\) gives 3 at time zero. The test checks both the coefficient and the full continuous bound. The scalar example has zero initial values and \(Z''+3Z'=\rho\), with \(e^{-3\Delta t}=1/2\). The transport tests use its known forcing. The disk examples include an implicit tail equation with solution 8. The data checks evaluate the mode, the barrier and twelve residual coefficients independently of the file digests.

The quick examples test these formulas on specific inputs. The all-orders disk, continuous propagation and uniform bracket require the full calculation.

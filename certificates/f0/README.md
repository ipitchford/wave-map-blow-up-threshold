# Ground-state entry

[The proof](F0.md) gives a trapping test for the shrinking cone of \(f_0(y)=2\arctan y\). Both modes of the [common driver](../README.md) run the entire [ground-state calculation](check.py). The numerical output is in [expected.log](expected.log).

For data scaled with a trial remaining lifetime \(d\), the automatic tests require the full slice out to \(41/40\). The sufficient radii are \(1/80\) in the radial jet norm and \(1/40\) in the intrinsic energy norm of §1. The direct test in §2 instead uses a scale interval. It requires \(S<7/20\) throughout and strict opposite endpoint signs beyond the gauge thresholds \(\pm7/4000\). Section 8 converts errors only for \(0<z\le1\). It gives no data outside the unit cone.

The calculation checks the gauge, generator, kernels and source formulas by exact algebra. The interval calculation uses 256 cells for the linear operator, 4096 for the nonlinear terms and 1024 for the slice estimates, with 16 scale cells for profile curvature. Cell bounds apply to the continuous integrals. Sections 3–7 prove norm equivalence, continuation and selection of the lifetime.

The seven rejections in the component log test projection, a kernel sign, a larger kernel, a signed endpoint used as a magnitude, a larger radius, a velocity perturbation and a zero bracket. The [additional controls](../controls.log) exercise the coefficients of the actual formulas. Failure of a sufficient bound does not prove instability.

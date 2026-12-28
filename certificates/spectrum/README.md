# Spectrum of the one-turn profile

Run the [common driver](../README.md) in full mode to reproduce [expected.log](expected.log). The [calculation](certificate.py) uses the two starting slope values in its source and needs no profile or trajectory file. Quick mode checks the profile, the cutoff inequalities and the real samples. It omits the winding counts.

## What the counts mean

The equation for the angle mode \(e^{\lambda\tau}v(y)\) is
\[
 (1-y^2)v''+(2/y-2(\lambda+1)y)v'
 -\lambda(\lambda+1)v-Wv/y^2=0 .
\]
For the physical problem \(W=2\cos(2f_1)\). The slopes enclosed at the start of the log determine the same profile as [§2 of the positive orbit proof](../plus/PLUS.md). The following rectangles all have imaginary range \([-18,18]\). Counts include multiplicity.

| Potential | Real range | Zeros of the matching determinant |
|---|---|---:|
| Physical | \([0,5/4]\) | 1 |
| Physical | \([0,7]\) | 2 |
| Physical | \([-1/32,7]\) | 2 |
| \(2-35y^2/4\) | \([0,7]\) | 1 |

Differentiating with respect to the vertex time gives the physical mode \(v=yf_1'\) at 1. Opposite signs of the determinant at 6.33362532 and 6.33362533 place a second real root strictly between them. These two roots exhaust the largest rectangle and are simple there. For the altered potential, substituting \(v=y\) gives \((\lambda+1)(\lambda+2)=35/4\), with root \(3/2\). At 1 the altered determinant is strictly positive. Enclosure of zero at a known root serves as a consistency test.

## Reading the calculation

The spatial coordinates are \(t=2y/(1+y)\), \(q=1-t\). The two shooting solutions match at \(t=q=1/2\). The profile check encloses the two slopes by an interval inclusion and covers the full radial interval by series patches. In the mode equation put \(F=y(1+y)^{\lambda-1}v\). Then
\[
 t^2 q F_{tt}-\lambda t^2 F_t=WF.
\]
Normalize the left solution by \(F_L=t^2+O(t^3)\) and the right by \(F_R(0)=\prod_{j=0}^5(\lambda+j)/120\) in \(q\). The first six recurrence steps at the right cancel the parameter factors before evaluation. At \(\lambda=0\) the regular right solution has zero constant term and nonzero linear term. The determinant printed as W in the log is \(-F_{L,t}F_R-F_LF_{R,q}\).

Each edge is covered continuously. The degree-192 cosine interpolant has a uniform error at most \(4M/((\rho-1)\rho^{192})\), with \(\rho=5/3\) and \(M\) the determinant majorant on the enclosing ellipse. Indeed contour integration bounds coefficient \(k>0\) by \(2M\rho^{-k}\), and each omitted cosine and its alias together cost at most twice that bound. The check subdivides until the image of each subarc lies in a disk avoiding zero and the endpoint argument increment is unambiguous. Reflection gives the lower path. Thus the sum along the upper path in units of \(\pi\) is the winding number. Shared edges are evaluated once.

The cutoff line records the numerical inequalities for the exterior estimate and the interior flux contradiction. These checks and the finite counts do not by themselves establish a bound for the evolution on the complementary subspace. The evolution estimates used for transfer are listed in §8 of the positive orbit proof, and the accompanying paper proves them.

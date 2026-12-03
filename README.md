# Exact fabrication-limited capacity of a pixelated dielectric image guide

**Result.** For the finite-aperture Maxwell family below, the optimal continuous-material and budgeted binary capacities have exact closed forms. In one three-pixel example the gap decreases from 0.50790340 to 0.23383190 bits per use as the budget increases. The latter gap persists when every cell is editable. A separate exact certificate proves a positive gap throughout a ±2% frequency band.

This is an answer for a specified family, as requested by Hyoseok Park’s [Physics Commons proposal #128](https://github.com/OpenRSI-Foundation/physics-commons/issues/128). Its scope is a shielded image guide with independently excited spatial channels, a fixed pitch and material grid, and ideal lossless materials. The proposal is awaiting intake and has no official checker. This research draft includes a reproducible verifier. Codex performed the mathematics and checks; Willy Nilsson initiated and coordinated the investigation.

## Geometry and admissible designs

At vacuum wavelength \(\lambda_0\), place \(J\ge1\) identical straight coaxial pixels in a fixed conducting screen. For specificity one may use a row at pitch \(\ell=\lambda_0/10\), rectangular footprint \(J\ell\times\ell\), and inner and outer radii \(\lambda_0/100,\lambda_0/40\). The ports are the individual incident and transmitted TEM modes, normalized to unit power. The fixed perfect conductors are waveguide boundaries. Each **editable cell** fills the complete dielectric annulus over one axial interval. The two editable materials are reciprocal, nondispersive, nonmagnetic dielectrics of relative permittivity \(1,c^2\). Geometry, material choice and power normalization are identical in the two optimizations.

Take positive odd integers \(p<q<h\), set \(s=q/p,\ c=h/p,\ R=s^2\), and use input and output lead **refractive indices** \(1,R\), respectively. Each pixel contains an even number \(L\ge2\) of cells of thickness \(p\lambda_0/4\). Slab thickness is \(Lp\lambda_0/4\). The background has index 1 everywhere. A binary design changes up to \(M\) cells to \(c\); the relaxation allows each cell’s permittivity to range over \([1,c^2]\). Thus every index in \([1,c]\) is available to the relaxation. Write \(S=P/N_0\) for the total input power divided by the per-detector noise variance. Capacities below are bits per complex channel use.

The TEM reduction is exact here. In each straight annulus the radial electric and azimuthal magnetic fields both have transverse profile proportional to inverse radius. At every planar interface both tangential boundary conditions hold pointwise after matching their two scalar amplitudes. The normal electric and magnetic components vanish. The fields also obey the fixed conductor conditions. There is no transverse discontinuity in the dielectric within an annulus, and no energy passes between shields. Thus no neglected evanescent coupling or effective-medium fit is needed. [MIT, electromagnetic waves on transmission lines](https://web.mit.edu/6.013_book/www/chapter14/14.2.html)

## The two optima

Use admittance units in which a TEM wave in a dielectric of index \(n\) has admittance \(n\). The transfer matrix of a cell at phase delay \(\phi\) is
\[
 B(n,\phi)=\begin{pmatrix}\cos\phi&i\sin\phi/n\\i n\sin\phi&\cos\phi\end{pmatrix}.
\]
At the design frequency both binary materials are odd quarter-wave layers. Number cells from the input starting at 1. Multiplication in pairs gives a total matrix, up to an overall sign, of \(\operatorname{diag}(c^k,c^{-k})\), where \(k\) is the number of high-index even cells minus the number of high-index odd cells. The loaded input admittance is \(R c^{-2k}\). Its power transmission is
\[
 T_k=\frac{4Rc^{2k}}{(R+c^{2k})^2}
     =\operatorname{sech}^2(\log s-k\log c).
\]
This product retains all multiple reflections. [Quarter-wave multilayer transfer matrices](https://www.eleceng.adelaide.edu.au/personal/dabbott/publications/OCS_withayachumnankul2008.pdf)

Since \(1<s<c\), only \(k=0,1\) can maximize \(T_k\). One even-cell edit realizes \(k=1\); the background realizes 0. Every other binary layout is weakly dominated in that pixel by one of these two choices at no greater cost. Write \(a=T_0,\ b=\max(T_0,T_1)\). An edit strictly improves transmission exactly when \(q^2>ph\). The exact best binary gain vector consists of \(m=\min(M,J)\) entries \(b\) and \(J-m\) entries \(a\). If an editable mask is prescribed in addition to the budget, cap \(m\) also by the number of pixels with at least one editable even cell. Pixels lacking such a cell cannot improve. The same proof works because power capacity is nondecreasing in each diagonal-channel gain.

In the relaxation put index \(s\) in the final cell of each pixel and leave all preceding cells at the input index 1. The final cell is an odd quarter-wave transformer with \(s^2=R\). Its input admittance is exactly 1. Each pixel therefore attains unit transmission; passivity gives a matching upper bound on every singular value. The relaxed capacity is
\[
 C_{\rm rel}=J\log_2(1+S/J).
\]
For the binary capacity the input covariance can be taken diagonal by Hadamard's determinant inequality. The optimal allocations solve the scalar concave maximization. With \(d=1/a-1/b\), the answer is

| Condition | \(C_{\rm bin}\) |
|---|---|
| \(m=0\) or \(a=b\) | \(J\log_2(1+aS/J)\) |
| \(m=J>0\), or \(0<m<J\) and \(S\le md\) | \(m\log_2(1+bS/m)\) |
| \(0<m<J,\ S>md\) | \(m\log_2(bw)+(J-m)\log_2(aw)\), where \(w=(S+m/b+(J-m)/a)/J\) |

Indeed positive-power channels have \(x_i=(w-1/T_i)_+\) with \(\sum_i x_i=S\). This proves equality of the upper and attainable lower bounds for the gap \(C_{\rm rel}-C_{\rm bin}\). It is strictly positive whenever \(S>0\) for the stated \(1<s<c\), since even the best binary gain is strictly below 1. It vanishes at zero power. The result combines standard transmission matrices and parallel-channel water filling with the integer optical-thickness constraint. [Amaolo et al., photonic capacity optimization](https://www.nature.com/articles/s44310-025-00104-2) · [Kuang, Miller and Miller, channel-strength bounds](https://arxiv.org/abs/2205.05150)

## Dependence on aperture and power

The budget saturates after one favorable edit per accessible pixel. Increasing depth by pairs of cells at the same feature size cannot close the resonance gap. At fixed \(J,m\), the high-power gap tends to \(-m\log_2 b-(J-m)\log_2 a\). At low power its leading coefficient is \((1-T_{\max})/\ln 2\) times \(S\), with \(T_{\max}=b\) when \(m>0\) and \(a\) otherwise.

To enlarge the aperture keep the pitch, radii, wavelength and slab thickness fixed and add pixels. Area is \(J\ell^2\). At fixed power per pixel and fixed editable fraction, the gap is extensive, with the per-pixel gap given by the same table. At fixed total power \(S\) and fixed positive \(m\), \(C_{\rm rel}\to S/\ln 2\). If \(S>md\), \(C_{\rm bin}\to m\log_2(b/a)+a(S-md)/\ln 2\); below this threshold its value is already independent of \(J\) once \(J>m\).

## Exact checks and a bandwidth certificate

Run **python -I check.py** with ordinary Python 3. The verifier enumerates each of the \(2^{12}=4096\) binary layouts for three pixels and four cells per pixel, for each of three material triples. It checks all 13 budgets and five SNRs per triple. Numerical logarithms are unnecessary for comparisons: \(2^C\) is rational. A separate field-reflection recursion, with each layer split into 1, 4 and 16 pieces, checks the transmission coefficients. The tests include contrasts for which another edit improves transmission, leaves it unchanged at a tie, or is counterproductive.

For \(p,q,h=3,5,7\), \(a=225/289,\ b=1225/1369\). At \(J=3,\ S=3\), the relaxed capacity is 3. For \(M=0,1,2,3\) the exact formula gives gaps of approximately **0.50790340, 0.41380236, 0.32239856 and 0.23383190** bits per use. Additional edits give the last value.

For these indices and \(L=4\), write \(z=e^{i\pi f/(2f_0)}\). Every matrix entry is a rational Laurent polynomial in \(z\), with cosine \((z^j+z^{-j})/2\) and \(i\sin=(z^j-z^{-j})/2\) for \(j=3,5,7\). Put \(D=(1,1)B_1 B_2 B_3 B_4(1,R)^{\mathsf T}\); then \(T=4R/|D|^2\). For real frequencies the polynomial \(D(z)D(z^{-1})\) is a sum of even cosines. The checker converts it to a polynomial in \(u=\cos(\pi f/f_0)\) via the Chebyshev recurrence. For \(|f/f_0-1|\le1/50\), \(u\in[-1,-1+1/500]\), since \(1-\cos x\le x^2/2\) and \(\pi<22/7\).

The extrema of the rational Bernstein coefficients bound the polynomial over this whole interval. Exact comparisons for all 16 binary words give \(T<0.91\). The one continuous design \((1,1,1,5/3)\) has \(T>0.99\) throughout. At every frequency in the band, any aperture and budget therefore satisfy
\[
 C_{\rm rel}-C_{\rm bin}\ \ge\ J\log_2\!\frac{1+0.99\,S/J}{1+0.91\,S/J}.
\]
This is a per-frequency guarantee under the stated nondispersive Maxwell model. The resonance formula above is exact; the off-resonance inequality is a certified bound. Neither establishes a general loss for an unshielded free-space imager. The ingredients predate the proposal; priority for this combined family-specific result has not been established.

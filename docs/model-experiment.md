# Validation of pBASEX with a synthetic VMI experiment

## Abstract

A velocity-map image is a two-dimensional projection of a three-dimensional
electron distribution. We simulated individual electrons from a known source,
projected them onto a detector, and analyzed the resulting images and shot
checkpoints with PBASEX-Julia. The pilot used a 49 × 49 detector and nine energy
windows. Across six interior windows, nominal 95% intervals for independent
Poisson shots covered the noiseless pBASEX spectrum and even-order anisotropies
in 92–96% of simulated acquisitions. In one of those windows, the shot
bootstrap covered the physical spectrum in only 59% of acquisitions because
the noiseless fit already differed from the source. With correlated shot
brightness, 12-shot blocks raised median spectrum coverage from 68% to 83%.
A separate simulation of spatially varying detector efficiency reduced the
fitted total yield by 10.9% and shifted the angular anisotropy.
On a centered 1023 × 1023 detector, the existing basis resolved the
synthetic 4d doublet and reproduced the weak outer features. Isolated-line
inversions traced the nearby ripples to the strong 4d line. Regularization
reduced the ripples and stabilized $\beta_2$ in the weak tail, with a
small additional loss in peak height.

## 1. Research questions

The experiment asks whether pBASEX recovers the input spectrum and angular
anisotropy $\beta_\ell$, whether the reported uncertainty tracks variation
between repeated acquisitions, and how a known detector response shifts both
quantities. A synthetic source gives us access to the emitted 3D electrons,
the expected detector image, and repeated noisy realizations of that image.
We use all three to distinguish errors in reconstructing the source from
errors in estimating sampling variability.

## 2. Methods

### 2.1 Source distribution

The model describes an axisymmetric source with any number of components.
Let $S_k(E)$ be the expected yield per shot per unit energy in component $k$.
For polar angle $\theta$ from the symmetry axis, the mean distribution is

$$
\frac{d^2N}{dE\,d\Omega}
=\frac{1}{4\pi}\sum_k S_k(E)
\left[1+\sum_{\ell\geq 1}\beta_{\ell k}(E)P_\ell(\cos\theta)\right].
$$

Each spectrum is nonnegative and integrable. Each angular density is
nonnegative over its energy support and all directions. The pilot used four
components with overlapping support and different angular distributions,
including a shoulder with $\beta_2$ opposite in sign to that of the nearby
line. The quadrant model used $\ell=0,2,4$. A separate half-plane model
added $\ell=1$ to test recovery of an axial asymmetry. The pilot's components
are tabulated below. The argument $r$ is the velocity radius in detector
pixels, and $E=r^2$ in the chosen energy coordinate.

| Component | Radial support (px) | Mean electrons per shot | $\beta_2(r)$ |
| --- | ---: | ---: | --- |
| Threshold continuum | 4–22 | 16 | $0.22\cos(r/4)$ |
| Broad band | 6.1–14.9 | 10 | $0.64-0.019r$ |
| Asymmetric shoulder | 11.4–19 | 6 | $-0.52+0.015(r-15.2)^2$ |
| Narrow outer line | 18.05–20.15 | 2 | $0.53$ |

The radial count density of the continuum is proportional to
$t^2(1-t)^3$ on $0<t<1$, where $t=(r-4)/18$. The other components use
compact bumps $[1-((r-c)/w)^2]_+^3$, with center and half-width $(c,w)$
of $(10.5,4.4)$, $(15.2,3.8)$, and $(19.1,1.05)$, respectively. The
shoulder has an additional factor $1+0.6(r-15.2)/3.8$. These radial
densities are normalized to the rates in the table and converted to
energy density with $dr/dE=1/(2r)$. The four $\beta_4$ coefficients are
$0.09$, $-0.13$, $0.15$, and $0.20$, respectively. In the half-plane case,
the corresponding $\beta_1$ coefficients are $0.13\sin(r/3)$, $-0.18$,
$0.25$, and $-0.25$.

![Input spectra and beta₂ for each of the four modeled components and their sum](model-experiment-source.png)

*Figure 1. Prescribed source before detector projection. The dark curves
show the total spectrum and yield-weighted $\beta_2$. Vertical guides mark
the analysis windows. The narrow outer line is visible as a separate source
component here. Figure 2 shows the reconstruction of the combined source.*

### 2.2 Shot statistics and detector projection

For shot $s$, the count from component $k$ was drawn from a Poisson
distribution with mean $A_{sk}\int S_k(E)\,dE$, conditional on its
multiplier $A_{sk}$. We sampled each electron's energy from the normalized
component spectrum, its polar angle from the angular density at that
energy, and its azimuth uniformly. The shot roster included empty shots
and preserved acquisition order.

| Case | Shot and detector model |
| --- | --- |
| Independent Poisson | Fixed component rates and an ideal detector. |
| Brightness and composition variation | Each shot draws a shared brightness multiplier and independent component multipliers. |
| Serial correlation | The shared latent brightness follows a stationary Gaussian AR(1) process with lag-one correlation 0.75. The component multipliers remain independent across shots. |
| Odd-order recovery | Independent Poisson shots with the half-plane source. |
| Detector loss | Paired copies of the independent Poisson shots with a position-dependent probability of keeping each hit. |

The brightness and component factors were of the form
$\exp(\sigma Z-\sigma^2/2)$ with standard-normal $Z$ and $\sigma=0.75$
and $0.65$, respectively. Both factors have mean one, so the mean source
for the even-order ideal-detector cases is the same. The correlation of
0.75 applies to the latent Gaussian process.

With the symmetry axis in the detector plane, we discarded the
line-of-sight coordinate of each 3D event. Binning these events samples
the forward Abel image without using the inversion basis. We wrote the
same detector events to an integer histogram and a shot checkpoint. For
the detector-loss case, the retention probability at detector coordinates
$(x,z)$ was $0.95-0.40(z/22)^2-0.12(x/22)^2$, where $z$ is the
polarization axis. A separate random stream applied the losses to a copy
of the same incident events. [Original pBASEX paper](https://doi.org/10.1063/1.1807578)

### 2.3 Analysis and reference values

Each case comprised 240 independent acquisitions of 160 shots. The
bootstrap used 600 draws per acquisition. The detector had 49 × 49 unit
pixels centered at one-based coordinates $(25,25)$. The nine energy
windows were defined by squaring radial edges of 0, 7, 10, 12.5, 14.5,
16.5, 18.5, 20.5, 22.5, and 24 pixels. We used Gaussian radial basis
functions with centers spaced by 1.5 pixels from 0 to 24, width parameter
1.25 pixels, and regularization $\mathrm{reg}=0.0005$. These settings were
fixed throughout the pilot and the block-length sweep.

The acquisition seeds were $100{,}000i+j$, with $j=1,\ldots,240$ and
$i=1,2,3,4$ for the independent Poisson, fluctuating, serially correlated,
and odd-order cases, respectively. The Julia Xoshiro bootstrap seeds used
an offset of $5{,}000{,}000$ from the acquisition seeds. The detector-loss
random stream used an offset of $8{,}900{,}000$ from the independent
Poisson seeds. The block sweep reused the serially correlated acquisitions
and bootstrap seeds at lengths 1, 4, 8, 12, 16, 24, 32, and 48.

| Reference | Calculation |
| --- | --- |
| Physical population truth | Integrate the input yield and angular components over each window. Divide the integrated yield by the window width for the spectrum. Divide each integrated angular component by the integrated yield for $\beta_\ell$. |
| Realized 3D sample | Count the simulated electrons in the window and calculate $(2\ell+1)$ times the sample mean of $P_\ell(\cos\theta)$ before projecting. |
| Mean-image fit | Independently integrate the model density along the line of sight and across each detector pixel, then run pBASEX on those expected pixel counts. |

The quadrature refinement changed the expected images by less than
$2.4\times10^{-5}$ in relative summed absolute pixel difference. The
integrated ideal image had 5,440 expected electrons to within 0.001
electron. The gap between the physical truth and the mean-image fit
measures the reconstruction bias at the chosen settings. For $\beta$,
the mean of the noisy ratios can differ from the ratio fitted to the mean
image because division is nonlinear.

We used `pbasex_counts()` to propagate independent pixel counting errors and
`pbasex_shots()` to compute whole-shot percentile intervals. In Figure 3,
the Poisson intervals are the estimate plus or minus 1.96 standard errors.
Those intervals are a normal approximation applied to the reported standard
errors. Coverage is the fraction of defined intervals containing the specified
reference. We report coverage separately for the two references. The six
interior windows in the quantitative comparisons span 49–420.25 detector
px². Each had 240 defined intervals per method for the cases in Figures 2–4.
See [counting-error estimation](counting-errors.md) and
[shot-resolved uncertainties](shot-uncertainties.md).

## 3. Results

### 3.1 Spectrum and angular recovery

![Relative positions of the physical truth, mean-image fit, and recovered spectrum and beta across repeated acquisitions](model-experiment-recovery.png)

*Figure 2. Recovery in the independent Poisson cases. The dark staircases
give the physical population truth. Orange diamonds mark the noiseless
mean-image fit. Teal symbols mark the mean and the 16th–84th percentiles of
observed fits across acquisitions. Shading marks $\beta$ windows with zero
physical yield or fewer than 90% defined bootstrap intervals.*

The reconstructed mean follows the main spectral structure and recovers
sign changes in the angular coefficients. Across the six interior windows,
the maximum absolute differences between the mean-image fit and physical
truth were 1.00 electron per px² in the quadrant spectrum, 0.088 in
$\beta_2$, 0.006 in $\beta_4$, and 0.042 in $\beta_1$ in the half-plane
case. Spectrum values in Figure 2 are per 160-shot acquisition.

In the 272.25–342.25 px² interval, the mean-image fit returned 6.33
electrons per px² versus a physical value of 5.33. The next interval,
342.25–420.25 px², contained most of the injected outer line. Its fitted
value was 3.96 versus a physical value of 4.42. This is a bias in the
combined spectrum. The experiment did not invert the outer line in
isolation, so these differences do not establish how much of its yield
moved between the two windows. In the weak 420.25–506.25 px² window, both
counting and shot methods returned zero defined angular intervals in the
independent quadrant case.

### 3.2 Coverage of sampling uncertainty

![Pointwise coverage against physical truth and the mean-image fit for Poisson, fluctuating, and correlated acquisitions](model-experiment-coverage.png)

*Figure 3. Coverage of nominal 95% intervals. Filled markers use the
mean-image fit, and open markers use physical population truth. Vertical
bars are 95% Wilson intervals for the mean-image coverage estimates.
Points based on fewer than 216 defined intervals out of 240 are omitted.*

For independent Poisson shots, spectrum and even-order $\beta$ coverage
against the mean-image fit was 92–96% across the six interior windows,
counting both uncertainty methods. In the 272.25–342.25 px² window,
the shot-bootstrap spectrum interval covered the mean-image fit in 94%
of acquisitions and the physical truth in 59%. The difference is
consistent with the noiseless spectrum bias in Figure 2. An interval
can accurately describe the spread of the fitted spectrum while missing
the physical source more often than its nominal confidence level implies.

When brightness and composition fluctuated independently across shots,
spectrum coverage against the mean-image fit was 66–86% for the Poisson
intervals and 92–96% for the shot bootstrap. As a check on cross-window
pairing, the difference between window 5 and window 4 yields had an
empirical standard deviation of 103.2 electrons in the independent
Poisson case. The root mean square bootstrap standard error calculated
from paired draws was 101.3 electrons.

### 3.3 Serial correlation and block length

![Coverage and standard error calibration as a function of moving-block length](model-experiment-block-coverage.png)

*Figure 4. The same 240 correlated acquisitions were reanalyzed at eight
block lengths. Thin curves correspond to individual interior windows.
The thick curve is their median. Dashed lines mark 95% coverage and a
standard-error ratio of one.*

With serial correlation, resampling single shots gave 63–74% spectrum
coverage against the mean-image fit, with a median of 68%. At a block
length of 12, coverage was 80–84%, with a median of 83%, and the reported
standard error was 79–82% of the empirical spread. None of the tested
lengths achieved nominal spectrum coverage. For $\beta_2$ and $\beta_4$,
single-shot resampling gave median coverages of 95% and 94%,
respectively. Increasing the block length reduced angular coverage.
The shared brightness factor changes yield directly and can largely
cancel when an angular component is divided by the isotropic component.
This experiment establishes the behavior for the simulated process and
160-shot acquisitions.

### 3.4 Position-dependent detector efficiency

![Paired differences in spectrum and beta when applying the simulated detector loss](model-experiment-detector-loss.png)

*Figure 5. Difference between degraded and ideal fits for paired
acquisitions. Orange diamonds show differences between the independent
mean-image fits. Teal bars show 95% Monte Carlo intervals for the mean
paired shift across acquisitions.*

The efficiency model reduced the fitted total yield by 10.9%. In the
342.25–420.25 px² window it shifted $\beta_2$ downward by about 0.21.
The detector preferentially lost events farther along the polarization
axis. The paired experiment measures the effect of the imposed
efficiency map without confounding that effect with changes in the
incident electrons. These shifts apply to the specified synthetic
detector response.

## 4. Verification with a realistic synthetic spectrum

The small-grid pilot tested uncertainty coverage under controlled shot
statistics. The next experiment used a spectrum patterned on the marked
features of an experimental VMI trace and a full-sized detector. This
stage used the expected detector image to measure reconstruction errors
before adding shot noise.

### 4.1 Ground truth

![Synthetic spectrum with the identified photoelectron lines, nine Auger features, and the input beta₂ and beta₄](realistic-vmi-ground-truth.png)

*Figure 6. Prescribed spectrum and angular coefficients. The inset
expands the weak outer lines. Thin steps in the lower panel show the
yield-weighted truth on a 400 px² window grid. The inversions below use
the basis's native grid.*

The model uses the squared detector radius $E$ as its energy coordinate,
in px². Line centers and relative intensities were chosen to resemble
the marked features. Each line contributes
$H\exp[-(E-E_0)^2/(2\sigma_E^2)]$, where $H$ is its peak height in
relative units. The model includes a continuum
$1+18\exp(-E/14500)$ with $\beta_2=0.04$ and $\beta_4=0$. The sharp
origin spike in the reference trace was excluded from the source model.
The full source is defined on 0–120,000 px². Table values are synthetic
inputs, with A1–A9 identifying the marked Auger features in increasing
radius.

| Component | $E_0$ (px²) | $\sigma_E$ (px²) | $H$ | $\beta_2$ | $\beta_4$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| A1 | 11,500 | 410 | 30 | 0.08 | 0.04 |
| A2 | 14,500 | 400 | 23 | −0.19 | 0.07 |
| A3 | 19,700 | 460 | 24 | 0.22 | −0.08 |
| A4 | 22,600 | 560 | 16 | −0.16 | 0.10 |
| A5 | 27,200 | 510 | 15 | 0.29 | −0.10 |
| A6 | 30,300 | 440 | 13 | −0.25 | 0.07 |
| $4d_{3/2}$ | 32,700 | 485 | 143 | 0.83 | 0.09 |
| $4d_{5/2}$ | 35,400 | 530 | 201 | 0.69 | −0.12 |
| A7 | 42,000 | 660 | 15 | −0.28 | 0.08 |
| A8 | 45,100 | 740 | 25 | 0.16 | −0.09 |
| A9 | 48,000 | 810 | 28 | −0.33 | 0.12 |
| $5s$ | 96,000 | 920 | 7 | 1.18 | 0.03 |
| $5p_{1/2}$ | 108,800 | 1,060 | 5.8 | 0.39 | −0.09 |
| $5p_{3/2}$ | 111,500 | 1,200 | 10 | 0.61 | 0.16 |

The angular coefficients of the combined spectrum are the
yield-weighted averages of the line and continuum coefficients at
each energy. All odd orders and all orders above four were set to zero.
We checked nonnegativity by minimizing
$1+\beta_2P_2(\mu)+\beta_4P_4(\mu)$ over $\mu=\cos\theta$ for each
component. The smallest component minimum was 0.42125, so every
nonnegative mixture of these components also gives a positive angular
factor.

### 4.2 Noiseless detector projection

![Expected image on the centered 1023 × 1023 detector, with the signal region enlarged](noiseless-detector-projection.png)

*Figure 7. Expected detector image for the source in Figure 6. The
wide view shows the complete detector, and the zoom identifies the
bright 4d doublet and faint outer 5p rings. Both views share an asinh
color scale and are scaled to one million incident electrons in the
ideal detector model.*

The ideal detector has 1023 × 1023 unit pixels and a one-based
center at $(512,512)$. The polarization axis is vertical. With
$E=r^2$, the largest source radius is $\sqrt{120000}=346.4$ pixels,
inside the nearest detector edge at 511.5 pixels. The mean image
was computed by independent quadrature along the line of sight and
across each pixel area. It has the expected reflection symmetry about
both detector axes. The summed image differed from the integrated
source by $6.6\times10^{-9}$ in relative yield. Refining the quadrature
changed the image by $9.5\times10^{-5}$ in relative summed absolute
pixel difference.

### 4.3 Reconstruction with the existing basis

![Native-grid spectrum and beta coefficients reconstructed from the noiseless detector image](noiseless-reconstruction-native.png)

*Figure 8. Noiseless inversion at zero regularization. The dots are
native pBASEX samples and dashed lines show the continuous truth.
The bottom panel shows fitted orders 6, 8, and 10, all set to zero
in the source. Triangles mark ratios outside the displayed range.*

We inverted Figure 7 with `gaussian_r512_k256_l10_sigma1p6.h5`, using
quadrant geometry, $\alpha=1$, and `reg=0`. This basis has 256 radial
centers, a Gaussian width of 1.6 pixels, and even Legendre orders up to
10. The 512 evaluation points have radii $r=0,1,\ldots,511$ and native
energy coordinates $E=r^2$. The comparison uses those samples directly.

The $4d_{3/2}$ and $4d_{5/2}$ maxima fell at the same native
samples as the truth maxima, 32,761 and 35,344 px². Their heights were
4.9% and 4.0% below the truth at those samples. The $5s$ and
overlapping $5p$ features were also recovered. In the faint region
above the doublet, the fitted spectrum oscillated around the input.
At 38,025 px² the fitted spectrum dipped to 0.12 versus a true 2.31
in relative units. The small fitted denominator drove $\beta_2$ to
−11.75, compared with a true value of about +0.04. The spurious fitted
higher orders show that the inversion can assign angular structure
even where the input has none.

### 4.4 Isolating the source of the ripples

![Spectrum above the 4d doublet and errors from isolated-line inversions of point-sampled and pixel-integrated images](isolated-4d-ringing.png)

*Figure 9. The upper panel shows the two excesses and intervening
dip in the full reconstruction. The lower panel isolates their
contributions by projecting and inverting each 4d line separately
with the same basis.*

The isolated doublet reproduced almost all of the rise–dip–rise
pattern. Most of the residual came from the stronger $4d_{5/2}$
line. The same pattern persisted with point-sampled detector inputs,
showing that pixel-area integration was unnecessary for the ripples
to appear. At fixed basis and regularization, the spectrum is linear
in the image, so the remaining features' contribution to the residual
was calculated by subtraction.

| Native $E$ (px²) | True spectrum | Full reconstruction | Error from the isolated doublet |
| ---: | ---: | ---: | ---: |
| 37,249 | 2.84 | 5.92 | +3.11 |
| 38,025 | 2.31 | 0.12 | −2.21 |
| 38,809 | 2.24 | 3.78 | +1.56 |

A narrow source line projects to a ring with a steep outer edge.
The $4d_{5/2}$ radial width is about 1.4 pixels, comparable to
the basis Gaussian width of 1.6 pixels. Alternating positive and
negative contributions in the reconstructed tail are consistent with
the fit combining overlapping basis functions to represent a sharp
feature. The test identifies the offending line and the behavior of
the current inversion. It does not measure how much a different
basis width or center spacing would change that behavior.

### 4.5 Regularization with the same basis

![Native 4d peaks, weak-tail ripples, beta₂ and beta₄ at four selected regularization values](noiseless-regularization-native.png)

*Figure 10. Selected results from 15 regularization values applied
to the same basis and noiseless image. The upper-right panel expands
the weak tail. Triangles mark angular ratios outside the display
range.*

We varied `reg` from 0 to 30. Values below 0.1 barely changed the
spectrum ripple. The table reports the root mean square error at
native samples from 36,864 to 40,401 px² and the relative height
errors at the two truth peak samples.

| `reg` | Ripple RMS error | $4d_{3/2}$ height error | $4d_{5/2}$ height error | $\beta_2$ at 38,025 px² |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1.388 | −4.88% | −4.04% | −11.75 |
| 1 | 1.346 | −4.93% | −4.09% | −5.74 |
| 10 | 1.020 | −5.34% | −4.56% | −0.01 |
| 30 | 0.753 | −6.08% | −5.39% | +0.35 |

At `reg=10`, the spectrum ripple error fell by 27% and the worst
$\beta_2$ spike moved close to the truth. Both peak heights fell by
about another half percentage point. Weak-tail $\beta_4$ artifacts
remained. At `reg=30`, the spectrum was smoother, the peak heights
fell further, and $\beta_2$ overshot the truth at the former dip.
The noiseless sweep measures the bias and angular stability of the
tested settings. The choice for a real acquisition also depends on
how they respond to shot noise.

## 5. Conclusions and scope

The pilot supports Poisson propagation under independent Poisson
counting and whole-shot resampling for the simulated independent-shot
cases. It also shows why coverage against a noiseless estimate and
coverage against a physical source answer different questions. The
first measures the uncertainty of repeating the analysis. The second
also depends on reconstruction and detector response. Under serially
correlated brightness, moving blocks improved spectrum coverage and
left substantial undercoverage at the tested acquisition length.

The full-detector verification establishes a noiseless reference for the
existing basis. The isolated-line test showed that pixel-area integration
was unnecessary for the ripples to appear. The regularization sweep
measured the trade-off between suppressing the ripples and preserving
peak heights and angular structure. Repeated noisy acquisitions on the
full detector, energy or angular jitter, and occupancy-dependent loss
remain open.

Basis tuning for a real experiment is deferred. A later comparison can
test Gaussian widths of 1.4 and 1.2 pixels against the existing 1.6-pixel
basis while holding radial centers, angular orders, and regularization
fixed. Shifting isolated lines relative to the basis centers will test
whether any improvement depends on where a line falls between centers.

The simulator, plotting code, synthetic checkpoints, and numerical
outputs are maintained outside the PBASEX-Julia checkout. The report
and final figures are the repository record of the experiment.

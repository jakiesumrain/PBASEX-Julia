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
In 240 paired noisy acquisitions at `reg=0` and `reg=10`, the bright
4d angular intervals covered physical truth in 94–95% of runs across
the peak cores. Spectrum coverage was close to 95% against the noiseless
fit and lower against physical truth. Only about 14% of weak-tail
acquisitions yielded a defined angular interval at a typical native
sample in that region.
The independent-Poisson counts method gave about 95% coverage for the
bright-line angular coefficients on the same acquisitions. Its looser
yield threshold returned more angular intervals in the weak tail,
where the ratio remained difficult to constrain.
For integrated lines in the realistic correlated-shot model, moving
blocks restored most of the lost coverage in 2,763-shot acquisitions.
Shared brightness mainly affected absolute yields. Correlated changes
in doublet composition also affected the ratio of the two line yields.
In the November 13 experimental record, using 64-shot blocks increased
the standard error of the integrated $4d_{5/2}$ yield by a factor of
2.64 relative to independent-shot resampling.
In the realistic model at zero regularization, narrowing the Gaussian
basis from 1.6 to 1.2 pixels reduced noiseless spectrum error above the
$4d$ doublet by 59%. With noisy shots it reduced spectrum RMSE there
by 5% and raised spectrum RMSE at the bright cores by 5%.
For angular distributions integrated over energy windows, the histogram
and checkpoint methods agreed to numerical precision in a matched
acquisition for each source model. In the faint continuum, both returned
absolute angular errors while the bootstrap yield interval crossed zero,
leaving its normalized shape unresolved.

## A ten-shot introduction to the bootstrap

Suppose a dim shot yields two electrons and a bright shot yields six.
We record ten shots in this order:

```text
Dim  Dim  Dim  Bright  Bright  Bright  Bright  Dim  Dim  Dim
```

The measured total is 36 electrons. To estimate how much a fresh ten-shot
total might fluctuate, the ordinary bootstrap picks ten shots one at a
time from the original record. Every pick uses all ten recorded shots,
including any that were picked earlier. Four of the ten recorded shots
are bright, so the number of bright shots in a bootstrap acquisition
follows a binomial distribution with ten picks and bright probability
0.4. If $K$ of the picks are bright, their total yield is $20+4K$.

We can compare this estimate with two known machines. In the independent
machine, each shot is equally likely to be bright or dim. In the
correlated machine, the first shot is equally likely to be bright or dim,
and each following shot has an 80% chance of matching its predecessor.
Both machines have the same mean yield per shot. The correlated machine
produces longer runs of bright or dim shots, so its ten-shot totals vary
more.

The recorded shots give a mean estimate of $36/10=3.6$ electrons per
shot, or 36 electrons per ten-shot acquisition. Both model machines
have a true mean of four electrons per shot, or 40 per acquisition.
This record happened to contain four bright shots, so its measured
total fell below the true mean. The ordinary bootstrap is centered at
36 because each pick draws from that same record. Increasing the
number of bootstrap draws improves our estimate of the spread without
adding information about the machine's mean.

The moving-block bootstrap samples consecutive groups. With length three,
the possible groups are shots 1–3, 2–4, and so on through 8–10. Each
group stays eligible for repeat selection. A bootstrap acquisition draws
three full groups and the first shot of a fourth group, giving ten shots
in total. This preserves the observed order within each group.

| Source of ten-shot totals | Standard deviation (electrons) |
| --- | ---: |
| True independent machine | 6.32 |
| True correlated machine | 11.41 |
| Ordinary bootstrap from the recorded shots | 6.20 |
| Moving-block bootstrap from the same shots, length three | 8.00 |

The bootstrap values in the table are exact for this record and these
resampling rules. The ordinary bootstrap recovers nearly the independent
machine's spread and misses much of the correlated machine's spread.
Blocks of three recover some of that extra variation. With only ten
recorded shots, even the block estimate remains low, and making the
blocks longer need not improve it. More bootstrap draws trace out the
distribution implied by the record. More measured shots give us better
evidence about the machine itself.

For this record, the length-three bootstrap distribution happens to
have a mean of 40. Overlapping blocks give the middle shots more
weight than the shots at the ends. That weighting happens to put the
block distribution at the true mean in this example. The measured
total remains 36, and the bootstrap estimates its sampling uncertainty.
For comparison, the correlated machine's true standard deviation of
11.41 electrons is much larger than the four-electron difference
between the measured total and the true mean.

[Try the interactive ten-shot experiment](ten-shot-bootstrap.html).
Save the HTML file and open it in a browser to run the demonstration.
Switch between the independent and correlated machines, change the block
length, and draw one acquisition or 1,000. The page overlays the simulated
totals with the exact distributions. Block length 1 reproduces the
ordinary bootstrap because each block contains a single shot. The bars
below the plot show the 2.5th to 97.5th percentiles of the two bootstrap
distributions. For this
record the ordinary interval is [24, 48] electrons, and the three-shot
block interval is [24, 56] electrons. Both contain the true mean of 40.
This is one inclusion check. Coverage is the fraction of such checks
that succeed across independently recorded acquisitions.

The page also generates fresh ten-shot records and checks both intervals
for each one. The exact coverage can be computed by weighting all 1,024
possible records by their probabilities. For the independent machine,
coverage is 97.9% for ordinary resampling and 87.5% for three-shot blocks.
For the correlated machine, it is 73.2% and 60.9%, respectively. The
three-shot interval was wider for the example record above, yet its
coverage was lower across fresh records. With just ten shots, the block
bootstrap has few observed sequences to use. The effect of block length
depends on the acquisition length and the correlation structure.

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

![Input spectra and beta₂ for each of the four modeled components and their sum](figures/model-experiment-source.png)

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

### 2.4 Mathematical checks on uncertainty propagation

With the basis, center, detector geometry, calibration, energy samples,
and regularization fixed, the isotropic and angular components are
linear in the input image. Let $\mathbf n$ be the vector of raw detector
pixel counts and let $A$ represent folding, the regularized inversion,
and evaluation at a native energy or integration over a window. The
fitted components are $\mathbf z=A\mathbf n$, with $z_0$ the isotropic
component and $\beta_\ell=z_\ell/z_0$. Writing $A$ on the raw pixels
keeps the covariance induced when a detector pixel contributes more than
once to the folded image.

**Independent Poisson counts.** For independently sampled pixels with
means $\mu_i$, $\operatorname{Cov}(\mathbf n)=\operatorname{diag}(\boldsymbol\mu)$.
It follows exactly that

$$
\operatorname{Cov}(\mathbf z)
=A\,\operatorname{diag}(\boldsymbol\mu)\,A^\mathsf T.
$$

Since $\mathbb E[n_i]=\mu_i$, replacing each $\mu_i$ by $n_i$ gives an
unbiased estimator of this linear covariance. Taking its diagonal square
roots gives the reported standard errors of the linear estimates.
For a ratio, let $a_0$ and $a_\ell$ denote the corresponding rows of $A$.
The gradient with respect to raw counts is
$(a_\ell-\beta_\ell a_0)/z_0$. The plug-in delta-method variance is therefore

$$
\widehat{\operatorname{Var}}(\widehat\beta_\ell)
\simeq \frac{\sum_i n_i(a_{\ell i}-\widehat\beta_\ell a_{0i})^2}
             {\widehat z_0^2}.
$$

The cross term retains the covariance between numerator and denominator.
The exact covariance identity applies to the linear quantities. The ratio
variance is a first-order approximation that needs the denominator well
separated from zero. The Poisson calculation also assumes that the raw
pixels are independent. Fluctuating shot intensity can violate that
assumption because it changes many pixels together.

**Whole-shot resampling.** Let $\mathbf n_s$ be the detector histogram of
shot $s$ and $\mathbf t_s=A\mathbf n_s$ its fitted component vector.
For any draw with shot multiplicities $m_s$,

$$
A\left(\sum_s m_s\mathbf n_s\right)=\sum_s m_s\mathbf t_s.
$$

This identity proves that the component vector obtained by summing
precomputed contributions is the same as the one from a new inversion of
the resampled image, up to floating-point rounding. It also applies when
each shot is first projected into the existing basis coordinates. Forming
each $\beta_\ell$ after summing the draw retains the joint fluctuations of
the angular numerator and isotropic denominator. Reusing the same $m_s$
across all energies preserves the covariance needed for contrasts.

For $N$ independently resampled shots drawn uniformly from the observed
roster, the exact covariance of the bootstrap total conditional on that
roster is

$$
\operatorname{Cov}_*\!\left(\sum_s m_s\mathbf t_s\right)
=\sum_{s=1}^N(\mathbf t_s-\bar{\mathbf t})(\mathbf t_s-\bar{\mathbf t})^\mathsf T.
$$

This follows by multiplying the empirical covariance of one draw by $N$.
It gives an analytic check on
the bootstrap normalization. The finite-draw standard errors and
percentiles approximate properties of that conditional distribution.
Nominal percentile coverage is an approximation for repeated
acquisitions. Ordinary shot resampling assumes exchangeable independent
shots, and the usual independent and identically distributed bootstrap
argument for ratios uses finite second moments and a population
denominator away from zero. Moving blocks can represent short-range
dependence under stationarity, with accuracy that depends on the block
length and number of shots. [Ordinary bootstrap](https://doi.org/10.1214/aos/1176344552) ·
[Moving-block bootstrap](https://doi.org/10.1214/aos/1176347265)

The regression tests compare resampled contributions with explicit image
refits and check Poisson propagation against simulated histograms. The
coverage experiments below check a separate property, how often the
reported intervals contain their target under the specified data
generator. The intervals are pointwise in energy. The calculation holds
analysis settings fixed, so uncertainty in the detector response,
geometry, calibration, and basis choice requires separate evidence.
[Full derivation](uncertainty-derivation.md) ·
[Counting tests](../test/counting_errors.jl) ·
[Shot tests](../test/shot_uncertainties.jl)

## 3. Results

### 3.1 Spectrum and angular recovery

![Relative positions of the physical truth, mean-image fit, and recovered spectrum and beta across repeated acquisitions](figures/model-experiment-recovery.png)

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

![Pointwise coverage against physical truth and the mean-image fit for Poisson, fluctuating, and correlated acquisitions](figures/model-experiment-coverage.png)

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

![Coverage and standard error calibration as a function of moving-block length](figures/model-experiment-block-coverage.png)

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

![Paired differences in spectrum and beta when applying the simulated detector loss](figures/model-experiment-detector-loss.png)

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

![Synthetic spectrum with the identified photoelectron lines, nine Auger features, and the input beta₂ and beta₄](figures/realistic-vmi-ground-truth.png)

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

![Expected image on the centered 1023 × 1023 detector, with the signal region enlarged](figures/noiseless-detector-projection.png)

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

![Native-grid spectrum and beta coefficients reconstructed from the noiseless detector image](figures/noiseless-reconstruction-native.png)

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

![Spectrum above the 4d doublet and errors from isolated-line inversions of point-sampled and pixel-integrated images](figures/isolated-4d-ringing.png)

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

![Native 4d peaks, weak-tail ripples, beta₂ and beta₄ at four selected regularization values](figures/noiseless-regularization-native.png)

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

### 4.6 Noisy shots and one acquisition's error bars

We simulated 240 independent acquisitions of 160 Poisson shots with
450 expected detected electrons per shot. For each detected hit we
sampled a pixel from the normalized projected image in Figure 7.
This gives the same detector-pixel distribution as sampling a 3D
electron from this ideal source and projecting and binning it. The
mean acquisition contained 71,990 detected events. We used the same
events and the same 600 whole-shot bootstrap draws for both `reg=0`
and `reg=10`. The plotted range contains 346 positive-radius native
samples, from 1 to 346 pixels. Both fits used the existing basis
through order 10. The coverage analysis reports the spectrum,
$\beta_2$, and $\beta_4$.

The public shot API returns integrated windows. For the native-grid
experiment we evaluated the same inverse response at each native
sample and applied the same whole-shot resampling and percentile
summary. The native component calculation reproduced the earlier
noiseless inversion to $1.9\times10^{-12}$ in maximum absolute
component difference. As an independent code check, we compared the
paired draws for one acquisition with public `pbasex_shots()` results
in three windows bounded by consecutive native samples. Integrating
the two native component values before taking the ratio reproduced the
window yields within $2.8\times10^{-12}$ and the finite $\beta_2$
and $\beta_4$ draws within $1.7\times10^{-10}$ in maximum absolute
difference across both settings. The undefined-draw masks agreed.

![One synthetic acquisition's fitted spectrum and beta values with their pointwise 95% bootstrap intervals and known truth](figures/realistic-single-acquisition-bootstrap.png)

*Figure 11. First acquisition in seed order, containing 72,046 hits.
The dashed curve is the physical truth. The colored lines are the two
fits. Shaded bands and vertical bars give the 2.5th–97.5th bootstrap
percentiles. Bottom ticks mark native samples where $\beta$ intervals
are undefined. Open circles in the zoom show finite fitted ratios
without an interval.*

At the bright $4d_{5/2}$ sample, 35,344 px², all three reported
intervals contain the physical truth for both settings. For example,
$\beta_2$ from `reg=10` was 0.710 with a 95% interval of [0.560, 0.855],
against a true value of 0.682. At 38,025 px², both spectrum intervals
span zero. Neither fit reports a $\beta$ interval there because the
yield does not have a positive lower confidence limit. The figure
shows what one acquisition would report. The repeated experiment
measures how often that report covers a reference.

### 4.7 Recovery and coverage over repeated acquisitions

![The median and central 68% of native spectrum and beta estimates across paired simulated acquisitions](figures/realistic-noisy-native-recovery.png)

*Figure 12. Run-to-run recovery. Solid curves are the medians across
the simulated acquisitions and shading spans their 16th–84th
percentiles. For $\beta$, the calculation uses acquisitions with
positive pooled fits. These bands describe the spread of fitted
values across runs. Figure 11 shows the uncertainty reported from a
single run.*

Regularization reduced the RMS error of the median reconstructed
spectrum above the doublet by 23%, from 0.0830 to 0.0640 hits per px²
over ten native samples from 36,864 to 40,401 px². At the ten bright
$4d$ core samples, the same spectrum error increased from 0.283
to 0.328 hits per px². For this comparison the bright core is the
set of samples within 31,600–36,700 px² for which the input
spectrum exceeds 40 in the relative units of Figure 6.

![Pointwise coverage against physical truth and the noiseless fit for reg zero and reg ten](figures/realistic-noisy-native-coverage.png)

*Figure 13. The left column uses physical truth as the target, and
the right column uses the noiseless fit at the corresponding
regularization. Dotted curves show the fraction of acquisitions
with a defined $\beta$ interval. Undefined intervals count as
misses in the coverage curves. The gray band identifies the weak
ripple region above the doublet.*

| Metric | `reg=0` | `reg=10` |
| --- | ---: | ---: |
| Bright-core spectrum coverage of the noiseless fit | 95.1% | 94.9% |
| Bright-core spectrum coverage of physical truth | 90.3% | 89.2% |
| Bright-core $\beta_2$ coverage of physical truth | 94.4% | 94.3% |
| Bright-core $\beta_4$ coverage of physical truth | 94.7% | 94.6% |
| Weak-tail spectrum coverage of physical truth | 93.9% | 94.6% |
| Weak-tail $\beta$ interval availability | 13.8% | 13.5% |

These percentages average pointwise fractions across samples in the
specified region. The 240 acquisitions are independent. Native samples
within each acquisition are correlated, so they cannot be counted as
independent trials when assigning error bars to a coverage estimate.

The bright-core $\beta$ intervals were defined in all acquisitions.
Their coverage of about 94–95% supports using the reported errors for
bright-line anisotropy at this shot count and intensity. The spectrum
intervals were calibrated against the noiseless reconstruction at both
settings. Their lower coverage of the physical source is consistent
with the peak-height bias measured in the noiseless test.

In the weak tail, coverage of physical $\beta_2$ among acquisitions
with a defined interval was 93.1% at `reg=0` and 91.4% at `reg=10`.
The corresponding fractions over all acquisitions were only 12.8%
and 12.4%. At 38,025 px², just 4 of 240 acquisitions returned a defined
$\beta$ interval at `reg=0`, and 6 did so at `reg=10`. Regularization
improved the weak-tail spectrum under these conditions. It did little
to make a native-sample $\beta$ interval available there.

### 4.8 Why spectrum and angular error bars behave differently

The spectrum is the fitted isotropic density $z_0$, a linear function of
the detector counts at fixed analysis settings. Its bootstrap interval
can span zero and still quantify the sampling uncertainty in the fitted
signal. In that case the interval shows which signal levels are
compatible with the data and that a positive signal has not been
resolved at that sample. For example, at 38,025 px² in Figure 11,
`reg=10` gave a spectrum of 0.061 hits per px² with a 95% interval of
[−0.428, 0.487]. The true spectrum was 0.145 hits per px². Averaged
across the ten weak-tail samples, spectrum coverage of physical truth
was 93.9% at `reg=0` and 94.6% at `reg=10`.

The angular coefficient $\beta_\ell=z_\ell/z_0$ divides by that same
fitted density. When plausible values of $z_0$ approach zero, small
fluctuations in either fitted component can produce large changes in
the ratio. The current shot-bootstrap rule requires a positive pooled
isotropic component, a positive lower endpoint for its interval, and
at least two positive-yield draws before reporting a $\beta_\ell$
interval. Both fits at 38,025 px² had spectrum intervals spanning
zero, so neither gave a reportable $\beta$ interval in that acquisition.
[Shot uncertainty documentation](shot-uncertainties.md)

At the bright 4d peaks, the yield was well separated from zero and
every acquisition gave defined angular intervals. Those intervals
covered physical $\beta_2$ and $\beta_4$ in about 94–95% of runs.
The relevant condition is a well-resolved positive yield. In this
experiment it was met most readily near strong spectral peaks.

### 4.9 Independent-Poisson verification of the counts method

The shot-bootstrap experiment was repeated with the Poisson propagation
used by `pbasex_counts()`. Each input was the integer histogram of the
same detected events used for the shot analysis, with the same center,
basis, native samples, and regularization. Because the incident count
per shot was Poisson with a fixed mean and hits were independently
assigned to pixels, the pooled pixel counts satisfy the independent
Poisson assumption. The pooled spectrum and angular components are
the same fit used by the bootstrap. The two methods estimate their
sampling uncertainties differently.

For the 240-run study, we evaluated the raw-pixel covariance from
Section 2.4 in batches, applying the same folding multiplicities and
angular-ratio derivative as the package. We checked the batched
results against the public native-grid `pbasex_counts()` call for
the first acquisition at both regularization settings. The check
covers the 346 in-band samples, the spectrum, $\beta_2$, $\beta_4$,
their standard errors, and matching undefined-error masks. The maximum
absolute differences in standard errors were $2.2\times10^{-14}$ for
the spectrum and $1.7\times10^{-13}$ for the two angular orders.

![Spectrum and beta estimates from pbasex_counts for the first acquisition with Poisson error bars and physical truth](figures/realistic-counts-single-acquisition.png)

*Figure 14. The first acquisition is the same one shown in Figure 11.
Dashed lines mark the physical truth. An approximate 95% interval was
formed as the fit plus or minus 1.96 times the reported standard error.
The package returns the standard error itself. Bottom ticks mark
undefined angular intervals.*

![Coverage of approximate 95% Poisson intervals against the physical source and the noiseless reconstruction](figures/realistic-counts-native-coverage.png)

*Figure 15. Native-grid coverage of the approximate Poisson intervals.
The two columns use the physical source and the corresponding noiseless
fit as references. Dotted lines show $\beta$ interval availability.
Coverage uses all 240 acquisitions, counting undefined intervals as misses.*

| Metric | `reg=0` | `reg=10` |
| --- | ---: | ---: |
| Bright-core spectrum coverage of the noiseless fit | 95.5% | 95.6% |
| Bright-core spectrum coverage of physical truth | 91.1% | 89.6% |
| Bright-core $\beta_2$ coverage of physical truth | 95.0% | 95.0% |
| Bright-core $\beta_4$ coverage of physical truth | 95.5% | 95.1% |
| Weak-tail spectrum coverage of physical truth | 94.7% | 95.2% |
| Weak-tail $\beta$ interval availability | 41.4% | 42.7% |
| Weak-tail $\beta_2$ coverage of physical truth, all acquisitions | 40.7% | 42.0% |

The bright-core angular intervals were defined in all acquisitions.
Across those samples, the median ratio of the root mean square reported
standard error to the empirical standard deviation was 1.00–1.01 for
$\beta_2$ and $\beta_4$. It was 1.03 for the spectrum at both settings.
This supports the Poisson standard errors for bright-line measurements
under the tested independent-count model. The lower spectrum coverage
against physical truth reflects the peak-height bias in the inversion.

In the weak tail, `pbasex_counts()` produced more angular error bars
than the shot bootstrap, which reported them in 13.8% and 13.5% of
acquisitions for the two settings. The counts rule reports an angular
standard error when the fitted density exceeds **one** spectrum standard
error. The shot rule requires a positive lower endpoint of the
**95%** bootstrap spectrum interval. The weaker counts threshold can
admit cases whose approximate 95% spectrum interval spans zero.
As a diagnostic, requiring a positive lower endpoint of the approximate
95% Poisson spectrum interval reduced counts interval availability to
13.3% and 12.4%. This is close to the shot-bootstrap availability and
shows how strongly the comparison depends on the yield threshold.
At a weak-tail native sample, an angular interval that contained the
truth was obtained in fewer than half of acquisitions on average.
Under real shot-to-shot fluctuations that correlate pixels, the
independent-Poisson model needs a separate check, as illustrated by
the small-grid results in Section 3.2.

### 4.10 Correlated shots and line-integrated observables

The realistic single-point study was extended to line-window yields,
$\beta_2$, $\beta_4$, and the ratio of the two $4d$ window yields. We
used the same centered detector and basis at `reg=0` and `reg=10`.
Each condition comprised 120 independent acquisitions of either 160
or 2,763 shots, with 450 expected hits per shot averaged over the
source model. Each acquisition was analyzed with 500 paired bootstrap
draws at each tested block length. We used lengths 1, 12, and 32 for
the short runs and additionally tested 64 and 128 for the long runs.

The windows were fixed before simulating shots. They measure the full
signal within each interval, including any continuum or overlapping
line contribution.

| Feature | Window (detector px²) |
| --- | ---: |
| $4d_{3/2}$ | 31,200–34,050 |
| $4d_{5/2}$ | 34,050–37,200 |
| $5s$ | 92,700–99,500 |
| $5p$ pair | 105,000–116,000 |

The independent control used constant Poisson rates. In the correlated
brightness case, a shared factor $\exp(0.75Z_s-0.75^2/2)$ scaled the
rates of all components. In the correlated composition case, factors
$\exp(\pm0.55Z_s-0.55^2/2)$ scaled the two $4d$ lines in opposite
directions, with the other components' rates fixed. In both cases,
$Z_s$ was a stationary standard-normal AR(1) process with lag-one
correlation 0.75. The angular profile of each source component was
fixed. The average source was the same across the three models.

Each hit was sampled from the independently projected image of its
component. Window angular components were integrated before forming
$\beta$. The $4d$ yield ratio divided the first window's yield by
the second's within each bootstrap draw. For a 160-shot checkpoint
at block length 12, the batched calculation reproduced all 2,000
public `pbasex_shots()` window draws at each setting for the integrated
yield, $\beta_2$, and $\beta_4$. The largest absolute yield difference
was $2.9\times10^{-11}$.

An independent check on the yield standard errors used the known conditional Poisson variance
and the covariance of the lognormal multipliers. At lag $h$, the
multiplier covariance for factors with slopes $\sigma_i$ and
$\sigma_j$ is $\exp(\sigma_i\sigma_j 0.75^h)-1$. We summed its
contribution with weights $N$ at lag zero and $2(N-h)$ at positive
lags for an $N$-shot acquisition.

![Coverage versus moving-block length for line yields, angular coefficients, and the 4d yield ratio](figures/realistic-correlated-line-coverage.png)

*Figure 16. Coverage of the mean-image fit for selected line
observables. Columns compare short and long acquisitions. Rows
compare independent shots, correlated brightness, and correlated
composition. Solid lines use `reg=10` and dotted lines use `reg=0`.*

The independent control gave 95–98% coverage for the four
observables shown with single-shot resampling at `reg=10`. With
correlated brightness, that resampling gave 61% coverage for the
$4d_{5/2}$ yield at either acquisition length. With 160 shots, moving
blocks raised it to 83% at length 12. With 2,763 shots, blocks of
32–128 gave 92–93% coverage. For the long acquisitions, the
reported yield standard error went from 42% to 97% of the analytic
standard deviation when the block length increased from one to 64.
The shared brightness factor largely canceled in the $4d$ yield
ratio, whose single-shot bootstrap coverage was 96% in the long
brightness case.

With correlated composition, the $4d$ yield ratio was sensitive to
resampling. For the 160-shot acquisitions, coverage of the mean-image
ratio rose from 58% with single-shot resampling to 87% with 12-shot
blocks. With 2,763 shots, it rose from 61% to 93% with 32- or 64-shot
blocks. The reported ratio standard error at length 64 was 100%
of the empirical run-to-run spread. The two line windows had
negatively correlated yields in this case. Applying a ratio error
formula that ignores covariance would give a standard deviation
of 0.0265 instead of the observed 0.0355. With shared brightness,
where the yields were positively correlated, the same approximation
would give 0.0381 instead of 0.00774. These cases show why the ratio
needs paired draws across both windows.

![Coverage against physical and noiseless targets for each integrated feature, with a comparison of analytic and bootstrap yield uncertainties](figures/realistic-correlated-line-truth.png)

*Figure 17. Upper panels show coverage percentages for all measured
observables in the long acquisitions at `reg=10`. Lower panels
compare the RMS reported yield standard errors with their analytic
values under the two correlation models.*

All line-integrated angular intervals were defined in the tested
acquisitions. At `reg=10`, the largest noiseless yield bias among
the four windows was 0.24%, and every integrated $\beta_2$ and
$\beta_4$ was within 0.0011 of physical truth. The measured $4d$
yield ratio of the noiseless image was 0.66944 against a physical
value of 0.66873. These small biases show the benefit of
integrating over the prescribed windows for this source. In the
long correlated acquisitions at block length 64, physical coverage
of the $4d_{5/2}$ $\beta_2$ and $\beta_4$ intervals was 93–96%
across the two models. This test changed the relative brightness
of two resolved lines. Correlated changes in their intrinsic
angular profiles remain a separate case.

The two regularization settings gave similar coverage for the
integrated observables. Differences of a few percentage points
should be read in light of the 120 simulated acquisitions per
condition. The block lengths that performed well here refer to
the specified stationary process and acquisition length.

### 4.11 Choosing a block length for the November 13 acquisition

For the November 13, 2026 acquisition, we used the 2,763 recorded shots
in acquisition order. We applied the existing 512-radius Gaussian basis
with `reg=0`, the one-based center $(477,474)$ before a 90° counterclockwise
rotation, and the four fixed windows in Section 4.10. For each shot we
calculated its signed contribution to each fitted window yield. For
$4d_{5/2}$ this integrates the fitted spectrum from 34,050 to 37,200
detector px². These are the per-shot values returned by
[`pbasex_shot_yields`](shot-uncertainties.md#per-shot-fitted-yields-in-acquisition-order).

First we asked whether a bright shot tended to be followed by other
bright shots. For the $4d_{5/2}$ yield, the autocorrelation was **0.183
at a separation of one shot** and **0.081 at 24 shots**. This matters for
a run total because positive covariances between shots add to its variance.
A pair 24 shots apart spans 25 positions. A 24-shot block is too short
to include both shots, while a 64-shot block contains 40 such pairs.

![Shot autocorrelations and the effect of block length on standard errors for the November 13 line yields, angular coefficients, and doublet yield ratio](figures/real-20261113-block-diagnostic.png)

*Figure 18. Upper panels show autocorrelation versus shot separation. The
gray bands give approximate pointwise 95% bounds for independent shots.
For a ratio $R$, the upper right uses each shot’s numerator contribution
minus $R$ times its denominator contribution, with $R$ evaluated on the
pooled data. Lower panels show the bootstrap standard error divided by
its value for independent-shot resampling. Each draw uses the same shots
for both parts of each ratio.*

We then varied the block length from 1 to 128 and measured the standard
error (SE) of the pooled yield using 5,000 moving-block draws per
length with seed 42. Each draw contained 2,763 shots. The fitted
$4d_{5/2}$ yield stayed at 228,509 throughout.

| Block length (shots) | 1 | 24 | 32 | 48 | **64** | 96 | 128 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SE of the integrated $4d_{5/2}$ yield | 2,178 | 4,596 | 4,955 | 5,516 | **5,759** | 5,908 | 5,660 |

**We chose 64 shots for this acquisition** because the yield SE had
reached a region of modest sensitivity to block length. Across 48–128
shots, all four estimates were within 4.3% of the 64-shot value.
At 64, a resampled acquisition still draws 43 full blocks and part of
a 44th. The paired $4d_{3/2}/4d_{5/2}$ yield ratio was less sensitive.
Its SE rose from 0.00944 at length 1 to 0.01011 at length 64, about 7%.
Fluctuations shared by the two lines can partly cancel in their ratio.
We therefore report 64 as the working length and 48–128 as its sensitivity
range. The sweep measures sensitivity to block length within this
record. Interpreting the 64-shot result as repeat-acquisition uncertainty
assumes that the shot-yield distribution and its dependence structure
are sufficiently stable over the run and representative of a repeat
under the same conditions. The mean fitted $4d_{5/2}$ yield ranged
from 79.4 to 87.3 per shot across four consecutive quarters of the
record. That spread could reflect correlated fluctuations or changes in
the acquisition conditions. Measuring interval coverage for the real
experiment would require repeated acquisitions with a known reference
value.

### 4.12 Effect of Gaussian basis width on the 4d doublet

We compared Gaussian widths of 1.6, 1.4, and 1.2 detector pixels with
the same 512 radial samples, 256 basis centers spaced 2 pixels apart,
and even Legendre orders from 0 through 10. All fits used `reg=0`.
We varied the basis width in three tests on the native grid.

**Noiseless full spectrum.** We fit the same pixel-integrated image
from Section 4.2. Above the doublet, between 36,864 and 40,401 px²,
the spectrum root-mean-square error (RMSE) fell from 1.388 to 1.000
to 0.569 in relative units. Near 38,025 px² the original basis drove
the fitted spectrum close to zero, amplifying errors in the angular
coefficients because the spectrum is the denominator of each ratio.
With the 1.2-pixel basis, the dip and the angular excursions were
smaller. The two fitted peak heights remained about 4–5% below the
truth evaluated at their native samples at all three widths.

![Noiseless native-grid spectrum and angular coefficients for three Gaussian basis widths, with the input truth](figures/basis-width-native-overview.png)

*Figure 19. Spectrum, $\beta_2$, and $\beta_4$ across the source
range. The dashed curve is the prescribed input and the markers are
native samples of each fit. The angular panels show samples with
positive fitted spectrum. Triangles mark values beyond the display range.*

![Zoom of the 4d doublet, the weak spectrum above it, and the corresponding angular coefficients](figures/basis-width-4d-zoom.png)

*Figure 20. The upper panels separate the bright peaks from the
neighboring weak spectrum so that both are visible. The gray region
in the angular panels marks the ripple region.*

Within the noiseless bright cores, defined by a true spectrum above 20
relative units from 31,600 to 36,700 px², the narrower basis increased
the angular error. From 1.6 to 1.2 pixels, the $\beta_2$ RMSE rose from
0.0023 to 0.0076, and the $\beta_4$ RMSE rose from 0.0055 to 0.0107.

**Isolated line shifted across basis centers.** We forward-projected
the isolated $4d_{5/2}$ line at nine equally spaced radii from 186.5 to
188.5 pixels, including both basis centers and the midpoint. We held
its true energy width, height, and angular coefficients fixed. For
each position we measured spectrum RMSE on both sides, from 3.5 to 8
source Gaussian widths in energy. The mean RMSE across positions was
1.42, 1.28, and 1.18 for the 1.6-, 1.4-, and 1.2-pixel bases,
respectively. The worst-position RMSE fell from 2.50 to 1.96 between
1.6 and 1.2 pixels. The 1.2-pixel basis gave the smallest ripple error
at the midpoint, while the 1.4-pixel basis did best directly on either
center. At the line's original position, the 1.2-pixel basis reduced
the upper-side ripple error from 1.35 to 0.37 and increased the
lower-side error from 0.87 to 1.20. The extent and side of the
improvement therefore depend on the line's position.

**Paired noisy acquisitions.** We reused the 240 Poisson acquisitions
and 600 whole-shot bootstrap draws per acquisition from Sections
4.6–4.7. Each acquisition had 160 shots with 450 expected hits per
shot. The noisy core summary uses the ten native points from
31,600 to 36,700 px² with a true spectrum above 40 in the source
model's relative units before scaling to the acquisition yield.
RMSE here compares individual acquisitions with physical truth.
Coverage and availability are averaged over the native points in each
region, with undefined intervals counted as misses for coverage.

| Native-grid result | 1.6 px | 1.4 px | 1.2 px |
| --- | ---: | ---: | ---: |
| Noisy spectrum RMSE above the doublet (hits per px²) | 0.259 | 0.251 | 0.245 |
| Noisy spectrum RMSE at the bright cores (hits per px²) | 0.573 | 0.575 | 0.602 |
| Spectrum coverage of physical truth above the doublet | 93.9% | 94.6% | 95.3% |
| Spectrum coverage of physical truth at the bright cores | 90.3% | 90.5% | 89.4% |
| $\beta$ interval availability above the doublet | 13.8% | 13.8% | 13.5% |

![Spectrum ripple bias, empirical scatter, and bootstrap standard errors for three basis widths](figures/basis-widths-noisy-ripples.png)

*Figure 21. The left panel shows errors relative to the physical
source in the ripple region. Circles are noiseless fit errors and
crosses are errors of the mean over 240 noisy acquisitions. In the
right panel, solid curves show the empirical standard deviation
across acquisitions and dotted curves show the mean bootstrap
standard error.*

Above the doublet, the mean shot-to-shot spectrum standard deviation
was 0.242–0.244 hits per px² for all widths. Reducing the systematic
ripple therefore made only a modest difference to the spectrum error
of an individual acquisition. At the bright cores, the 1.2-pixel
basis increased the noiseless spectrum error across the core samples
and raised the noisy RMSE by about 5% relative to 1.6 pixels.

Relative to 1.6 pixels, the estimated change in physical-truth
spectrum coverage at 1.2 pixels was +1.4 percentage points above the
doublet and −0.9 points at the bright cores. The respective approximate
95% Monte Carlo margins were ±0.7 and ±1.0 percentage points. We
formed the margins from the paired coverage differences, averaging
the coverage indicators over native points within each acquisition
before estimating variability across the 240 independent acquisitions.
The bright-core coverage change is within Monte Carlo uncertainty.
The increase in bright-core RMSE gives clearer evidence of a recovery
cost. The nominal 95% spectrum intervals covered their respective
noiseless fits in about 95–96% of acquisitions in both regions. The
lower physical-truth coverage at the bright cores reflects the
systematic discrepancy between the fits and the source.

Bright-core $\beta_2$ and $\beta_4$ coverage against physical truth
remained about 94–95% for all three widths. Above the doublet, all
three bases produced a $\beta$ interval containing physical truth
in about 13% of acquisitions at a typical native sample. The spectrum
in that region was often too close to zero to constrain the angular
ratios at the tested count level.

### 4.13 Angular density integrated over an energy window

This check uses two source models from the report. The **four-component
pilot** from Section 2 uses the half-plane variant on the 49 × 49 detector.
Its odd-order component can produce different densities in the forward and
backward directions. The **realistic synthetic VMI spectrum** from
Section 4.1 uses an even-order fit on the 1023 × 1023 detector. Its strong
$4d$ lines, weak $5s$ and $5p$ features, and faint continuum provide windows
with different yield and angular shape.

For each window $w=[E_a,E_b]$, integrate the prescribed source of every
component, including the continuum, before comparing it with the fit:

$$
B^{\rm true}_{w\ell}
=n_{\rm shots}\sum_k\int_{E_a}^{E_b}S_k(E)\beta_{\ell k}(E)\,dE,
\qquad \beta_{0k}=1,
$$

$$
D^{\rm true}_w(\theta)=\frac{1}{4\pi}
\sum_\ell B^{\rm true}_{w\ell}P_\ell(\cos\theta),\qquad
S^{\rm true}_w(\theta)=\frac{D^{\rm true}_w(\theta)}{B^{\rm true}_{w0}} .
$$

$D_w$ is the fitted density in electrons per steradian. $S_w$ has unit
integral over solid angle. For the absolute density, a shift in the fitted
yield can move the entire curve. The normalized curve helps identify changes
in shape. Angles are measured from the positive detector symmetry axis,
with $0^\circ$ pointing up in these simulations.

#### Matched histogram and checkpoint

Generate an independent-Poisson acquisition with 160 shots for each
source. Sample energies from numerical cumulative distributions on 32,769
points per source component. Draw $\mu=\cos\theta$ by rejection from the
prescribed angular density and draw $\phi$ uniformly. Discard the
line-of-sight coordinate and bin the same events into a histogram and a
checkpoint with unit detector pixels. Normalize to 34 expected electrons
per shot for the pilot and 450 for the realistic source. The independent
reference curves above use quadrature on the continuous source functions.

Use Xoshiro seeds 400241 for the pilot and 920241 for the realistic source
and add 5,000,000 for the corresponding bootstrap seeds. The pilot uses the
basis and regularization from Section 2.3 with orders 0, 1, 2 and 4.
The realistic run uses the 1.6-pixel Gaussian basis settings from
Section 4.3, with radial centers 0.5, 2.5, …, 510.5 pixels, orders 0
through 10 in steps of two, and zero regularization.
Evaluate both fits on `angles=0:2:180` with `normalize_angular=true`.
Use 1,000 whole-shot bootstrap draws and pointwise 95% percentile intervals.
Use the two pilot windows 100–156.25 and 272.25–342.25 px². For the realistic
source use the four line windows in Section 4.10 and a faint window
at 37,700–39,000 px².

#### Angular curves from one acquisition per model

![Fitted and true angular densities with Poisson errors and shot-bootstrap intervals for the pilot half-plane, the realistic 4d line, a faint continuum window, and the realistic 5s line](figures/model-experiment-angular-windows.png)

*Figure 22. Absolute densities above and unit-integral densities below.
The dashed curves show physical source truth. The solid curves overlap
for the two estimators wherever both are defined. Bars show one Poisson
standard error and shading shows the pointwise 95% shot interval. The
faint window's lower panel shows only the counts fit and its errors because
the shot estimator's yield interval crossed zero. Vertical scales differ
between panels.*

The simulated pilot and realistic acquisitions produced 5,452 and 72,303
recorded electrons, respectively. Across the seven windows and 91 angles,
the two fits differed by at most $3.7\times10^{-12}$ electrons per steradian
in absolute density and $1.1\times10^{-15}$ per steradian where both normalized
curves were defined. Six-point quadrature over solid angle recovered the
fitted yield in all seven windows and gave unit integral for each resolved
shot-normalized curve. For these independent-Poisson
acquisitions, the shot-to-Poisson standard-error ratio for the absolute curves
ranged from 0.90 to 1.18 across all windows and angles. This is a comparison
of two uncertainty estimates from the same events.

In the pilot, the source contrasts $D_w(0^\circ)-D_w(180^\circ)$ were
$-32.4$ and $+6.2$ electrons per steradian in the two windows. The fitted
contrasts were $-43.5$ and $+23.0$. The fit recovered the sign change,
with a larger magnitude in each window of this acquisition. The realistic
fit retained the source's reflection symmetry and reproduced the broad
angular minimum near $90^\circ$ in the $4d_{5/2}$ and $5s$ windows.
The weak $5s$ curve had larger relative uncertainty and more structure
than the physical curve in this acquisition.

In the faint continuum window, the fitted yield was 184 electrons with
a Poisson standard error of 175 electrons. The shot yield interval was
approximately $[-204,562]$ electrons. Both methods returned similar
absolute angular uncertainties, including at angles where the fitted
density dipped below zero. The counts method's one-standard-error
yield check permitted a normalized curve with large errors. The
shot method's lower confidence limit suppressed the normalized curve
and its interval. A barely positive integrated yield can therefore
leave the normalized shape poorly constrained.

#### Checks for repeated acquisitions

1. Compare the central curves from the histogram and checkpoint built from
   the same events. Their absolute densities should agree to numerical
   precision with matching fit settings. Integrate with respect to
   $d\Omega=2\pi\,d\mu$ over $-1\leq\mu\leq1$ to recover the fitted window
   yield. Six-point Gauss–Legendre quadrature in $\mu$ is exact for the
   fitted angular polynomials through order 10.
2. In the pilot, compare the sign and magnitude of
   $D_w(0^\circ)-D_w(180^\circ)$ with the input value. With order one as
   the only odd term, this difference is $B_{w1}/(2\pi)$.
   The realistic source and its even-order fit should give
   $D_w(\theta)=D_w(180^\circ-\theta)$.
3. Across independent repeated acquisitions, compare the reported standard
   errors to the empirical scatter at each angle. To check pointwise
   coverage, use the noiseless fitted angular curve from the independently
   projected mean detector image as the sampling reference. Use the
   continuous physical curve separately to measure the combined effect of
   reconstruction bias and sampling uncertainty. For normalized curves,
   report both the fraction of acquisitions with a defined interval and the
   coverage among those acquisitions. Angles on one curve share the same
   Legendre coefficients, so coverage uncertainty comes from independent
   acquisitions. In brightness- or composition-correlated acquisitions,
   compare independent-shot and moving-block intervals on the same runs.
   Figure 22 shows single-acquisition checks. Estimating coverage with this
   protocol would require an ensemble of independent acquisitions.

### 4.14 Effect of limiting the angular fit to order four

The realistic source has only orders 0, 2, and 4, while the fit in
Section 4.13 also includes orders 6, 8, and 10. We refit the $4d_{5/2}$
and $5s$ windows using only orders 0, 2, and 4. The comparison uses the same
72,303 events from 160 shots, the same two energy windows, 512 radial
samples, 256 Gaussian centers, a Gaussian width parameter of 1.6 pixels,
and zero regularization. We selected the forward-matrix columns for orders
0, 2, and 4 and factorized the resulting matrix for a new least-squares
fit. Both fits used the same 1,000 bootstrap draws.

![Angular densities from order-4 and order-10 fits for the 4d5/2 and 5s windows, compared with source truth and pointwise bootstrap intervals](figures/realistic-angular-l4-vs-l10.png)

*Figure 23. The top panels show absolute angular density and the bottom
panels show unit-integral shape. Shading shows pointwise 95% shot-bootstrap
intervals. Each curve uses the same 91 angles from 0° to 180°.*

| Window (px²) | Fitted yield, order 10 → 4 (electrons) | Absolute density RMSE, order 10 → 4 (electrons/sr) | Unit-integral shape RMSE, order 10 → 4 (sr⁻¹) | Shape RMSE reduction |
| --- | ---: | ---: | ---: | ---: |
| $4d_{5/2}$, 34,050–37,200 | 16,720.2 → 16,728.9 | 99.77 → 74.59 | 0.00552 → 0.00310 | 44% |
| $5s$, 92,700–99,500 | 1,528.3 → 1,523.5 | 26.42 → 5.88 | 0.01851 → 0.00399 | 78% |

RMSE here gives equal weight to each sampled angle. The fitted yields
changed by less than 0.4%, so the main difference is in angle. The median
pointwise bootstrap standard error of the unit-integral shape fell by 37%
for $4d_{5/2}$ and 40% for $5s$. The corresponding Poisson errors also
fell, by about 40% and 38%.

| Window | Fitted $\beta_6$ | Fitted $\beta_8$ | Fitted $\beta_{10}$ |
| --- | ---: | ---: | ---: |
| $4d_{5/2}$ | +0.121 | +0.043 | +0.011 |
| $5s$ | −0.039 | −0.377 | −0.306 |

These coefficients come from the order-10 fit. Their source values are
all zero. Higher-order Legendre polynomials oscillate with angle, and
$P_\ell(1)=1$ means that all their coefficients contribute directly at
0°. The large negative $\beta_8$ and $\beta_{10}$ in the $5s$ fit pull
the unit-integral density at 0° down to 0.092 sr⁻¹. The order-4 refit
raises it to 0.139 sr⁻¹, close to the source value of 0.148 sr⁻¹, and
removes the shoulders near the axis. The smaller order-6 term in the
$4d_{5/2}$ fit contributes to the visible excess near the poles.
The order-4 fit re-estimates the lower-order coefficients, which still
differ from the source. This comparison measures recovery and sampling
uncertainty for one simulated acquisition. A comparison of repeated
acquisitions and their mean-image fits would quantify how much of the
spurious higher-order signal comes from noise and how much comes from
systematic reconstruction error. The mean-image comparison below
measures the systematic component for this source and detector model.

### 4.15 Higher angular orders in the noiseless mean-image fit

We projected the continuous source from Section 4.1 along the line of
sight and integrated the projection over each unit detector pixel.
The expected image corresponds to 160 shots and 72,000 electrons.
Both fits use the Gaussian width, radial grid, energy windows, and zero
regularization of Section 4.14. We refined the Gauss–Legendre quadrature
from four to six nodes per pixel dimension, from 32 to 48 line-of-sight
nodes per Gaussian line, and from 96 to 144 for the continuum. The
largest change in any reported normalized curve was $2.6\times10^{-8}$
sr⁻¹ across both windows and cutoffs. The results below use the finer
quadrature.

![Comparison of noisy and noiseless angular fits for the 4d5/2 and 5s windows, with separate panels for the contribution of orders 6, 8, and 10](figures/realistic-mean-angular-comparison.png)

*Figure 24. The mean-image fits at orders 4 and 10 overlap with the
source curve at this scale. The lower panels isolate the contributions
of orders 6, 8, and 10 in the noisy and mean-image order-10 fits. The
noisy curves use the same acquisition as Figure 23.*

| Window | $\beta_6$, noisy → mean | $\beta_8$, noisy → mean | $\beta_{10}$, noisy → mean |
| --- | ---: | ---: | ---: |
| $4d_{5/2}$ | $+0.12075 \to -5.47\times10^{-8}$ | $+0.04278 \to +9.57\times10^{-6}$ | $+0.01061 \to +5.05\times10^{-5}$ |
| $5s$ | $-0.03851 \to -7.01\times10^{-6}$ | $-0.37729 \to -6.01\times10^{-5}$ | $-0.30647 \to -2.38\times10^{-4}$ |

To compare the combined amplitude across the whole sphere, take the RMS
of the unit-integral density contributed by orders 6, 8, and 10.
Legendre orthogonality gives

$$
\mathrm{RMS}_{6,8,10}
=\frac{1}{4\pi}\sqrt{\sum_{\ell\in\{6,8,10\}}
                        \frac{\beta_\ell^2}{2\ell+1}}.
$$

| Window | Noisy RMS (sr⁻¹) | Mean-image RMS (sr⁻¹) | Amplitude remaining |
| --- | ---: | ---: | ---: |
| $4d_{5/2}$ | $2.80\times10^{-3}$ | $8.96\times10^{-7}$ | 0.032% |
| $5s$ | $9.06\times10^{-3}$ | $4.30\times10^{-6}$ | 0.047% |

Against the continuous truth, the noiseless normalized shape RMSE over
the 91 sampled angles was $4.47\times10^{-6}$ sr⁻¹ at order 4 and
$4.66\times10^{-6}$ sr⁻¹ at order 10 for $4d_{5/2}$. For $5s$ the
corresponding errors were $9.64\times10^{-6}$ and $1.24\times10^{-5}$
sr⁻¹. The mean-image fit retains a small systematic residual. Its
higher-order amplitude is less than 0.05% of the amplitude in the
noisy fit in either window, so the visible ripples in this acquisition
come predominantly from the inversion's response to counting
fluctuations.

### 4.16 Angular cutoff in the real 93 eV Xe acquisition

We refit the corrected November 13 Xe checkpoint from Section 4.11 at
$\ell_{\max}=2$ and $\ell_{\max}=4$. Both fits used the same 1,258,772
events from 2,763 shots, quadrant geometry, the original one-based
detector center $(477,474)$, and a 90° counterclockwise rotation. The
bases used 512 radial samples, 256 Gaussian centers, a width parameter
of 1.6 detector pixels, and zero regularization. We factorized the
forward matrix for each cutoff using its corresponding Legendre columns.

The fixed energy windows come from Section 4.10. Their fitted spectrum
maxima in the real data were 32,761, 35,344, and 96,100 px² for
$4d_{3/2}$, $4d_{5/2}$, and $5s$, respectively. The coefficients describe
the full signal integrated within each window, including any underlying
continuum. We used 5,000 matched moving-block bootstrap draws with a
block length of 64 shots and Xoshiro seed 42. This is the working block
length from the yield diagnostic in Section 4.11. The fitted curves
from the checkpoint and its pooled histogram agreed numerically at
each cutoff.

![Real Xe angular densities for both fit cutoffs in the two 4d windows and the 5s window, with bootstrap intervals](figures/xe93-angular-l2-l4.png)

*Figure 25. Absolute densities above and unit-integral densities below.
Shading shows pointwise 95% moving-block bootstrap percentile intervals.
Polar angles are measured from the polarization axis. The two fits
give similar curves in all three windows.*

![Window-integrated beta2 and beta4 estimates and 95% confidence intervals for the real 93 eV Xe acquisition](figures/xe93-betas-l2-l4.png)

*Figure 26. The left panel compares $\beta_2$ from the two fits. The right
panel shows $\beta_4$ from the order-4 fit. Error bars give the 95%
moving-block bootstrap percentile intervals listed below.*

| Peak and window (px²) | $\beta_2$, $\ell_{\max}=2$ | $\beta_2$, $\ell_{\max}=4$ | $\beta_4$, $\ell_{\max}=4$ |
| --- | ---: | ---: | ---: |
| $4d_{3/2}$, 31,200–34,050 | 0.1712 [0.1362, 0.2064] | 0.1637 [0.1186, 0.2038] | +0.0204 [−0.0322, +0.0786] |
| $4d_{5/2}$, 34,050–37,200 | 0.2038 [0.1812, 0.2286] | 0.2071 [0.1834, 0.2356] | −0.0065 [−0.0380, +0.0190] |
| $5s$, 92,700–99,500 | 0.6139 [0.5164, 0.7469] | 0.6075 [0.5070, 0.7407] | +0.0002 [−0.1374, +0.1529] |

The paired difference $\beta_2^{(\ell_{\max}=4)}-
\beta_2^{(\ell_{\max}=2)}$ was −0.0075 [−0.0318, +0.0133] for
$4d_{3/2}$, +0.0033 [−0.0065, +0.0154] for $4d_{5/2}$, and
−0.0064 [−0.0646, +0.0474] for $5s$. The paired intervals use the
same resampled shots for both cutoffs and all include zero.

All three $\beta_4$ intervals also include zero. The $4d_{5/2}$ window
gives the tightest constraint. The wider $5s$ interval allows a larger
fourth-order contribution despite the estimate being close to zero.
Under the direct one-photon electric-dipole model, these results support
using $\ell_{\max}=2$ for the three reported peak distributions. The
intervals quantify sampling uncertainty for this run at fixed detector
correction, center, basis settings, and energy windows.

### 4.17 Nonnegative fits with 512 Gaussian centers

We refit the synthetic Xe acquisition from Section 4.14 (72,303 events
from 160 shots) in quadrant geometry using
`matched_r512_k512_l4_sigma0p6.h5`. The basis has 512 radial samples and
512 Gaussian centers spaced one pixel apart, with width $\sigma=0.6$ px
and Legendre orders 0, 2, and 4. At `reg=0` and `reg=10`, we compared
the default linear fit (`nonnegative=:none`), a nonnegative spectrum
(`:spectrum`), and a nonnegative reconstructed density (`:density`).
The spectrum constraint acts at the sampled radii. The density constraint
acts at those radii and polar angles spaced 5° apart from 0° to 180°.

Each fit used the same 16 whole-shot bootstrap draws (Xoshiro seed
5,920,241) and refit the resampled data using its selected mode. The
plotted intervals span the 2.5th and 97.5th percentiles of those draws.
With 16 draws from one acquisition, the interval endpoints are
approximate and the comparison cannot establish coverage across
repeated acquisitions.
The source reference includes all simulated components within each
energy window, including the continuum.

![Integrated yields and bootstrap intervals for the two synthetic Xe 4d peaks and the 5s peak under three fit modes](figures/realistic-k512-peak-yields.png)

*Figure 27. Integrated yield in electrons for each peak window. The dotted
line in each panel marks the source yield. At either regularization
setting, the three fitted $4d_{5/2}$ yields differ by less than 0.5%.*

![Peak-integrated beta2 and beta4 and bootstrap intervals for three synthetic Xe windows under three fit modes](figures/realistic-k512-peak-betas.png)

*Figure 28. Window-integrated $\beta_2$ and $\beta_4$. The vertical ticks
mark the source values. In the $4d_{3/2}$ window all fits give
$\beta_2\approx0.90$–$0.91$, above the source value of 0.792.*

![Absolute angular distributions and pointwise bootstrap intervals for the two synthetic Xe 4d peaks and the 5s peak under three fit modes](figures/realistic-k512-peak-angular.png)

*Figure 29. Absolute angular density in electrons per steradian. Whiskers
show pointwise intervals at every 30°, with small horizontal offsets to
keep them visible. The three $4d_{5/2}$ curves nearly overlap at both
regularization settings. The weaker $5s$ window shows a larger spread in
angular density relative to its signal.*

#### Spectrum and faint continuum

![Full synthetic Xe spectrum, 4d doublet, and faint-continuum zoom for all three fit modes at two regularization settings](figures/realistic-k512-nonnegative-spectra.png)

*Figure 30. The left column shows the spectrum through 120,000 px² on a
symmetric logarithmic scale, which displays the negative values from
the linear fit. The other columns zoom in on the $4d$ doublet and the
adjacent continuum on linear scales. Shading marks the 37,700–39,000 px²
continuum window. At `reg=0`, the spectrum RMS error in that window was
0.233, 0.114, and 0.097 electrons/px² for the linear, spectrum-constrained,
and density-constrained fits, respectively.*

![Angular densities for the synthetic Xe 4d5/2 peak, faint continuum, and 5s peak, with density-fit bootstrap intervals](figures/realistic-k512-nonnegative-angular.png)

*Figure 31. The curves compare all three fits with the source. Shading
shows the density-constrained fit's pointwise 95% bootstrap intervals.
The middle panels use the shaded continuum window from Figure 30.*

In the faint continuum at `reg=0`, the spectrum-constrained fit reached
−8.8 electrons/sr. The density constraint removed negative values on
the 5° grid and reduced the solid-angle-weighted relative $L^2$ error
from 104% to 57.5%. The recovered anisotropy still differed substantially
from the source. For example, the density-constrained $\beta_2$ was 0.87
against a source value of 0.040.

### 4.18 Independent checks of the constrained fits

#### Weak-line interval coverage

An analytic control separates solver error from counting statistics. Two
identical shots have an exactly empty window at 16–25 px² beside a bright
detector component. The density fit of the pooled image and all 16 whole-shot
refits give zero window yield and undefined $\beta_2$. Identical shots make
the bootstrap interval collapse to a point, so its location checks the fit.
The finite-count experiment below measures coverage on independent acquisitions.

To measure coverage over repeated acquisitions, we used a compact source
with a bright doublet, an outer peak, and an optional weak line above the
doublet. The quadrant basis used 56 radial samples and 56 Gaussian centers
with 1 px spacing, $\sigma=0.6$ px, orders 0, 2, and 4, and `reg=1`.
For each signal level we simulated 60 independent acquisitions of 160
shots. Within an acquisition, the three fits used the same events and 256
whole-shot bootstrap draws. We also matched background events across the
three signal levels. A missing interval counts as a miss in the table.

| True weak yield (electrons) | Observable | Linear | Nonnegative spectrum | Nonnegative density |
| ---: | --- | ---: | ---: | ---: |
| 0 | Yield | 58/60 | 19/60 | 0/60 |
| 100 | Yield | 54/60 | 55/60 | 55/60 |
| 100 | $\beta_2$ | 48/60 | 54/60 | 46/60 |
| 250 | Yield | 56/60 | 54/60 | 52/60 |
| 250 | $\beta_2$ | 57/60 | 53/60 | 43/60 |
| 250 | $\beta_4$ | 56/60 | 55/60 | 55/60 |

In the zero-yield control, the spectrum-constrained fit completed all
15,360 bootstrap refits (60 acquisitions × 256 draws). The weak-window
yield interval included zero in 19 acquisitions. Thus the other 41
intervals excluded zero even though the simulated weak line was absent.

![Yield and beta2 interval coverage and fitted yield in the empty source window across 60 independent acquisitions per signal level](figures/nonnegative-weak-line-coverage.png)

*Figure 32. The left and middle panels show how often nominal 95%
bootstrap intervals contained the physical source. Whiskers show 95%
Wilson intervals for the measured coverage rates. The right panel
compares the fit to the expected image with the mean fit over the noisy
acquisitions when the true window yield is zero.*

For the 250-electron line, the true $\beta_2$ was 0.45. The mean estimates
were 0.55, 0.64, and 0.72 for the linear, spectrum, and density fits. Their
90° angular intervals covered the source in 54, 50, and 43 acquisitions.
At a true yield of 100, the linear fit returned a finite $\beta_2$ interval
in 52 acquisitions and covered the source in 48 of those 52.

In the empty window, the expected-image fits gave −3.1, 16.1, and 20.3
electrons in the three modes. The means over the noisy acquisitions were
−0.7, 16.9, and 22.3 electrons. The density fit reported a strictly positive
yield interval and a finite $\beta_2$ interval in all 60 acquisitions.
The true $\beta_2$ is undefined in this window. The expected-image fit
shows how leakage from neighboring peaks can produce this bias before
counting fluctuations enter the analysis.

#### Repeated fits on the full-size Xe model

We also generated 12 independent acquisitions of the original Xe source,
each with 160 shots and 72,000 expected electrons. We used the 512-center,
$\sigma=0.6$ px basis from Section 4.17 at `reg=10` and matched events
across the three modes within each acquisition. These runs measured the
central fits. The compact study above measured interval coverage.

| Window | RMS yield error, linear / spectrum / density (electrons) | RMS $\beta_2$ error, linear / spectrum / density |
| --- | ---: | ---: |
| $4d_{3/2}$ | 526 / 494 / 490 | 0.106 / 0.106 / 0.095 |
| $4d_{5/2}$ | 512 / 504 / 479 | 0.046 / 0.046 / 0.047 |
| $5s$ | 214 / 186 / 173 | 0.360 / 0.350 / 0.300 |
| Faint continuum | 173 / 113 / 114 | — |

The constraints reduced the continuum yield RMS error in these runs. The
spectrum and density constraints also raised the mean fitted yield above
the physical source by 18 and 34 electrons, respectively.

#### Weak-line injection above the doublet

We added a shell of radial standard deviation 0.55 px at 195.0 or 195.5 px
to the same 72,303-event acquisition from Section 4.17. Each injection
added 120 or 400 electrons. The table gives the number whose true squared
radius fell within 37,700–39,000 px² and the increase in fitted yield in
that window relative to the corresponding fit before injection. All fits
used the 512-center basis and `reg=10`.

| Injection center (px) | True added yield (electrons) | Linear | Nonnegative spectrum | Nonnegative density |
| ---: | ---: | ---: | ---: | ---: |
| 195.0 | 113 | 74.5 | 63.7 | 50.3 |
| 195.0 | 368 | 297.0 | 289.0 | 255.2 |
| 195.5 | 120 | 83.5 | 86.4 | 75.6 |
| 195.5 | 397 | 370.1 | 340.4 | 319.4 |

The density fit recovered 44–80% of the added window yield. The linear fit
recovered 66–93%. Across these four injections, the heights and full widths
at half maximum of the density-constrained $4d$ peaks changed by at most
2.2% relative to their pre-injection fits. In a separate compact test
at true yield 250, the density fit recovered increments from 1.8 to 155.3
electrons as we varied center spacing (1 or 2 px) and width (0.6 or 1.2 px)
independently, using the same events across basis settings.

#### Angular positivity between constraint points

At a sampled radius, the fitted density with orders 0, 2, and 4 is a
quadratic in $u=\cos^2\theta$. We evaluated it at $u=0$, $u=1$, and any
stationary point in between to find its minimum over all angles. For the
full-size pooled density fit at `reg=10`, the minimum over the sampled
radii was $-2.87\times10^{-5}$, $-4.44\times10^{-6}$, and
$-1.07\times10^{-6}$ electrons/px³ at constraint spacings of 5°, 2°, and
1°, respectively. Each fit was feasible on its own grid within solver
tolerance. The 1° grid reduced the worst dip by about a factor of 27.

![Full-size weak-line injection recovery and worst density dip between constraint angles](figures/realistic-k512-injection-and-angular-minima.png)

*Figure 33. The left panel compares fitted yield increments with the
injected yield in the window. The right panel shows the magnitude of the
worst negative density found between grid angles at the sampled radii.*

#### Independent solver reference

For 72 small systems, we enumerated feasible active sets and solved the
corresponding equality-constrained least-squares problems independently.
The systems covered even and odd Legendre orders, dependent constraints,
and full-rank, nearly singular, rank-deficient, and wide forward matrices.
Across 288 comparisons, all 864 assertions on feasibility, objective,
and coefficients passed. The largest objective difference divided by
the larger of one and the reference objective was $1.2\times10^{-11}$.
The Julia regression suite passed all 1,530 tests.

#### Detector perturbations

We applied individual geometry errors to the same compact-source events
and fit them in half-plane geometry through Legendre order 4. Each fit
used 1,000 matched whole-shot bootstrap draws. For the upper doublet
component, a 0.4 px vertical displacement shifted $\beta_1$ from +0.010
to −0.070, with a bootstrap standard error near 0.019. The source had
only even orders. A 0.8% quadrupole radial distortion shifted $\beta_2$
from 0.656 to 0.696, with a standard error near 0.026. A 2° polarization
axis tilt shifted it to 0.643. These shifts describe one paired acquisition.

#### Absolute yield and agreement across entry points

We projected an analytically normalized 120,000-electron source and
integrated the projection over detector pixels independently of the
inversion basis. Fits to the expected image recovered the yield within
0.71 electrons for Gaussian and cubic B-spline bases in both geometries.
On the corresponding integer histogram, the yield matched the angular
integral and the sum of adjoining windows. A common rescaling of the
energy coordinate and window edges conserved the yield. For that same
histogram and checkpoint, `pbasex_counts`, `pbasex_shots`, and the sum
from `pbasex_shot_yields` agreed within $1.3\times10^{-9}$ electrons.

## 5. Conclusions and scope

The pilot supports Poisson propagation under independent Poisson
counting and whole-shot resampling for the simulated independent-shot
cases. It also shows why coverage against a noiseless estimate and
coverage against a physical source answer different questions. The
first measures the uncertainty of repeating the analysis. The second
also depends on reconstruction and detector response. Under serially
correlated brightness, moving blocks improved spectrum coverage and
left substantial undercoverage at the tested acquisition length.

The full-detector verification links the analytic covariance and
resampling identities to the observed coverage. For independent shots
at the tested count level, the bright-line angular intervals were close
to nominal, and the spectrum intervals described sampling variation
around the corresponding noiseless fit. Physical spectrum coverage
also depended on peak-height bias. In weak regions, a spectrum interval
still quantifies sampling uncertainty when the fitted yield is compatible
with zero. Reliable $\beta$ recovery requires a well-resolved positive
yield, which this experiment achieved mainly near strong peaks.
The correlated-shot pilot shows that moving blocks can improve coverage
while still giving intervals that are too narrow for the spectrum.
Repeated real acquisitions can check the sampling spread, and an
independent reference can check bias from the detector and reconstruction.

With 2,763 shots, moving blocks recovered much of the line-yield and
yield-ratio uncertainty under the realistic correlation models. The
160-shot acquisitions still showed undercoverage. Correlated changes
in intrinsic angular profiles, energy jitter, and occupancy-dependent
loss remain open, as does testing the assumed shot statistics on
repeated real acquisitions.

For the tested source and zero regularization, the 1.2-pixel basis
reduced the systematic spectrum ripples above the $4d$ doublet while
increasing spectrum error across the bright cores. The isolated-line
test showed that the best width depends on where a line sits relative
to the radial basis centers. At the tested shot count, the smaller
ripples had little effect on the reliability of angular intervals in
the adjacent weak region. These results concern the simulated source,
detector, and shot statistics used here.

The independent checks in Section 4.18 support the constrained solver
and the absolute yield normalization. The linear fit remains the default
for quantitative analysis. Use the optional constraints when positivity
on the sampled grid matters. For weak-line detection, calibrate against
a zero-signal control or a background model that includes leakage from
nearby peaks. An injection–recovery study measures how much of a real
line the chosen fit retains.

The simulator, plotting code, synthetic checkpoints, and numerical
outputs are maintained outside the PBASEX-Julia checkout. The report
and final figures are the repository record of the experiment.

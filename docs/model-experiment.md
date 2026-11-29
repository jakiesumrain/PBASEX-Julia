# Synthetic VMI validation experiment

This experiment tests recovery of a known three-dimensional electron distribution
and calibration of the reported uncertainties over repeated acquisitions. The
simulator, synthetic checkpoints, and intermediate outputs live outside the
repository. This recipe and the final validation plots belong in the repository
documentation. The plots will describe the model and settings used to produce
them.

## 1. Define the electron distribution

Use an axisymmetric source with an arbitrary number of components. Let $S_k(E)$
be the expected electron yield per shot per unit energy for component $k$, and
let $\theta$ be the polar angle from the symmetry axis. Define

$$
\frac{d^2N}{dE\,d\Omega}=\frac{1}{4\pi}\sum_k S_k(E)
\left[1+\sum_{\ell\ge1}\beta_{\ell k}(E)P_\ell(\cos\theta)\right].
$$

Use analytic curves, splines, or tabulated spectra to represent continua,
thresholds, shoulders, broad bands, narrow lines, and weak features on a strong
background. Specify finite, nonnegative, integrable spectra and require each
angular density to be nonnegative across its energy support and all directions.
Use even orders for quadrant geometry and include odd orders in a separate
half-plane case. Include overlapping components with opposing anisotropies, a
beta zero crossing, and windows with weak or zero true yield.

## 2. Generate independent acquisitions

Fix the number of shots per acquisition. For shot $s$ and component $k$, draw
the event count from a Poisson distribution with mean
$A_{sk}\int S_k(E)\,dE$, conditional on the nonnegative multiplier $A_{sk}$.
For each electron, draw energy from the normalized component spectrum, draw
$\cos\theta$ from its angular density at that energy, and draw an independent
uniform azimuth. Retain empty shots and acquisition order.

| Case | Model |
| --- | --- |
| Poisson baseline | All multipliers equal one. |
| Brightness variation | One random multiplier per shot scales all components. |
| Composition variation | Component multipliers fluctuate relative to each other. |
| Correlated shots | A specified process correlates consecutive shot multipliers. Compare independent-shot and moving-block resampling. |
| Energy or angular jitter | Draw a shot-specific energy shift or angular profile from a specified distribution. Maintain a nonnegative angular density for every realization. |

Use unit-mean multipliers when varying brightness or composition alone. For
jitter, use each shot's modified spectrum and angular density when generating
its events. Average the yield and angular components over the shot model before
forming population beta. Record the noise parameters, shot count, acquisition
and bootstrap seeds, and any correlation length or run boundaries.

## 3. Form the detector data

Convert energy to velocity radius with $r=\sqrt{E/\alpha}$. Put the symmetry
axis in the detector plane and discard the line-of-sight coordinate. This
samples the forward Abel image from individual 3D events independently of the
inversion basis. Map the projected coordinates onto a specified pixel grid.
Write the events with their shot IDs to a checkpoint and bin the same events
into an integer count image. Use consistent geometry, center, and energy scale
when analyzing these inputs.

Start with an ideal detector and an image large enough to capture the modeled
signal. In separate cases, apply a known efficiency map, spatial blur, or
occupancy-dependent hit loss to copies of the same ideal shots. Preserve the
shot roster. Compare the ideal and degraded reconstructions in paired
acquisitions to quantify each response model's effect.

## 4. Establish reference values

For a window $W$, let $Y_W$ be the integral of the mean isotropic spectrum
and $B_{\ell,W}$ the integral of the mean order-$\ell$ angular component. Use
the same acquisition length and yield normalization for the simulated truth
and the fitted values.

| Reference | Calculation |
| --- | --- |
| Population truth | Integrate the prescribed mean components to obtain $Y_W$, $Y_W / \lvert W\rvert$, and $\beta_{\ell,W}=B_{\ell,W}/Y_W$. Beta is undefined at zero yield. |
| Realized-run truth | Count the generated 3D electrons in each window and calculate $\beta_{\ell,W}=(2\ell+1)\,\mathrm{mean}[P_\ell(\cos\theta)]$ over those electrons. |
| Mean-image fit | Independently compute the expected pixel counts and invert the mean image with `pbasex()`. Integrate its fitted angular components on the same windows. |

Calculate the mean image by independent forward integration where possible.
For responses such as hit loss that couple events, estimate it from a separate
simulation and check that its Monte Carlo error is small compared with the
effects under study. Compare mean-image fits with the physical truth to assess
reconstruction bias. For beta, also compare the mean of the noisy estimates
with the mean-image fit because beta is a ratio.

## 5. Evaluate recovery and uncertainty

Analyze paired detector inputs with `pbasex_counts()` and `pbasex_shots()`.
Repeat the entire acquisition with independent seeds. Start on a small grid
to make repeated experiments practical, then repeat representative cases on
the 300-bin grid. Record the basis, windows, regularization, bootstrap settings,
and numbers of independent acquisitions and bootstrap draws.

- Plot the recovered spectrum and beta against the population truth and the
  mean-image fit. Plot bias and empirical run-to-run spread by window.
- Compare reported standard errors with the empirical spread. Measure how often
  nominal 95% shot bootstrap intervals cover the population truth and the
  mean-image fit. Report the number of independent runs, sampling uncertainty
  in the coverage estimate, and the fractions of undefined estimates and
  intervals. When reporting coverage among defined intervals, give its
  denominator explicitly.
- Use the same bootstrap draw index across windows to form a contrast, such as
  the difference between adjacent yields. Compare the bootstrap uncertainty of
  the contrast with its spread across acquisitions.
- Plot paired shifts in yield and beta for each imposed detector response.
  Compare the shifts with the sampling error under the same experimental
  settings.

See [counting-error estimation](counting-errors.md) and
[shot-resolved uncertainties](shot-uncertainties.md) for the assumptions of
the two estimators.

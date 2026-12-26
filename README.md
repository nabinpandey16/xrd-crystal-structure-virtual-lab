# XRD & Crystal Structure Virtual Laboratory

An interactive undergraduate solid-state physics laboratory by **Nabin Pandey**, with AI-assisted design, coding, research synthesis and test construction. Part of the Virtual Physics Laboratories collection.

**Live site:** https://nabinpandey16.github.io/xrd-crystal-structure-virtual-lab/

The aim is to understand how the geometry and basis of a crystal determine powder diffraction patterns, infer lattice constants from synthetic measurements, and critically examine what an XRD measurement can and cannot establish. All counts, samples, observations and analyses in this application are **synthetic**, not measured diffraction datasets.

## Run locally

Open `index.html` in a recent browser or run `python -m http.server 8000` in this directory and visit http://localhost:8000. No server, account, JavaScript framework, tracking or external runtime dependencies are required. All computational work occurs in the browser.

- `model.js`: deterministic, independently executable crystallographic and noise model.
- `app.js`: interactive scan, diagrams, analysis and export.
- `index.html`, `style.css`: responsive interface and accessible mathematical markup.
- `equations.tex`: equivalent LaTeX source.
- `test-model.js`: Node numerical checks, no dependencies.
- `test-browser.js`: optional Playwright smoke test (requires installed Chromium and Playwright; see validation status).
- `VALIDATION.md`: actual executed checks and limitations.

## Guided practicals

1. **Bragg's law.** Keep the Cu Kα₁ wavelength. Scan Cu and move the detector manually. Compare 2θ peak locations with first-order Bragg predictions. Change wavelength and run again. Record the difference between θ and 2θ.
2. **Crystal structure & systematic absences.** Explore SC, BCC, FCC, HCP and diamond cubic. Rotate the unit cell, change Miller indices and inspect the geometric spacing and structure factor. Test (100) and (111) in BCC and FCC. Test diamond (200) vs (400). For HCP compare (001) and (002). Distinguish an absent reflection from one inaccessible at the chosen wavelength.
3. **Lattice-parameter recovery.** Run a scan and open Data & analysis. Inspect peak detection and nearest-reference assignments; fit a for cubic samples, or a and c for HCP. Compare the conditional standard error with the true synthetic input. Alter the detection threshold and match tolerance; unmatched peaks remain visible. Introduce a zero-offset error, first fit without correction, then enter the assumed known offset and compare.
4. **Crystallite size and line broadening.** Compare scans at 20 and 120 nm. Hold strain and instrument FWHM fixed, and compare width and Scherrer estimates. Change strain to observe confounding. Increase exposure or reduce step to investigate measurement precision. A domain size is not necessarily a particle diameter. Never report unresolved corrected width as zero.
5. **Unknown material.** Start a blind sample. Sample identity, crystal controls and theoretical overlay are hidden. Compare detected peaks against the six fixed candidate patterns and select a guess. Reveal the synthetic truth afterward. The closed candidate set and known nominal parameters make this a learning exercise, not chemical identification. Use the table and graph, not just the automated score.
6. **Lab notebook.** Record runs; export raw scan CSV, measured peak CSV, notebook CSV and Markdown report. Captured scan settings are tied to the acquisition, not to later slider changes. Keep raw counts separate from derived indices. Re-run with the same settings and random seed to reproduce counts.

## Physical model

The reciprocal metric is exact for the idealized lattice: cubic $d^{-2}=(h^2+k^2+l^2)/a^2$; hexagonal $d^{-2}=4(h^2+hk+k^2)/(3a^2)+l^2/c^2$. Bragg angle $2\theta=2\arcsin(\lambda/2d)$. All reflections use the integer reciprocal lattice, avoiding double-counting separately represented orders. Fractional coordinates use a conventional cubic cell or a primitive hexagonal 120° basis. For HCP the two atom sites are (0,0,0) and (2/3,1/3,1/2). Diamond is FCC plus a (1/4,1/4,1/4) basis displacement.

Signed integer reflections are enumerated geometrically (bounds from 2a/λ and 2c/λ), then grouped by reciprocal squared spacing within 10⁻⁹ Å⁻² rounding. Individual squared structure factors are computed using the discrete Fourier sum; coincident reflections sum their intensities. With equal unit scattering amplitudes the selection rules are exact for these ideal bases. Powder integrated line area uses each group's summed |F|² and a simplified unpolarized Lorentz–polarization correction; relative peak heights are not integrated intensities. A Gaussian of width β and height proportional to line area/β retains relative integrated area before finite-grid truncation. The strongest modeled profile is scaled to about 1200 counts per step at exposure ×1, plus background. Independent Poisson counting draws use a seeded PRNG, direct sampling at small means and transformed rejection for large means (log factorial via exact sum and Stirling approximation for large k).

Peak widths are Gaussian FWHM, with size, strain and instrument terms in quadrature. The Scherrer correction uses the known scan instrument and strain parameters; it does not independently identify them. A finite scan window, ±1° line-centre padding, 4-FWHM profile truncation and finite step approximate the instrument response. The peak detector uses a five-bin triangular smoother, local maxima, threshold above the known background, parabolic interpolation and half-height interpolation with broad maxima de-duplication. This can miss weak or overlapping peaks and inflate widths. The nearest-reference match is unique within tolerance but greedy, not a general crystallographic indexing solver. Coincident/accidentally degenerate lines are represented by the first enumerated hkl for fitting; assignments can be ambiguous.

Cubic lattice constants use an unweighted through-origin fit of sin²θ against integer N. HCP uses an unweighted two-parameter reciprocal-spacing fit. Approximate SEs are residual-derived and conditional on correct assigned indices, known wavelength and assumed zero shift. The report includes sample SD of per-peak domain-size estimates, not a size confidence interval. Presets are rounded teaching values typical of nominal room-temperature materials, not certified reference standards:

| Sample | Structure | a (Å) | c (Å) |
|---|---|---:|---:|
| Copper | FCC | 3.615 | — |
| α-Iron | BCC | 2.866 | — |
| Aluminium | FCC | 4.049 | — |
| Magnesium | HCP | 3.209 | 5.211 |
| Silicon | Diamond | 5.431 | — |
| Hypothetical simple cubic | SC | 3.350 | — |

## Limits and scientific interpretation

This is a kinematic, random-powder, single monochromatic wavelength, monatomic educational model, not a refinement package. It omits angle-dependent atomic form factors, thermal factors, anomalous scattering, absorption, texture, polarization specifics, sample displacement beyond a constant zero shift, Kα doublets, asymmetry, multiple phases and instrumental profile calibration. It cannot produce certified intensities, identify unrestricted unknown compounds, or claim physical validation against real diffractometer data. Actual diffraction work requires a characterized instrument, real samples and suitable reference data. No radiation hardware is controlled. All controls are virtual.

## Research references

- International Union of Crystallography (IUCr), [Reflection conditions](https://dictionary.iucr.org/Reflection_conditions): systematic absences and centred cells.
- IUCr, [The study of metals and alloys by X-ray powder diffraction methods](https://www.iucr.org/what-we-do/education/pamphlets/study-of-metals-and-alloys-x-ray-powder-diffraction-methods): powder fingerprints, BCC/FCC/HCP sequences, cubic indexing.
- IUCr, [Rotation matrices and translation vectors in crystallography](https://www.iucr.org/what-we-do/education/pamphlets/rotation-matrices-and-translation-vectors-in-crystallography): structure-factor definition and phase.
- [XRD for the analyst, pp. 77–78](https://imf.ucmerced.edu/sites/imf.ucmerced.edu/files/page/documents/x-ray_powder_diffraction.pdf), UC Merced-hosted guide: Scherrer size and instrumental/strain broadening. The simulator deliberately assumes Gaussian quadrature rather than a universal width correction.
- Kiejna & Wojciechowski (1996), [Metal Surface Electron Physics, lattice constants](https://www.sciencedirect.com/science/article/pii/B9780080426754500013), for approximate structure and scale of metallic lattice values.
- [CODATA 2018](https://pml.nist.gov/cuu/pdf/JPCRD2018CODATA.pdf), Si lattice spacing (22.5°C) for comparison. Nominal inputs are not precision reference values.

## Acknowledgement

Scientific design and learning objectives: Nabin Pandey's virtual laboratory series. AI-assisted development with ChatGPT and the Nabin Physics Tutor / Scientific Analysis research workflows. The implementation and tests are educational and should be independently reviewed before use in formal laboratory instruction.

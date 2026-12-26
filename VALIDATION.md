# Reproducible validation record

Executed on Node.js v24.24.0: `node test-model.js` returned successfully with **111,201 assertions**. Run `node --check model.js` and `node --check app.js` for JavaScript syntax checks.

## Analytical benchmarks and synthetic recovery

| Test | Result |
|---|---|
| 4,912 signed nonzero triplets, each tested against SC/BCC/FCC/diamond/HCP closed forms and HCP absence criterion | Pass |
| FCC integrated groups (111), (200), (220), (311), (222) multiplicities | 8, 6, 12, 24, 8 |
| BCC first four multiplicities | 12, 6, 24, 12 |
| HCP (100) and (002) metric | sqrt(3)a/2 and c/2 |
| Cu Kα1 λ=1.5406 Å, a=3.615 Å, expected 2θ (degrees) | 43.316911, 50.449327, 74.126116, 89.937483, 95.147429 |
| Exact Bragg inversion and quadrature Scherrer recovery, all six presets and three wavelengths | Pass |
| Deterministic seed, nonnegative integer counts, Poisson mean/variance at λ=1, 15, 50, 1200 (20,000 draws each) | Pass |
| Cu synthetic scan (seed 37, 15–100°, 0.04° step) | 2,126 points, 5 detected peaks |
| Cu fitted lattice parameter | 3.614915856 Å; conditional SE 0.000042949 Å |
| Mg synthetic scan (seed 37) | 12 detected peaks; fitted a=3.209185064 Å, c=5.210388003 Å |
| Cu and Mg candidate identification in this fixed-seed test | Correct top candidate |
| Fit to exact (noise-free) cubic and HCP reflection positions | Pass at 10⁻¹² Å |

The test procedure includes Bragg's law, signed multiplicity, spacing, structure factors, forbidden lines, line-width limiting behavior and pure-noise statistics. This is **scientific/numerical benchmarking**, not experimental validation. No real measurement data are used.

## UI and equation checks

- Static markup ID audit: 94 unique IDs; every literal JavaScript DOM lookup resolves to a declared ID. JavaScript syntax checked.
- Live desktop smoke check: default Cu scan showed FCC, 5 peaks, strongest 43.32°, 2,126 points. Crystal viewer rotation and FCC (100) extinction worked; (111) gave d=2.0871 Å and 2θ=43.317°. Guided Cu fit displayed a=3.61492 Å with 5/5 matches. Mg scan displayed a=3.20919 Å, c=5.21039 Å, 12/12 detected peaks matched. Notebook record worked. Blind Silicon challenge hid the identity and model overlay, ranked Silicon first and revealed correctly. Scan CSV, indexed-peak CSV, notebook CSV and Markdown report each produced a completed browser download. No application JavaScript error was observed (browser extension emitted unrelated errors). Desktop screenshots inspected; mobile layout is responsive by design but not separately browser-tested.
- Default Cu Scherrer estimate from the smoothed peak widths was 49.7 nm against the 60 nm simulated input, showing finite-step/smoothing bias. The exact-width inversion passes but measured-width recovery is not unbiased. This discrepancy is an intended teaching example, not a corrected calibration.
- Native MathML provides in-page equation rendering; eight math elements observed in the live theory page; standalone equation source is in `equations.tex`.
- Local Playwright smoke suite exists, but Chromium executable was missing despite its launcher; the suite did not run locally. The deployed site was subsequently tested directly in a live desktop Chrome session.
- A LaTeX compile was attempted; this environment lacks the pdflatex format file. The TeX source is supplied, compilation remains unverified.

## Important limitations

Peak detection and size inversion are approximate; high strain, broad overlap, small thresholds, coarse steps and zero shifts can change assignments and estimates. Conditional SEs are not full experimental uncertainty. Reference matching against a fixed candidate list is not general unknown-phase identification. The approximated intensity model omits atomic form factors and many instrumental effects. Read README.md for mathematical assumptions and test scope.

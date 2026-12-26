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
- Native MathML provides in-page equation rendering; standalone equation source is in `equations.tex`.
- Local Playwright smoke suite exists, but Chromium executable was missing despite its launcher; the suite did not run locally. Browser confirmation is pending.
- A LaTeX compile was attempted; this environment lacks the pdflatex format file. The TeX source is supplied, compilation remains unverified.

## Important limitations

Peak detection and size inversion are approximate; high strain, broad overlap, small thresholds, coarse steps and zero shifts can change assignments and estimates. Conditional SEs are not full experimental uncertainty. Reference matching against a fixed candidate list is not general unknown-phase identification. The approximated intensity model omits atomic form factors and many instrumental effects. Read README.md for mathematical assumptions and test scope.

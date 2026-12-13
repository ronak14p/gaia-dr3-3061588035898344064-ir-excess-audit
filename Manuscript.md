# Mid-infrared localization near Gaia DR3 3061588035898344064

Ronak Patel · Avon Labs

### Abstract

We searched two disjoint draws of 250,000 nearby Gaia DR3 sources for red AllWISE counterparts. Of 159,891 eligible sources, 243 passed the photometric screen and 86 passed catalog vetting. Eleven fields placed both mid-infrared peaks within 3″ of the star. We report all eleven. Gaia DR3 3061588035898344064, a K7 dwarf at 249.7 pc, is the first target we would image. A fit including a northwest neighbor places the W3 peak 0.29″ from the star. Eight of 13 W4 exposures exceed signal-to-noise ratio 3, yet the fitted W4 position lies 2.30″ southeast. Unresolved emission from another source remains plausible. Across 754,340 distinct Gaia sources in four draws we confirm no new stellar excess.

![Selection counts](fig1-census.png)

Figure 1. Counts exclude seven Hephaistos benchmarks. Red denotes Stage 1 and vetted denotes Stage 2. The last column applies the population and companion checks available in each draw, before detailed field review. The pilot used a different warning scheme.

### The attribution problem

When two bands show a red source, which object emits the light? Contardo & Hogg (2024) searched for infrared excesses with Gaia, 2MASS and unWISE. Suazo et al. (2024) selected seven Hephaistos fields. Ren, Garrett & Siemion (2024, 2025) used radio observations to test for background contamination. Ren et al. (2026) examined archival evidence for contamination. In fields D and E, JWST separated galaxies that the pilot screen had missed (Zackrisson et al. 2026, Patel 2026a). Even two small offsets can therefore give a misleading association.

Here we extend Patel (2026b) by 500,000 draws, test the new leading field against its strongest predecessor, and preserve the failures as observing constraints. The ranking concerns the value of resolving each field. A high rank conveys no probability of a stellar origin.

---

## 1   Sampling and selection

### Four disjoint index intervals

Gaia assigns a single random_index to each DR3 source. The column is a permutation. In increasing index order the inclusive upper endpoint of each interval below is smaller than the next lower endpoint. A repeated source would need the same index in both intervals, which is impossible. Within-draw uniqueness follows from the archived distinct-source counts. The sum is 4,340 + 3 × 250,000 = 754,340 distinct DR3 identifiers. Unresolved multiples and shared infrared beams prevent interpreting this as a count of independent physical systems.

| Draw | Index interval | Raw | Strict parent | Eligible | Strict eligible |
|---|---|---|---|---|---|
| Pilot | 0–1,999,999 | 4,340 | 4,340 | 2,412 | 2,412 |
| Sample 1 | 2,000,000–53,512,994 | 250,000 | 112,036 | 95,861 | 63,426 |
| Sample 3 | 53,513,012–104,999,683 | 250,000 | 111,871 | 96,027 | 63,753 |
| Sample 2 | 1,760,201,809–1,811,709,498 | 250,000 | 112,283 | 63,864 | 63,864 |

Intervals bound the selections and need not be filled. Samples 1 and 3 run upward, Sample 2 downward. Seven comparison stars are excluded, including 2956570141274256512 inside the high interval before truncation. Sample 3 also returned zero ID matches against Sample 1. The proof uses archived bounds and counts. The compact release omits the full parent lists.

### Why Sample 2 has fewer eligible stars

All three large draws start at parallax > 3.3333 mas and parallax/error > 5. Distance is 1000/parallax in pc, so the 300 pc boundary is nominal. Only Sample 2 imposes the pilot parent cuts before eligibility, requiring parallax > 3.33333334 mas, significance > 10, 8 ≤ G ≤ 18 and measured BP−RP. Under these same cuts the Stage 1 counts for Samples 1, 2 and 3 are 90, 113 and 91. Their published or primary counts are 135, 113 and 130.

We propagate J2016.0 positions linearly to J2010.5. The nearest AllWISE match must lie within 1.5″, with Gaia RUWE < 1.4, cc_flags 0000, ext_flg 0, nb 1, na 0 and W1 and W2 S/N ≥ 10. Stage 1 adds W1−W3 ≥ 1 mag, W3 S/N ≥ 5 and W4 S/N ≥ 3. All seven comparison fields pass. Color outliers selected separately do not enter any count.

### Catalog and image vetoes

Sample 2 flags radio entries within 12″, detected optical neighbors at 2–6″ and selected background, variable and stellar classes within 6″. Eight of 45 unflagged fields lack usable Pan-STARRS or Legacy detections. Samples 1 and 3 also require optical detections, CatWISE and unWISE matches, a spectral fit and ≥10 visits over ≥8 yr. They veto additional blends and variability. Two Sample 3 hits have incomplete evidence without a decisive flag. Both stay outside Stage 2. The selection differences persist after matching the parent cuts.

---

## 2   The field of J072650.13-020830.4

Gaia DR3 3061588035898344064 lies at Galactic latitude +6.88°. Its parallax is 4.005 ± 0.021 mas. Pan-STARRS resolves a star 7.7″ northwest. The AllWISE screen gives W3 and W4 radii of 0.56″ and 0.90″. A model that allows flux at both optical positions changes the interpretation.

![Optical and infrared fields](fig2-finder.png)

Figure 2. North up, east left. Crosshairs mark Gaia propagated to J2010.5. The ring marks the neighbor. The top panels span 60″ and the lower images span 5′, with separate asinh stretches. Lower right shows fits relative to Gaia and the 95th-percentile recovery circles for isolated injections. The orange W4 center falls outside its circle.

### A position that depends on the model

The free-width W4 fit gives 1.61″. A fixed-width fit gives 1.74″ alone and 2.30″ with the northwest neighbor. Its east and north components are +1.84″ and −1.37″. Adding fainter optical positions moves the radius to 3.18″. Optical priors can absorb flux spuriously. This range shows the sensitivity to deblending.

The masked W3–W4 correlation rises from 0.506 over 90″ to 0.654 over 5′. Both structured dust and unresolved sources can correlate the maps. No released Legacy DR10 south brick covered this field in the archive check. A missing galaxy identification offers little protection against a blend.

---

## 3   What the optical spectrum establishes

The LAMOST DR5 spectrum 88601145 gives type K7 (see Cui et al. 2012 and Luo et al. 2015 for the instrument and survey). DR11 catalog (V/162) observation 939715012 matches the exact Gaia ID and gives 4061 K, log g = 4.61 in cgs units and radial velocity +30.31 km/s. The dwarf classification is consistent with that gravity. The DR5 velocity of +27.0 ± 6.0 km/s and Gaia value of +33.64 ± 4.28 km/s agree within their errors. Only DR5 spectral pixels were available here.

![Line windows and astrometry](fig3-spectrum-motion.png)

Figure 3. Left and middle show rest-frame DR5 flux relative to linear continua. Shading spans ±5 Å around 6564.61 and 6709.65 Å in vacuum. Right shows NEOWISE visit medians after removing Gaia motion, an intercept and an alternating visit term. The fitted slope is positive.

We fit continua 9–22 Å from each center. Equivalent widths, positive for absorption, are +0.17 ± 0.17 Å for Hα and −0.10 ± 0.22 Å for the Li region. Errors use 4,000 independent Gaussian noise draws from inverse variances. Neither Hα emission nor lithium absorption is significant. Six pixels per window, blending and uncertain continua limit any age inference. The expanded BANYAN Σ model with Gaia velocity assigns 99.78% weight to the field. Youth outside modeled groups remains possible.

The AllWISE exposure counters give 8/13 W4 frames above S/N 3. Of 12 rows with usable W4 magnitude errors, eight also pass the approximate test 1.085736/error > 3. These rows span less than 1.13 days. They cannot establish long-term persistence.

### Proper motion at shorter wavelengths

The CatWISE minus Gaia discrepancy norm falls from 3.39 to 1.42 after tile correction. Relative to 200 local comparisons it is 1.45. We subtract the per-axis median raw difference and scale by 1.4826 times the median absolute deviation (MAD) before taking the vector length. Same-tile controls within 1000″ require W1 < 15.5, within 1.5 mag of the target, G < 19, RUWE < 1.4, a match within 0.75″ and the next qualifying star beyond 5″.

NEOWISE north motion differs from Gaia by +3.96 ± 1.53 mas/yr. This formal slope error treats visits as independent. Alternate scan geometry, frame errors or blending could contribute. W2 also drifts by +0.0035 mag/yr in the screening series. CatWISE and NEOWISE share observations. Neither measures the motion of the W3 or W4 emitter.

---

## 4   A direct test against the earlier candidate

We remeasured Gaia DR3 133847437396606720 (AllWISE J024249.33+330020.5, Patel 2026b) with the same procedure as 3061. Short labels use the leading Gaia digits. Pairs below are W3 / W4. The benchmark has weaker W4 evidence but a smaller fitted W4 radius and quieter wide field.

| Diagnostic | 3061 | 1338 |
|---|---|---|
| AllWISE S/N | 14.1 / 9.2 | 12.9 / 3.3 |
| Exposures with S/N > 3 | 12 of 13 / 8 of 13 | 11 of 11 / 0 of 11 |
| Local contrast in scaled MADs | 14.24 / 10.62 | 11.33 / 3.05 |
| Screen radius (″) | 0.56 / 0.90 | 1.35 / 0.56 |
| Free FWHM (″) | 11.20 / 16.91 | 11.65 / 18.15 |
| Neighbor fit (″) | 0.29 / 2.30 | 1.30 / 0.70 |
| Isolated recovery p95 (″) | 1.28 / 1.81 | 1.08 / unbounded |
| Masked correlation, 90″ / 5′ | 0.506 / 0.654 | 0.529 / 0.347 |
| Local CatWISE norm (controls) | 1.45 (200) | 2.19 (79) |
| Image criteria met | 9 of 10 | 7 of 10 |

![Recovery curves](fig4-recovery.png)

Figure 4. Each curve uses 138 isolated injections. Symbols locate the actual neighbor fits against those distributions. The dotted line marks 95%. Seven failed or boundary W4 recoveries for 1338 prevent a finite 95th percentile. The truncated axes omit the largest radii.

### What earns a point

The post hoc score gives one point for each S/N cut (≥10, ≥5), W3 detections in at least half the frames, ≥3 W4 detections, contrast ≥5 per band, and compactness per band (free radius <3″ and FWHM 9–13″ or 14–21″). The final two require absolute masked 90″ correlation <0.8 and both neighbor radii <2″. Only the last fails for 3061. Three related W4 tests fail for 1338. These correlated criteria favor repeatability. They carry no likelihood interpretation and apply only to this comparison and Sample 2.

---

## 5   Every new two-band localization

Coordinates are ICRS degrees at J2016.0. The table includes all eleven fields before the final companion checks. The electronic table retains full precision, flags, fitted thermal parameters and the two original offsets. Short labels below follow the table.

| Gaia DR3 | AllWISE | RA | Dec | pc |
|---|---|---|---|---|
| 3061588035898344064 | J072650.13-020830.4 | 111.708914 | −2.141816 | 249.7 |
| 6074647919231574272 | J123517.98-534944.0 | 188.824809 | −53.828920 | 136.7 |
| 4170606036910786304 | J180248.03-080305.3 | 270.700167 | −8.051528 | 158.1 |
| 2065388616613489408 | J204949.62+410720.9 | 312.456736 | +41.122436 | 211.2 |
| 5493239364584755584 | J074634.71-501440.3 | 116.644642 | −50.244513 | 256.9 |
| 1171657668076248960 | J144511.13+064712.3 | 221.296371 | +6.786711 | 239.3 |
| 3335624502910419968 | J055651.83+090833.3 | 89.216015 | +9.142507 | 190.2 |
| 5259337915248532992 | J100202.43-565615.5 | 150.510015 | −56.937666 | 164.3 |
| 5527981114526197504 | J082101.27-401223.3 | 125.255283 | −40.206433 | 268.6 |
| 5341398767337270016 | J115135.26-591422.7 | 177.896654 | −59.239690 | 81.2 |
| 6000797811981002240 | J151953.21-433330.6 | 229.971843 | −43.558802 | 149.1 |

### Sample 2   /   One priority among five

3061 remains unresolved. For 6074, Luhman’s Sco-Cen census matches the Gaia ID and identifies a full disk by WISE designation and photometry. SigMA (Ratzenböck et al. 2023) assigns σ Cen in Lower Centaurus Crux. SPYGLASS IV gives SCYA 103 with weight 0.99995. We remove this known disk despite its image score of 8/10.

4170 lies on a ridge with masked 90″ correlation 0.987 and W4 contrast 2.44. For 2065 a diffuse gradient gives 0.978 and contrasts 1.84 / 2.55. Both fields reach the free-width ceilings. For 5493 the correlation is 0.957, W4 contrast 1.91 and W4 detections 0/24. Only a weak W3 question remains.

### Sample 3   /   A blend and five exclusions

1171 merits separate deblending (Section 6). A ridge crosses 3335, with unmasked 5′ correlation 0.908 and W3 radius 2.56″ against 1.86″ recovery p95. For 5259 the correlation is 0.879 and p95 reaches 6.75″. For 5527 the correlation is 0.891 and the 5.01″ W3 solution hits an axis bound. Cirrus or crowding compromises all three.

5341 and 6000 pass the peak test but have Gaia neighbors 5341398767324724864 at 4.51″ and 6000797807690012160 at 3.49″ respectively. A 2–6″ companion veto removes both. These are projected neighbors with no demonstrated physical association.

---

## 6   How a blend can pass the screen

### A second source southwest of 1171

At b = +56.20°, 1171 has 18/23 W3 and 3/23 W4 detections. In Legacy Surveys DR10 brick 2213p067 the REX component 1795 lies 6.51″ southwest of PSF component 1817. Their W3 fluxes are 203.78 and 436.58 AB nanomaggies, with formal S/N 7.96 and 17.70. The neighbor contributes 31.8% of the pair. Both rows carry a stellar mask. REX describes a shape and does not establish a galaxy redshift.

The W3 radius falls from 2.72″ alone to 0.75″ in a signed multi-source fit and 0.95″ with a single nonnegative neighbor. The fixed prior is 6.91″ from the propagated star. One northwest amplitude in the signed fit is negative. Of 138 paired injections, 27 yield a radius at least as large as 0.95″ (p95 = 1.28″). The simulation assumes the same neighbor used for recovery. It leaves additional faint sources unconstrained. Nearby W4 components have large opposing fitted fluxes, making the W4 allocation unstable.

NEOWISE north motion differs from Gaia by +7.52 ± 1.43 mas/yr. A stationary contaminant carrying 3.4% or 6.0% of the two short-wave fluxes would dilute the Gaia north motion of −61.73 mas/yr by only about 2–4 mas/yr. Calibration and more complex blends remain possible. The missing Gaia–AllWISE best-neighbor link adds caution. We retain 1171 as a secondary target for resolving the field.

### Measurement conventions and stress tests

For all three large draws, plane-subtracted Gaussian filters on AllWISE cutouts search a 0.25″ grid around propagated Gaia positions. We require both radial offsets strictly below 3″ after Stage 2. Grid spacing gives no positional uncertainty. For Sample 2 and 1338 the contrast filter has nominal FWHM 6.5″ / 12″ and a 30–140″ comparison annulus. We divide the median-subtracted response by 1.4826 MAD. Truncating at 1.3, 1.8 and 2.4 nominal widths gives contrasts above 14 and 10 for 3061. Correlations use 1.5″ pixels, Gaussian smoothing with σ = 7.5″ and, where specified, a central 20″ mask after smoothing.

Free circular Gaussians plus a plane use 1.8 nominal widths in radius. The main comparison projects out a plane, fixes widths to 11″ / 17″ and fits nonnegative amplitudes inside 18″ / 26″ with central coordinates bounded at ±5″. Gaia and unWISE priors at 2–12″ merge within 2.1″. Sample 3 instead uses signed W3 fits with 1.2″ merging or DR10 priors at 1171. Its recovery scales are specific to that estimator.

For Figure 4 we inject one Gaussian at a time at the fitted amplitude, 32–142″ away on a 15-pixel grid. Isolated recovery allows ±9″ per axis. Amplitude losses and boundary fits rank beyond finite radii. The 132nd ordered radius of 138 gives p95 by nearest rank. Shared sky, imperfect profile shapes and registration errors preclude treating these scales as confidence circles.

---

## 7   Incidence and the limits of attribution

The table gives one-sided 95% Clopper–Pearson upper bounds per million trials. L counts two-band localizations before population checks. R counts retained fields before detailed review. The pilot’s sole hit, 6032351214424816896, has offsets 6.56″ and 8.00″. It contributes zero to both endpoints. C denotes newly confirmed stellar excesses, excluding previously cataloged disks.

| Group | L / R | L eligible | L raw | R eligible | C eligible | C raw |
|---|---|---|---|---|---|---|
| Pilot | 0 / 0 | 1241.24 | 690.02 | 1241.24 | 1241.24 | 690.02 |
| Sample 1 | 6 / 5 | 123.53 | 47.37 | 109.67 | 31.25 | 11.98 |
| Sample 2 | 5 / 5 | 164.61 | 42.05 | 164.61 | 46.91 | 11.98 |
| Sample 3 | 6 / 4 | 123.32 | 47.37 | 95.32 | 31.20 | 11.98 |
| New draws | 11 / 9 | 113.87 | 36.41 | 98.22 | 18.74 | 5.99 |
| All draws | 17 / 14 | 98.77 | 33.80 | 84.78 | 11.60 | 3.97 |

For k successes in n independent equal-probability trials the upper endpoint is the 0.95 quantile of Beta(k + 1, n − k), or 1 − exp[ln(0.05)/n] for k = 0. The new denominators are 159,891 eligible and 500,000 raw. Cumulative denominators are 258,164 and 754,340. Machine-readable fractions include Stage 1 and available Stage 2 results.

Exact coverage pertains to that binomial model. Pooled values are hypothetical common-rate benchmarks because selection, crowding and coverage differ. Shared beams can violate independence. No uniform confirmation experiment was performed. Zero confirmations describe the present audit yield only. These calculations cannot limit the incidence of dust, technological structures or other intrinsic populations.

### The energy budget if the light belongs to 3061

For 3061, Ks and W1 through W4 are 11.658, 11.598, 11.643, 10.298 and 7.387 mag. The archived model uses a 4371 K Gaia reference, distinct from the spectroscopic value, plus a thermal component. Logarithmic grids span 81 temperatures (60–800 K) and 151 fractional luminosities γ (0.00001–1). For gray emission the median is 153 K (central 95% grid range 126–186 K) and γ = 2.15% (1.36–3.41%). Weighting emissivity by frequency shifts the medians to 131 K and 1.85%.

The gray fit lowers χ² by 48.60 relative to the stellar template. Selection on the same colors, template uncertainties and the common-host assumption prevent a significance claim. Even if the flux follows the dwarf, ordinary circumstellar dust remains plausible. There is no evidence here for extraterrestrial technology.

---

## 8   A test that could reject the association

Obtain subarcsecond images at 10–15 and 20–25 μm, tied to contemporaneous optical or near-infrared positions. Include the northwest neighbor of 3061 and the southeast W4 displacement. Register each band with field sources and publish the error budget. Fit the stellar position, the displaced component and the local background jointly. Inject sources at the measured contrasts and separations to establish detection limits.

If a resolved offset component accounts for the excess while the star is photospheric, reject the single-host interpretation. If both bands coincide within calibrated errors, test common motion at a later epoch. Gaia predicts about 12 mas/yr, only 60 mas in five years. A useful baseline requires registration errors well below the accumulated displacement. Repeat high-resolution optical spectra for radial-velocity changes, line doubling, Hα and lithium. A spectroscopic companion could alter the stellar template but cannot itself locate the mid-infrared light.

### Search scope and data access

On 13 December 2026 the recorded identifier searches returned zero arXiv, OpenAlex and Zenodo hits and no match in the Skydex text index for the leading field. The SIMBAD 10″ and VSX 15″ searches were empty. ExoFOP lists TIC 64572921 with zero TOIs, community TOIs, stellar companions or imaging entries in the response. NED returned HTTP 503 for the 15″ search. Aliases, unpublished work and incomplete indexing preclude a claim of priority.

The accompanying tables, images and scripts preserve the measured inputs to the comparisons, including negative outcomes. We acknowledge ESA Gaia and DPAC, NASA/IPAC IRSA, WISE, NEOWISE, 2MASS, Pan-STARRS, LAMOST, Legacy Surveys, CDS and the contributing catalog teams. The run receipt specifies the scope of offline verification.

### References and data documentation

- [Patel, R. (2026a). Where is the excess? Zenodo. doi 10.5281/zenodo.25165126](https://doi.org/10.5281/zenodo.25165126)

- [Patel, R. (2026b). Which star owns the infrared excess? Zenodo. doi 10.5281/zenodo.25166661](https://doi.org/10.5281/zenodo.25166661)

- [Contardo & Hogg (2024). FGK star excesses. AJ 168, 157. doi 10.3847/1538-3881/ad6b90](https://doi.org/10.3847/1538-3881/ad6b90)

- [Suazo et al. (2024). Project Hephaistos II. MNRAS 531, 695. doi 10.1093/mnras/stae1186](https://doi.org/10.1093/mnras/stae1186)

- [Ren, Garrett & Siemion (2024). Hephaistos. RNAAS 8, 145. doi 10.3847/2515-5172/ad5017](https://doi.org/10.3847/2515-5172/ad5017)

- [Ren, Garrett & Siemion (2025). Candidate G. MNRASL 538, L56. doi 10.1093/mnrasl/slaf006](https://doi.org/10.1093/mnrasl/slaf006)

- [Ren et al. (2026). Archival diagnostics for potential background contaminants. arXiv 2607.03619](https://arxiv.org/abs/2607.03619)

- [Zackrisson et al. (2026). Project Hephaistos IV. JWST observations. arXiv 2607.09460](https://arxiv.org/abs/2607.09460)

- [Cui et al. (2012). The LAMOST telescope. RAA 12, 1197.](https://doi.org/10.1088/1674-4527/12/9/003)

- [Luo et al. (2015). The LAMOST regular survey. RAA 15, 1095.](https://doi.org/10.1088/1674-4527/15/8/002)

- [LAMOST. DR5 spectrum 88601145 and DR11 catalog, VizieR V/162.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=V/162)

- [Luhman (2022). Circumstellar disks in Sco-Cen. AJ 163, 25. See also AJ 163, 24.](https://arxiv.org/abs/2111.13939)

- [Ratzenböck et al. (2023). SigMA clusters in Sco-Cen. A&A 677, A59. VizieR J/A+A/677/A59.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/677/A59)

- [Kerr et al. (2023). SPYGLASS IV. ApJ 954, 134. VizieR J/ApJ/954/134.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/954/134)

- [Gagné et al. (2018). BANYAN Σ. ApJ 856, 23. Expanded models and software.](https://github.com/jgagneastro/banyan_sigma)

- [ESA. Gaia DR3 data model, §20.1.1. Random index and source identifiers.](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html)

- [IRSA. AllWISE Explanatory Supplement, §II.1.a. Profile fits and exposure counts.](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html)

# Mid-infrared localization near Gaia DR3 3061588035898344064

Ronak Patel · Avon Labs

[Read the paper](Manuscript.pdf) · [Text and tables](Manuscript.md) · [Verification record](RUN_RECEIPT.md) · [Rights](LICENSE)

The two new draws contain 500,000 Gaia DR3 sources. Of 159,891 eligible sources, 243 passed the photometric screen, 86 passed catalog vetting, and 11 placed both W3 and W4 peaks within 3″. Eight of 13 W4 exposures exceed S/N 3 near the leading K7 dwarf. The neighbor fit shifts W4 southeast by 2.30″. The source of that light remains unresolved. No new stellar excess is confirmed.

## Reproduce the numerical checks

Start in the unchanged package directory with Python 3.11 or later, using its standard library. The checks work offline. They expect exactly the distributed files, apart from Git metadata. Keep any environments, logs or extra notes outside this directory.

```sh
sha256sum -c SHA256SUMS.txt
python3 verify_primary.py
python3 verify_independent.py
```

For pixel and spectral replay, install the versions in [requirements.txt](requirements.txt) in a separate environment. The following commands need no network after installation. Run builds in a copy since they replace derived files. The PDF build needs Poppler's pdftotext. Fonts and library versions can change output hashes.

```sh
python3 refit.py
python3 figures.py
python3 paper_pdf.py
```

## Catalogs

- [All eleven localizations](forensic_candidates.csv) include both early companion vetoes and the detailed review of the other nine. A blank fit means no such measurement was used. An empty p95 on a fitted field denotes an unbounded recovery percentile.
- [Sample 2 Stage 2](draw2_stage2_45.csv) and [Sample 3 Stage 2](draw3_stage2_41.csv) include the 40 and 35 fields that subsequently failed a displacement cut.
- The complete primary photometric hits are in [Sample 1](data/sample1_hits.csv), [Sample 2](data/sample2_hits.csv) and [Sample 3](data/sample3_hits.csv). The [pilot](data/pilot.csv) gives the nearest-match selection inputs for all 4,340 random sources. Missing matches have separation 999. [Pilot hit](data/pilot_hit.json) identifies the sole photometric hit.
- [Census](data/census.json) contains inclusive index envelopes, parent counts, seven excluded IDs and Sample 3 page bounds. Strict columns impose the pilot parent cuts. [Limits](data/limits.csv) gives one-sided 95% upper fractions, before multiplication by one million. New combines Samples 2 and 3. All includes the pilot and Samples 1–3. No Stage 2 definition is assigned to the pilot.

Read all Gaia identifiers as decimal text. Coordinates are ICRS degrees at J2016.0, b is Galactic latitude in degrees, parallax is in mas, distance is in pc, and G, BP−RP and profile photometry are in magnitudes. Separations, fitted radii and grid displacements are in arcseconds. The screen uses the J2010.5 position. Keep the grid offsets separate from the later neighbor fits. The photometric quality columns follow Gaia DR3 and AllWISE conventions.

Stage 2 records passage before displacement and final population checks. Localized requires Stage 2 and both offsets strictly below 3″. Retained is the catalog result before field review, so a known disk discovered later in Sample 2 remains counted there. Flags and gaps retain later vetoes and missing evidence. Blank entries record no such flag or measurement. The thermal columns give the gray-model median temperature in K and fractional luminosity conditional on a common host.

## Evidence

- [Imaging](data/imaging.json) and [frame counters](data/frames.json) cover Sample 2 plus the remeasured 1338 comparison. Each two-band vector follows W3, W4. Positions are east and north offsets. Correlation pairs are unmasked then masked. The 90″ and 300″ keys refer to square side lengths. Recovery radii are the 50th, 90th, 95th and 99th percentiles. A null means losses prevent a finite value.
- The four injection CSVs carry pixel centers, recovered displacements, radius and amplitude. The two controls files contain raw CatWISE minus Gaia components in mas/yr. The two visit tables contain MJD, frame counts, W1 and W2 medians and scaled scatter, and sky coordinates. The [epoch table](data/epochs.csv) includes missing magnitude errors, which do not enter the repeatability proxy.
- [Stellar measurements](data/star.json), [rest-frame spectrum](data/spectrum.csv), [expanded priors](data/priors.json) and the three FITS cutouts support Figures 2 and 3. The spectrum stores a vacuum wavelength interval in Å, original flux and inverse variance. RV is in km/s. Each line triple gives equivalent width, formal scatter in Å and pixel count.
- [Environment](data/environment.json) includes the Sample 3 signed fits, unmasked correlations, both Gaia neighbors, DR10 photometry and paired injections for 1171. Paired percentiles use linear interpolation. The paired model and the isolated comparison use different priors and recovery rules. [Disk](data/disk.json) summarizes the published association. [Search](data/search.json) records the limited identifier and cone checks.
- [Provenance](data/provenance.json) records SHA-256 values for upstream result summaries in Sample 1–3 order and for upstream manifests in pilot, Sample 1–3 order. These identify the inputs and do not replace the distributed file checksums.

# Verification record

Ronak Patel · Avon Labs · 13 December 2026

## Result

Nine US Letter pages, four figures, 11 new two-band localizations, 86 Stage 2 records and 56 one-sided upper limits. The main PDF contains 1,926,258 bytes. Its SHA-256 is `e25d4591b9f6dd7415ba292873823a30eeb99086e99e8334ab6b95e0c47f0d2c`.

| Check | Result |
|---|---|
| Input files checked against source manifests | Sample 2, 842/842. Sample 3, 575/575. |
| Primary verifier | Exit 0. All 36 negative controls rejected. |
| Independent verifier | Exit 0. All 32 negative controls rejected. |
| Numerical refit | Both centers, six contrasts, four correlations and two line measurements reproduced. |
| Figures | All four regenerated and visually inspected. |
| PDF | All nine rendered pages inspected. Embedded images at 285 pixels per inch. |
| Text and file checks | Zero literal asterisks in extracted PDF text. Verified the nine-page layout. |

The root checksum file covers every distributed file except itself. Python 3.14.8 was used for these checks. Each verifier validates the manifest and then runs its own positive and negative tests. Negative controls modify the already loaded science inputs in memory and exercise the relevant calculations again. They receive no credit for a failed hash check. Verifiers restore the original value after every trial.

## Methods checked

The primary verifier replays eligibility on the pilot and Stage 1 cuts on all supplied hits, reconstructs later vetoes from their labels and checks the two Stage 2 tables and the localization ledger. It bisects the binomial CDF using a forward recurrence. The second verifier uses ID sets, integer quarter-arcsecond squared distances and a 42-digit decimal probability sum starting at the observed count and working toward zero. It checks every published rate against the 0.05 lower tail and cross-checks the manuscript table. Stored limits were initialized from beta quantiles and refined with a 48-digit decimal Newton solve. Additional printed digits support numerical tests and convey no extra observational precision.

The comparison replays exposure counts and image scores, radius order statistics, local motion normalization and visit fits. Removing parity means and differencing within parity yield separate estimates of the north slope. The independent verifier also integrates the line regions. The optional numerical refit uses the FITS world coordinates, a plane projection, nonnegative fluxes and nonlinear central positions. It reproduces W3 (−0.2442, +0.1632)″ and W4 (+1.8445, −1.3741)″. The masked correlations are 0.505732 and 0.654227. The DR5 spectral replay uses 4,000 noise realizations with seed 573.

## Inputs and scope

The earlier audits are [Patel 2026a](https://doi.org/10.5281/zenodo.25165126) and [Patel 2026b](https://doi.org/10.5281/zenodo.25166661). The analysis used the archived papers and tables. The pilot nearest matches were reconstructed from the Gaia and AllWISE rows using the pilot decimal-string ordering after its seven controls. The three larger hit tables retain only primary photometric hits. The two new survivor tables matched their separate forensic inputs byte for byte. Sample 3 triage also matched byte for byte. Independent catalog inventories and the selection reports supplied the large-draw bounds and aggregate eligibility counts.

Both verifiers check those archived totals, index separation and the supplied rows. Neither repeats a 750,000-row catalog acquisition or recomputes large-draw eligibility from missing non-hit rows. The disjointness argument is conditional on the recorded draw counts and bounds. The repeated benchmark and the seven calibration fields do not add to the raw totals.

The full survey queries, original population classifiers, thermal grid fitting, catalog matching outside the supplied samples, injection generation and BANYAN Σ inference are upstream measurements. Their archived outputs are tested here. Pixel replay covers the priority target. Other fields use summarized measurements. The search record cannot establish novelty. NED was unavailable for the recorded request. Pooled limits require a common-rate binomial model, and no completeness or extraterrestrial inference is supported.

## Data references

- [Gaia DR3 source table](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) and [AllWISE exposure definitions](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html).
- [LAMOST DR5 observation 88601145](https://dr5.lamost.org/spectrum/fits/88601145) and [DR11 catalog V/162](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=V/162), observation 939715012.
- [Luhman membership](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/163/24/table1), [disk table](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/163/25/table1), [SigMA](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/677/A59) and [SPYGLASS IV](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/954/134/table1).
- [Legacy Surveys DR10](https://www.legacysurvey.org/dr10/files/) and [mask definitions](https://www.legacysurvey.org/dr10/bitmasks/). The PS1 i stack uses skycell 1260.045, 264 pixels. The two AllWISE intensity maps use tile 1119m016_ac51 and 0.106° cutouts at the Gaia position.

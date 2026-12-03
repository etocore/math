# CMS source and physical-matching audit

8 September 2026 (US Eastern). This audit separates available public metadata,
a printed theoretical-response transcription, unavailable numerical downloads,
and the unresolved physics map. It is NOT a real-CMS spectral fit.

## 1. The exact public record, rather than a search-results page

The record retrieved through the web tool is

- HEPData record `ins2835035`, record number `157866`.
- DOI `10.17182/hepdata.157866.v1`.
- Metadata endpoint: https://www.hepdata.net/record/ins2835035?format=json

Its metadata identify 24 data tables. The selected sector is W gamma. The three
linked tables needed for a sector-level measurement likelihood are:

| Role | Table DOI | Internal ID |
|---|---|---|
| W gamma Measurement | 10.17182/hepdata.157866.v1/t7 | 1754830 |
| W gamma Covariance matrix | 10.17182/hepdata.157866.v1/t8 | 1754831 |
| W gamma SMEFT parameterization | 10.17182/hepdata.157866.v1/t9 | 1754832 |

The record also links the original W gamma measurement:
https://www.hepdata.net/record/ins1978840

The exact advertised JSON endpoints are stored in
`data/cms/hepdata_manifest.json`. That file contains selected transcribed
metadata fields; it is not presented as a raw archived HTTP response.

## 2. A version inconsistency that must not be ignored

The accessible HEPData v1 metadata are linked to `CMS-PAS-SMP-24-003`, label the
item as a note, and describe 42 simultaneous Wilson-coefficient combinations.
They report last update 3 April 2025. The final official CMS publication page,
EPJC 86 (2026) 331, describes 43 simultaneous combinations:
https://cms-results.web.cern.ch/cms-results/public-results/publications/SMP-24-003/index.html

This is a concrete provenance discrepancy. It does NOT by itself prove that the
W gamma sector tables changed. It DOES mean that treating all preliminary-linked
and final supplementary products as interchangeable would be unjustified.
Before combining a measurement, covariance, and response, verify the bin order,
normalization, coefficient basis, source version and likelihood convention.

The printed final response below is kept separate from HEPData v1. No mixed-
version likelihood has been assembled.

## 3. What numerical material was actually read

The official primary-source Additional Table 10 was available as parsed PDF
text:
https://cms-results.web.cern.ch/cms-results/public-results/publications/SMP-24-003/CMS-SMP-24-003_Table-aux_010.pdf

It gives the LINEAR prediction for sigma/sigma_SM in 15 W gamma bins, spanning
three absolute-angle bins and five photon-pT bins, as a function of seven
Wilson coefficients. All 105 printed coefficient entries were transcribed into
`data/cms/wgamma_printed_response.json` with their original three-decimal
precision and row labels.

The local exact rational audit finds the transcribed 15-by-7 printed matrix has
rank 7. This is a statement about the PRINTED rounded matrix only. Rounding can
alter exact rank. It is not a covariance-weighted sensitivity assessment, not a
claim that seven physical directions are statistically resolved, and not a
matrix mapping spectral moments to observations.

The PDF screenshot and original-byte download could not be fetched in this
runtime. The transcription is based on readable parsed text, not an independent
visual comparison or a hash of the original PDF. That limitation is recorded in
the JSON. The audit checks dimensions, unique bins and exact rank of this
transcription; it cannot independently establish that transcription is flawless.

These are published THEORY RESPONSE numbers, not measured cross sections.

## 4. What retrieval did not succeed

The HEPData metadata expose the numerical measurement, covariance and response
links. Repeated direct table requests through the web tool failed. A bounded
container download also failed at DNS resolution:

    URLError: <urlopen error [Errno -3] Temporary failure in name resolution>

The actual attempt log is `results/cms_download_attempt.json`. No numeric
measurement vector or covariance matrix was recovered through those downloads.
We did not fill either with zeros, a diagonal approximation, or synthetic data.
This does not mean the public release lacks those files; it means this run did
not retrieve them.

`retrieve_cms.py` is an optional standard-library downloader which verifies
record/version/table IDs before and after acquiring the advertised table JSON,
rejects empty/metadata-only payloads, and records raw-byte digests on success.
It has only local validation tests here; no successful online table-download
execution is claimed. Its format gate is not a complete numerical-table parser.

## 5. The unsolved physical map is more important than the download

The CMS response has Wilson coefficients theta as its input. A PSD spectral
certificate has moments m of a justified positive spectral measure as input.
They are not the same coordinate space.

Even in a linearized schematic expression

    mu(theta)=b + D_CMS theta,

the required relation would be something like

    theta = M m + N nu,
    R = D_CMS M,   B = D_CMS N.

The physical matching matrix M is NOT provided by a generic Wilson-coefficient
parameterization. It must follow from a specific amplitude or response, with
correct spin/polarization and crossing structure, subtractions of known light
contributions, normalization, and scale conventions. Extra nuisance restrictions
must be explicit. A set of different dimension-6 operators is not a list of
consecutive moments of one response.

Cross sections include squared amplitudes, interference, acceptance/bin
integration, and sometimes detector-level information. The actual CMS combined
analysis includes linear/quadratic SMEFT treatments and hybrid likelihood
components. A constant R and one Gaussian ellipsoid are not exact descriptions
of the whole release by default. A Taylor linearization only becomes a valid
uniform certificate after its remainder is bounded over the declared admissible
model class. Errors in simulated response coefficients also need coverage.

Primary analysis:
https://link.springer.com/article/10.1140/epjc/s10052-025-14997-y
Background on matrix-moment dispersion/UV assumptions:
https://arxiv.org/html/2411.11964v1

No such M or uniform remainder has been derived in this package. Therefore
neither the source response rank nor a successful linear algebra test can be
interpreted as a heavy-mass interval or positive BSM spectral signal.

## 6. Correct status labels

Current real-data status:

    NOT_RUN: missing verified physical map and numerical measurement payloads.

That is not `UNIDENTIFIABLE`: inability to construct a map or download a file
is not a proof that the experiment lacks information. It is not `COUNTERMODEL`:
no positive spectrum has been checked against the actual CMS likelihood. It is
not `CERTIFIED`: no CMS mass window or required spectral content has been found.

The separate synthetic examples do have exactly checked model and witness
statements. Their files are in `examples/`, never mixed with `data/cms/`.

A future collider use should also test whether a zero new-physics measure with
the known Standard Model offset is compatible. If so, no valid positivity-based
method can force positive new-physics spectral weight. We have not run that
compatibility test on CMS data and make no claim about its numerical outcome.

## 7. What this work genuinely supplies

A correct conditional linear-observation theorem; a finite exact checker that
handles non-injective maps and positive-polynomial residuals; explicit controls
showing why row-space failure is not the same as physical impossibility; and
source/version bookkeeping for a concrete CMS sector.

This closes an implementation/mathematical-interface gap. It does not close the
physics-matching gap. The previous conversation's claim that this theorem alone
would make SMP-24-003 directly usable was too strong.

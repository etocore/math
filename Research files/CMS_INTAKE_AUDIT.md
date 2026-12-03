# CMS intake: source identification is complete; the physics bridge is not

Research audit, 8 September 2026 (US Eastern). Retrieval log uses UTC.

## 1. The exact source we could inspect

The inspected HEPData record is

- record: https://www.hepdata.net/record/ins2835035
- metadata: https://www.hepdata.net/record/ins2835035?format=json
- HEPData record ID: 157866; INSPIRE ID: 2835035
- versioned DOI: 10.17182/hepdata.157866.v1
- visible journal label: CMS-PAS-SMP-24-003
- visible version and version_count: 1 and 1
- visible last_updated: Thu, 03 Apr 2025 13:26:08 GMT

The three W-gamma tables are explicitly listed together:

| Numerical export sought | DOI | Internal table ID |
|---|---|---:|
| W gamma Measurement | 10.17182/hepdata.157866.v1/t7 | 1754830 |
| W gamma Covariance matrix | 10.17182/hepdata.157866.v1/t8 | 1754831 |
| W gamma SMEFT parameterization | 10.17182/hepdata.157866.v1/t9 | 1754832 |

This is a concrete release, not a HEPData search-results page. Its metadata names
exports and describes them; it does NOT contain their numerical entries.
The original W-gamma measurement is linked as HEPData record ins1978840.

The official later publication is
https://cms-results.web.cern.ch/cms-results/public-results/publications/SMP-24-003/index.html
and https://arxiv.org/html/2504.02958v2 (dated 2 April 2026).
The HEPData v1 abstract reports 42 simultaneous combinations; the later paper
reports 43. Do not merge these into one numerical dataset without checking their
version relationship. The observation here is a metadata discrepancy, not a
claim that the earlier inputs are unusable or that all their numbers changed.

## 2. What was, and was not, acquired

Web browsing returned the record metadata, including the names, IDs, and export
URLs above. Attempts to retrieve the individual numerical exports through the
browser failed. Container acquisition also failed at DNS resolution before any
numerical table was retrieved. The exact bounded downloader attempt is preserved
in data/cms_raw/fetch_status.json and artifacts/cms_fetch_log.txt.

**No numerical CMS covariance matrix, response matrix, or measurement vector is
included in this package. No numerical CMS rank, fit, chi-squared, spectral
window, or particle-mass result has been computed.** A failure to retrieve data
is not a result about its information content.

The file data/cms_metadata_extract.json is a small manually transcribed extract
of inspected metadata, explicitly marked as such. It is not the original server
JSON and not a checksum-verified copy of a numerical release. The offline tests
in test_intake.py use synthetic metadata fixtures only.

The downloader fetches three exports atomically, records exact byte hashes, and
checks the v1 identity both before and after download. It does not parse unknown
numerical fields into a guessed moment schema. Successful acquisition, when
networking is available, would still not complete the physics work below.

## 3. The physical map that is still missing

The publication's Section 0.5, equations (6)-(7), parameterizes cross sections in
Wilson coefficients. Suppressing bin/channel indices and writing w_j=c_j/Lambda^2:

    sigma_i(w) = sigma_SM,i [1 + sum_j A_ij w_j
                               + sum_jk B_ijk w_j w_k].

The linear term is SM-BSM interference, not a positive spectral measure in
itself. The paper discusses the truncation to linear order and its consistency
limits. Positivity of an underlying spectral representation does not follow
from the availability of this response parameterization.

A possible justified route would separately derive, for a specified physical
class, a relation of the form

    w = w_known + M m + (explicitly bounded matching remainder),

where m are moments of a SPECIFIED positive spectral measure. At linear order,
for absolute cross sections the moment response would then be

    R = diag(sigma_SM) A M,
    b = sigma_SM + diag(sigma_SM) A w_known.

For appropriately defined ratios to a fixed SM prediction, it would instead be
R=AM, with the corresponding offset. SM prediction errors, ratio normalization,
correlations, matching errors, crossing/subtractions, and other nuisance
contributions must be treated consistently. Quadratic terms require an explicit
bound over the proposed parameter domain, or a different, nonlinear certificate.
They cannot be silently discarded and still counted as an exact input theorem.

The M above has NOT been derived for W-gamma, vector-boson scattering, or the
full CMS global fit in this project. W-gamma was selected because its release
lists a measurement/covariance/parameterization triplet, not because it has
already been established as a positive spectral channel.

**Therefore the earlier suggestion that implementing y=Rm automatically makes
SMP-24-003 directly usable was too strong.** The mathematical extension solves
the incomplete-observation issue conditional on a map. It does not supply the
map, introduce unmeasured high-order coefficients, or certify EFT truncation.

## 4. Another assumption to preserve: nuisance directions are not zeros

In Section 0.7 of the later paper, CMS retains 43 PCA directions out of 64 and
fixes 21 less-sensitive directions to their SM values. The cutoff is described
as a sensitivity choice. Those directions are not thereby proved to be exact
algebraic null directions, nor are they known to be zero physically.

A spectral certificate using those profiled/fixed-direction results must either
inherit that constraint explicitly or work with a likelihood/response that
retains or independently bounds the omitted directions. Our new checker supports
unbounded linear nuisance directions Nnu and requires N^T z=0 for a lower-bound
witness to ignore them. This is a mathematical capability, not a completed
reconstruction of the CMS nuisance model.

## 5. Readiness and the next physics decision

| Component | Actual status |
|---|---|
| Versioned source and W-gamma table triplet | Identified in official HEPData metadata |
| Numerical tables in local runtime | Not acquired; bounded attempt failed |
| Raw table normalization and covariance audit | Not performed without numerical tables |
| Wilson-coefficient response | Published structure inspected; numerical A not downloaded |
| Positive-spectrum-to-Wilson matching M | Not derived |
| EFT/model-error and statistical coverage contract | Not established |
| Rectangular mathematical witness checker | Implemented and tested on declared synthetic inputs |
| A CERN spectral certificate | Not produced |

The next physics deliverable is a derivation or an explicit obstruction for M in
one specified sector. If that matching cannot support the desired spectral
question, change the physical target rather than force the table into the
moment model. Running a linear solver on the table without M would answer a
Wilson-coefficient question, not our unknown-state-count spectral question.

## Primary sources inspected

1. HEPData metadata and versioned release as linked above.
2. CMS, 'Combined effective field theory interpretation of Higgs boson,
   electroweak vector boson, top quark, and multijet measurements',
   https://arxiv.org/html/2504.02958v2 , Sections 0.5-0.7 and reference 40.
3. CMS official SMP-24-003 publication page linked above.

This audit does not claim an exhaustive search of CERN data or a proof that no
usable public dataset exists. It distinguishes identified sources, failed
acquisition, and the still-unproved physical interpretation.

## First numerical gate once a physical class is specified

For a model in which Sigma is a separate, positive new-physics spectral
contribution, the zero-measure candidate should be tested before asking for
positive mass windows. If it fits, the observations do not force nonzero spectral
weight in any BSM window within that contract. This package implements that
preflight on synthetic inputs. It has NOT evaluated whether the real CMS
measurements admit that candidate. An excess in a published cross section
alone would also not establish that a positive PSD-moment matching exists.

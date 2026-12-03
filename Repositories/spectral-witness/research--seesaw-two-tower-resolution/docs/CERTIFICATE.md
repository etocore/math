# Version-1 certificate contract

## Observation model

There are exactly two visible states with `0 <= x_j <= xmax` and real coupling
vectors `v_j`. For `r=0,1,2,3`:

```
C_r = sum_j x_j^r v_j v_j^T
Y_r = C_r + E_r,       ||E_r||_2 <= e_r
```

Python supports one or two complete symmetric observed channels. The formal raw
endpoint currently covers two channels. Equal spectral values are allowed when
the lifted features retain rank two. Under the exact model and valid errors,
the accepted metric checks establish the required compressed rank. Neither the
exact state count nor the truth of the error budgets is inferred by the checker.

The parameters can represent dimensionless inverse squared masses in a restricted
EFT exchange model, but acceptance does not certify a quantum field theory.
Unbudgeted additional states, contact terms, and continua are outside the contract.

## JSON

The schema is `spectral-witness/two-state@1`. Accepted fields are:

| Field | Meaning |
|---|---|
| `schema` | The exact version string |
| `assumed_state_count` | Integer `2`, not a fitted state count |
| `xmax` | Positive rational support bound |
| `observed_coefficients` | Four symmetric p-by-p matrices, p = 1 or 2 |
| `coefficient_error_budgets` | Four nonnegative rational operator-norm bounds |
| `compression_basis` | A (2p)-by-2 rational proposal |
| `metric_lower_bound` | Rational beta |
| `discriminant_sqrt_interval` | Rational endpoints lo, hi |
| `spectrum_intervals` | Two rational endpoint pairs |

Rationals are strings `n` or `n/d`, with positive denominator. Binary floats,
decimal literals, duplicate keys, unknown fields, malformed dimensions, negative
budgets, and booleans in numeric fields are rejected. The limits are 65,536 bytes
per file and 1,024 characters per rational string.

## Acceptance mathematics

```
H0hat = [[Y0,Y1],[Y1,Y2]]     H1hat = [[Y1,Y2],[Y2,Y3]]
S = P^T P    Bhat = P^T H0hat P    Ahat = P^T H1hat P
eta0 = max(e0+e1, e1+e2)    eta1 = max(e1+e2, e2+e3)
```

Require `S > 0`, `beta > eta0`, and `Bhat - beta S > 0`, using strict two-by-two
Sylvester tests. The exact compressed metric is then positive. Under the
representation above this forces the compressed hidden feature map to be
invertible. Its exact pencil has the original two spectral values.

The common scale `z^T S z` controls both form errors and the noisy metric floor.
Rayleigh-quotient perturbation followed by ordered two-dimensional root pairing
gives the radius

```
radius = (eta1 + xmax * eta0) / beta.
```

The two-channel mathematical chain is implemented in Lean, including the
raw error propagation and the derived hidden rank. Successful verification
requires the matching revision's build and full axiom audit, not just these docs.

For `det(Ahat - x Bhat) = a x^2 + b x + c`, check

```
a > 0,   0 <= lo <= hi,   lo^2 <= b^2 - 4*a*c <= hi^2.
```

The ordered observed-root intervals are

```
[(-b-hi)/(2*a), (-b-lo)/(2*a)]
[(-b+lo)/(2*a), (-b+hi)/(2*a)].
```

Expand each by `radius`. Version 1 requires the claimed endpoints to equal these
rational results exactly; even valid wider intervals are rejected. No acceptance
predicate or schema version is changed by the formal-proof updates.

## Trust boundary

The theorem assumes correct witness-to-pencil coefficient identities and valid
model/input bounds. General Python parsing/control-flow correspondence remains
unproved. The sheared fixture has a hand-written raw Lean replay for its constants;
that is not a proof of serialization correctness.

Acceptance is not validation of experimental calibration, UV completion, or
absence of weak additional sources. Rejection is not an impossibility theorem.

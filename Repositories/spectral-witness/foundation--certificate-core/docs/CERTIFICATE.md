# Version-1 certificate contract

## Observation model

There are exactly two visible states with parameters `0 <= x_j <= xmax` and real coupling vectors `v_j`. For `r=0,1,2,3`:

```
C_r = sum_j x_j^r v_j v_j^T
Y_r = C_r + E_r,       ||E_r||_2 <= e_r
```

One or two complete symmetric observed channels are supported. The lifted matrix `O = [V; V X]` must have rank two. Equal spectral values are allowed if the channels retain rank two. Neither the exact state count nor the truth of the error budgets is inferred by the certificate.

The parameters may represent dimensionless inverse squared masses in the motivating restricted EFT exchange model, but the checker is about this mathematical representation. It does not certify a quantum field theory. Unbudgeted extra states, unknown contact terms, and arbitrary continuum contributions are outside the contract.

## JSON

`schema` is `spectral-witness/two-state@1`. Exactly the following fields are accepted:

| Field | Meaning |
|---|---|
| `assumed_state_count` | Integer `2`, not a fitted state count |
| `xmax` | Positive rational support bound |
| `observed_coefficients` | Four complete symmetric p-by-p matrices, p = 1 or 2 |
| `coefficient_error_budgets` | Four nonnegative rational operator-norm bounds |
| `compression_basis` | A (2p)-by-2 rational proposal |
| `metric_lower_bound` | Rational beta |
| `discriminant_sqrt_interval` | Two rational endpoints lo, hi |
| `spectrum_intervals` | Two pairs of rational endpoints to check |

Every rational is a string `n` or `n/d`, with a positive denominator. Decimal literals, binary floating values, duplicate keys, unknown fields, booleans in numeric fields, malformed dimensions, and negative error budgets are rejected. Version 1 limits a file to 65,536 bytes and each rational string to 1,024 characters.

## Reconstruction and acceptance

Build

```
H0hat = [[Y0,Y1],[Y1,Y2]]     H1hat = [[Y1,Y2],[Y2,Y3]]
S = P^T P    Bhat = P^T H0hat P    Ahat = P^T H1hat P
eta0 = max(e0+e1, e1+e2)    eta1 = max(e1+e2, e2+e3)
```

Require `S > 0`, `beta > eta0`, and `Bhat - beta S > 0`. All positive-definiteness tests are strict 2-by-2 Sylvester tests. The exact compressed metric is then positive, so under the two-state representation `P^T O` is invertible and the exact compressed pencil has the original two-state spectrum.

For every nonzero z, the true generalized Rayleigh quotient q lies in `[0,xmax]`. The observed denominator is at least `beta z^T S z`, while the numerator of the quotient difference is bounded by `(eta1+xmax*eta0) z^T S z`. Thus min-max yields the conditional ordered spectral error

```
radius = (eta1 + xmax eta0) / beta.
```

This perturbation argument is presently a written derivation, not a completed Lean theorem.

Write `det(Ahat - x Bhat) = a x^2 + b x + c`. The checker verifies

```
a > 0,   0 <= lo <= hi,   lo^2 <= b^2 - 4ac <= hi^2.
```

The two observed-root intervals are

```
[(-b-hi)/(2a), (-b-lo)/(2a)]
[(-b+lo)/(2a), (-b+hi)/(2a)].
```

Expand both by `radius`. The claimed final intervals must equal these rational results exactly. This intentionally canonical rule rejects even a valid but wider interval unless produced under a later explicitly defined schema.

## What acceptance means

Acceptance checks the calculation conditional on the model and input bounds. It is not a test of experimental calibration, exact model order, UV completion, positivity of every unobserved moment, or absence of arbitrarily weak additional sources. Rejection is not an impossibility theorem.

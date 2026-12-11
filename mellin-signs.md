# Original Mellin sign verifier — recovery guide

Recovered and replayed on 2026-12-11. This is a source-recovery package, not a paper or a rank certificate.

## Contents and integrity

- `bsd_mellin_sign_verifier.py`: the complete original source, copied unchanged from the selected saved file. No reconstruction, corrections or line-ending conversions were applied.
- `mellin-sign-output.txt`: fresh standard output from running that original source with Python 3.12.16; exit status 0 and empty standard error.
- `mellin-signs.md`: this guide, including source locations and the mathematical scope.

Original source byte length: **4570**.

Original source SHA-256:

`bf9d61d2318789330749e9cf5a92d7aa9db4bf13619f51741ffa66622aecfb96`

The packaged source was checked byte for byte against the retrieved source, including after reading it back from the ZIP.

## Original source and archive locations

Recovered from the original account Library, version 0. The date is documented by the November 20 research record.

The exact archived argument is `BSD-successor-research-note-2026-11-20.md`, sections 467–470. Section 469, lines 401–434, names the script and records its five signs. Lines 327 and 403 explicitly treat the rank-three assertions as separately supplied coordinator certifications. Sections 467–468, lines 343–399, give the Mellin/sign-change argument and tail bound. Later continuation at lines 447 and 585 retains the signs and expressly does not recertify the ranks.

The public archive member is in `bsd-research-history.zip` at this pinned repository revision:
https://github.com/cosmosgeek0/BSD/blob/1687dada8d828e766aaf885e7db2c10585048669/bsd-research-history.zip

SHA-256 of that entire Markdown member:
`dc0cbee61d4d16624146aaa1fe73236fc5d9aed1c171351abbd9e216f7ce95de`

It matches the locally available successor record byte for byte. The script belongs to the November 20 continuation, after the November 17 compilation. This retrieval supplies the original executable that the earlier recovery audit could not locate; it does not replace either historical archive.

## Replay

Extract this ZIP and run, with Python 3 and its standard library:

```sh
python3 bsd_mellin_sign_verifier.py
```

Run without `-O` or `-OO`: the accepting interval comparisons are assertions. No network access, installation or third-party packages are required. The supplied parameters are fixed at `MAX_N = 14000` and `SCALE = 10**36`; this package certifies the displayed cases, not arbitrary changes to those parameters.

## What was reproduced

The curves are E7: y^2 = x^3 - 28x + 1 and E13: y^2 = x^3 - 28x + 121. Their normalized weight-two modular forms are f_E(z) = sum(a_n exp(2*pi*i*n*z)).

| Curve | y | Certified sign of f_E(i*y) |
|---|---:|:---:|
| E7 | 1/500 | + |
| E7 | 1/400 | - |
| E7 | 1/10 | + |
| E13 | 1/500 | - |
| E13 | 1/10 | + |

All five rational comparisons passed and reproduced the archived displayed values. The exact discriminants are Delta7 = 2^4*41*2141 and Delta13 = -2^4*331*929. The odd bad coefficients reproduced by the script are respectively (a41,a2141)=(-1,1) and (a331,a929)=(1,-1).

## Why these are exact signs

Finite-field point counts give the correct prime coefficients. At each odd bad prime the discriminant valuation is one, giving a minimal nodal model and the multiplicative coefficient. At 2 the discriminant valuation is four, so the displayed integral model is minimal; translating y by 1 modulo 2 gives the cusp Y^2=x^3. Both curves therefore have additive reduction and a2=0. Multiplicativity and the good/bad prime-power recurrences give all required a_n.

The standard coefficient estimate |a_n| <= d(n)*sqrt(n) <= 2n controls the remainder. Machin's identity and alternating rational arctangent sums bracket pi; alternating exponential sums then bracket q=exp(-2*pi*y). Fixed-point Horner evaluation uses integer arithmetic, with a conservative allowance for every floor division, including negative values. The q-perturbation is bounded using

    sum(2*n^2*q^(n-1), n>=1) = 2*(1+q)/(1-q)^3.

The infinite tail is bounded by

    2*q^(M+1)*((M+1)/(1-q) + q/(1-q)^2).

Every accepting comparison is `abs(approx) > total` between exact rational numbers. In the original console text, the approximate value and `float(err)` are diagnostic displays. In particular the printed error's rounded decimal is not guaranteed to round upwards, despite its label containing `<`; the certificate is the exact rational comparison, not that formatting. The original source and output are retained unchanged.

## Precise proof boundary

Continuity gives at least two sign-changing zeros for E7, in (1/500,1/400) and (1/400,1/10), and at least one for E13, in (1/500,1/10). Additive reduction at 2 and the odd nodal primes give N7 >= 4*41*2141 and N13 >= 4*331*929, both exceeding 500^2. Thus these intervals lie above the Fricke fixed height 1/sqrt(N), and give the archived lower bounds nu(E7)>=2 and nu(E13)>=1 for the positive-half-line Mellin kernel.

The separate archived argument uses g(x)=exp(x)*f_E(i*exp(x)/sqrt(N)), its parity from the functional equation, and a polynomial with roots at the sign changes to prove a(E)<=2*nu(E)+sigma. That argument is consistent with these tests. Finite sign samples supply lower bounds on nu; they do not count all zeros, prove uniqueness of crossings, establish vanishing moments, or determine either rank.

The original header's phrase “rank-three fibres” refers to the archived separate rank premise. Accepting that premise gives the archived counterexample to nu(E)<=(rank E(Q)-1)/2 for odd root sign, and to a(E)=2*nu(E)+sigma, using E7. Those conclusions depend on the separate rank certification, which is neither supplied nor re-proved by this executable. No BSD rank claim follows from the signs alone.

## Disclosure and contacts

The recovery, audit, guide and packaging were prepared with AI assistance (ChatGPT). The original project script was preserved without edits.

Contacts: admin@cosmosgeek.org; b321014@iiit-bh.ac.in

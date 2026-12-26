# Scope and checks

## Context

Alicki and Fannes give the entropy-matched asymptotic value of work per cell, Theorem 3 in the version cited. We did not find their posing the cumulative marginal excess problem. Finite-size heat-bath corrections studied by Tajima and Hayashi in [Optimal Efficiency of Heat Engines with Finite-Size Heat Baths](https://arxiv.org/abs/1405.6457v3) concern a different protocol with reservoirs. The closest catalog entries we identified concern restricted Clifford control (PC-90277) and the dimension of a separate catalyst with exact marginal return (PC-90984). Here the only resource is a collection of identical cells with unrestricted collective unitaries. The search cannot rule out earlier work in other terminology.

## Mathematical review points

- The cutoff formula handles a tied final level and the rank-deficient initial state exactly. Its concavity controls the maximization without differentiating a nonuniform spectral count.
- The characteristic function is centered. In a cell near 2πk the residual excited-level contribution combines with the mean phase to give n(kp₁+mp₂). Pairing positive and negative frequencies and multiplying by the objective factor gives the positive resonance coefficients in Section 3.
- The lattice bound uses the integer quadratic norm and separated points in strips. Only continuity of the limiting mode sum is needed. The estimates do not differentiate it.
- For consecutive sizes the same Fibonacci index is retained. The phase with a logarithmic drift can be averaged in a fixed multiplicative window by the first-difference argument. The recurrence for the remaining phase is a separate problem. The proof excludes decay to zero for that phase and gives infinitely many positive windows, without assuming their frequency.
- The analytic number-theory input in Section 7 is the Gelfond–Schneider theorem for the algebraic exponent φ and a positive algebraic base different from one. The four-mode estimate and its strict margin were independently recomputed at higher precision.

## Limitations

The integer checks certify cutoff ranks and interval signs for 320 comparisons. The larger diagnostics truncate both the occupations near the estimated energy and the resonance lattice. The discrepancy can be sizable in units of the first oscillatory correction. The direct program evaluates the proposed objective at the estimated cutoff, without optimizing that expression anew. All statements about infinitely many sizes, uniform remainders and the orbit average require mathematical review.

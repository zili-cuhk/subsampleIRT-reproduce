# Correction before the definitive formal penalized-3PL run

The first partial formal directory, `validation/output/penalized_3pl_formal_200/`, contains only an interrupted development run and is not admissible evidence. It is retained rather than overwritten.

The reason is statistical, not cosmetic. The inherited 2PL code normalized every set of case weights by its realized sum. Such a common rescaling is harmless for an unpenalized score equation, but it changes the relative strength of a fixed penalty. In a penalized final fit it produces a random Hájek-type criterion rather than exactly the same penalized full-data target.

The definitive implementation therefore uses the fixed Horvitz--Thompson denominator. If the full weighted criterion is
\[
W_N^{-1}\sum_{i=1}^N w_i\ell_i(\eta)-P(\eta),
\]
the final sampled criterion is
\[
(rW_N)^{-1}\sum_{k=1}^r\frac{w_{I_k}}{\pi_{I_k}}
\ell_{I_k}(\eta)-P(\eta).
\]
The penalty is now identical in the full and sampled objectives. Because the penalized full target has a nonzero unpenalized mean score equal to the penalty gradient, the multinomial meat is estimated from centered HT score contributions. The probability-dependent part of the oracle loss is unchanged, so the target-aware probability formula remains valid.

The corrected, definitive results are written only to `validation/output/penalized_3pl_formal_200_v2/`. Core validation and an independent v2 smoke run must pass before that formal directory is launched.

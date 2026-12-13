# Exact low-odd Clifford transfer

This is an operator identity on the normalized canonical lowest-mark symbol, not a physical seed evaluation. All numerical checks are exact Gaussian-rational synthetic CAR identities. No seed or previous scalar result is read.

## Word cutoff and the left diagonal

For a native word M, write pair bits a_i for i, b_i for 15−i, and f_i=a_i xor b_i. If s is the compact input label and t the output active label, the two signed ordered Clifford entries use M on t xor f and reverse(M) on s. Write j=|M|. For odd j the two grade signs of the canonical symbol cancel, giving 16^(-(j−1)/2). The two entries contribute (2c)^(2j), hence the product carries the **common factor −4**. After the remaining product of H signs the individual pair weights are

| Pair bits | Weight |
|---|---|
| 00 | 1 |
| 11 | (−1)^(t_i+s_i) |
| 10 | 2 if t_i=s_i=0, otherwise 0 |
| 01 | 2 if t_i=s_i=1, otherwise 0 |

The overall sign is (−1) raised to Σ_i f_i Σ_(h<i)(t_h+s_h). Indeed the sum of the two interleaving inversion counts is Σ_(h<i) f_i f_h, which cancels the t xor f part of the Clifford prefix sign.

There are n=8−|f| nontoggle pairs, with n odd. At a nonzero coefficient no toggle overlaps the difference set of t and s, of size D. Summing precisely the selected 1,3,5,7 grades gives the lower half of coefficients of (1+z)^(n−D)(1−z)^D. For D nonzero even this polynomial is reciprocal and its coefficient sum is zero, so its lower half is zero. For D=0 the lower half is 2^(n−1), and the full prefactor is −4·2^|f|·2^(n−1)=−512. For D odd the reciprocity argument does not apply, and no zero is claimed before the next parity gate.

The literal vacuum core selects fold(m')=fold(m) xor t xor s for raw seed exterior mask m' and output mask m. Seed and output have the same r. Thus D mod 2 equals |m'|−|m| mod 2, equivalently d'−d mod 2. On the kept odd counts and odd seed sector, D is even. The operator is exactly left diagonal t=s. Its surviving fold condition is fold(m')=fold(m).

## Pair vacuum and particle-hole reflection

For one pair let A(p) be B_1 C_1 B_0 C_0 restricted to fixed active occupancy p for the relevant bra/ket and to equal folds. The operators have the literal normalized CAR; the reference theta-zero entry of either vacuum block is 1/4. Direct calculation gives

    A(t_i)+A(1−t_i)=I/2,
    A(t_i)−A(1−t_i)=(-1)^t_i R_i/2.

Here R_i swaps 00 and 11 with coefficient −H_i, fixes low-only 10 with −1, and fixes high-only 01 with +1. In exterior operators this is

    R_i = n_b − n_a − H_i (theta_a theta_b + partial_b partial_a),
    a=i, b=15−i.

It is an involution; it conjugates theta_a to −H_i partial_b and theta_b to −H_i partial_a. The even pair factors commute. To compare with naturally increasing labels, the global-to-pair sign is (-1)^(I(m)+u|m|+Σ_(i<j) fold(m)_i w_j), where w is the left mask, u is right parity, and I(m)=Σ_(i<j)b_i(a_j+b_j). The rank-one vacuum pair factors are even. In the transfer with t=s and equal folds, the spin and spectator twists cancel out of the matrix entry. Thus a reflected entry receives just the natural-order orientation (-1)^(I(m)+I(m')) in addition to the local R_i factors. Its mask is m'=!reverse_bits(m).

Odd f projection takes one half of the difference of the sum and difference products. Therefore it gives 2^−9(I−(-1)^|t| R), with R=product of all R_i. Multiplying by −512 gives the exact **−I+(-1)^|t|R** operator. For the even compact marked axes it is −I+R. Equal epsilon rails have already combined as the identity, so there is no additional half or factor of two.

The checker verifies 144448 elementary global-to-pair sign identities including right parity, and 65792 exact synthetic transfer cells for truncated even-size models. The elementary CAR and pair-factor proof above applies to all eight pairs.

## What follows for the actual source

The direct term has no low d=1,3 support when the seed minimum is d=5. The reflected term at output (r,d) examines the seed at d'=16+2r−d. Therefore absence of such reflected seed coefficients, not minimum count alone, is the exact remaining test for zero low marked poles. At ordinary count five the detector value is −ell(seed)+ell(R seed). If the normalized seed class reads one, the −2 identity needs ell(R seed)=−1; the stronger relation R seed = −seed on the relevant d=5 output suffices but is not required. Neither reflected compatibility nor characteristic-zero candidate admission follows from a modular scalar. This formula applies to the exact canonical lowest mark (and its compact transport), not to arbitrary higher boost inputs or regularity blocks.

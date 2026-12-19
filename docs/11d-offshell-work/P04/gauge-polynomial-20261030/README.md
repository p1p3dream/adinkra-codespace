# Polynomial gauge-input annihilation of the frozen Euler product

Date: 2026-10-30. Let `G_psi(p)` send a 32-component spinor parameter to the vector-spinor potential by `(G_psi epsilon)_(a,s)=p_a epsilon_s`. Let `KF(p)=sum_j p_j KF_j` be the pinned free fermion Euler operator.

The exact GPU checker compared every coefficient of `KF(p) G_psi(p)=0`. For each unordered momentum pair `(i,j)`, output vector-spinor row and input spinor coordinate, it evaluated `KF_i[row,(j,spin)] + KF_j[row,(i,spin)]`. All **743,424** cells were visited; all residuals were zero. An isolated `+1` input-entry mutation produced one bad coefficient of magnitude two. Memcheck reported zero errors and reproduced the JSON result.

The input is the SHA-256-pinned `EQSUSYP1` payload, `478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e`. Source `cuda/p04_kf_gauge_polynomial.cu` has SHA-256 `ce53b889031caa8bed04e965781b95209bb98e9579781361ef0ab6df1c073efc`; result `p04-kf-gauge.json` has SHA-256 `1c1c6550d47c3ce68914657a573f51c4eeb2207a8492c84d2fccdff864bc660b`.

Since every `J9_(alpha,beta)` is momentum-independent, the polynomial identity immediately implies `J9_(alpha,beta) KF(p) G_psi(p)=0` for **all** charge pairs and all momenta, not just the eleven basis momenta previously screened. This proves input-gauge annihilation for the frozen Euler product. It does not prove that the supercharge maps themselves descend to the gauge quotient.

# Exact Maxwell witness through the degree-29 descendant

19 November 2026. A new normalized witness satisfies the entire degree-29 Maxwell–Rarita descendant, the ordinary Rarita Euler row at degree 29, the Maxwell Euler row at degree 28 and the unwanted metric band at degree 26. It keeps all previously certified upper equations. The new witness uses only the earlier 71 source inputs, with all degree-three source coefficients set to zero. This proves existence through these bands in the larger frozen source but does not compute the full 176-input kernel.

## The weighted device contraction

At the open pair \(p_7=1,\ p_8=i\), all inputs are covariant maps evaluated on a fixed highest four-form and a momentum of fixed weight. The output torus weight therefore determines which form and spinor rows can occur with each Weyl word. Joining the weights reduces the full degree-29 descendant catalogue from **52,377,600 possible slots** to **3,240**. The degree-28 three-form uses 2,307 slots. There are no weight-compatible Maxwell Euler slots at degree 28.

The device first contracts every retained literal \(A_3\) route through exterior degree 28, including terms with up to three Clifford contractions. The CUDA replay then applies the exact Cartan-basis descendant, Rarita Euler and two metric chart maps. The degree-26 metric chart drops only the gradient direction along the fixed null momentum. Its zero test is equivalent to vanishing of the ordinary Riemann curvature. The degree-24 chart is identically zero in this source truncation.

The upper weighted output matches the unpruned 71-input GPU calculation. Independent unassembled controls test **12,745,920 descendant cells** and **424,864 Rarita Euler cells** per embedding on 17 complete Weyl-word slices, including the omitted rows. The compact native route generator also agrees with direct antisymmetrized Clifford multiplication on 47,413 operator-word checks. An independent integral metric multiplication agrees on **127,530,768** field cells. The physical metric scale is included once, before reconstruction.

## Exact reconstruction and witness

Both embeddings of \(i\) at 23 primes give a 155-bit modulus product against a 152-bit upper bound for the integer numerators. Exact Gaussian reconstruction and the joint row-span certificate establish:

| New row family | Exact nonzero rows |
|---|---:|
| Degree-29 descendant | 3,174 |
| Degree-29 Rarita Euler | 44 |
| Degree-26 metric | 11,268 |
| Degree-24 metric | 0 |

The preceding witness failed 3,150 descendant rows, all 44 new Rarita Euler rows and 11,256 metric rows. The joint old and new constraints have **exact rank 34** in the 71-input source, rising to **35** with Maxwell normalization. The 4090 independently verifies both ranks at the first prime. The **36-dimensional normalized affine space** has a concrete witness using 31 nonzero source coefficients. Because it uses no frame exterior degree below 27 and no scale degree below 28, the tested metric bands exhaust its metric output. Its ordinary metric curvature is identically zero on the exact shell. The coupled metric selector and matter degrees below 29 remain open.

## The wider source

The 105 degree-three inputs have been staged as four frame blocks and one scale block. Their donor transport still uses 37 exact lowering words. The two smaller frame blocks and the scale block have verified exact kernels, accounting for 54 of the 105 inputs. The two larger exact eliminations continue separately. No dimension for the full 176-input kernel follows from the positive witness on the smaller source.

[Seal and replay package](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-third-band-20261119/). This is exact-shell progress, not an off-shell \(K\), a full physical lift, or a decision on the frozen 77 columns.

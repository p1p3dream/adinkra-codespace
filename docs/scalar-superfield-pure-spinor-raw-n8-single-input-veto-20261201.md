# Single-input veto for the exhibited raw \(N=8\) eight-plus-two family

1 December 2026. At split nonzero null momentum, no one operator in the span of the eight constructed \(m=3\) symbols and the two constructed \(m=4\) symbols reaches the physical class from a single input. This result does not exclude a sum on distinct inputs or additional symbols.

## Actual closure probes and three proved exact directions

Use the same normalized \(X_1,\ldots,X_8\), the \(m=4\) symbols \(M_{672},M_{128}\), and the two source singlets \(u_{44},u_{84}\) from the [gamma products](scalar-superfield-pure-spinor-raw-n8-m3-gamma-products-20261201.md). The [sixteen exact closure probes](scalar-superfield-pure-spinor-raw-n8-m3-m4-closure-probes-20261201.json) include \(b=0,1,2\) and the actual \(m=4\) corrections. Where present, \(d_R\) and \(d_A\) are computed separately; the \(b=2\) radical term crosses one active slot with its minus sign. The sampled matrix has exact rational rank six, which is **not** the rank of the full closure map. Generic-input exclusion below uses these as necessary rows, not as a certificate that their kernel consists of cycles.

Three symbol directions can already be treated exactly. Each of \(X_1,X_4,X_5\) contains an isolated scalar \(\lambda,D\) vertex. Removing it gives a degree-two gauge operator \(B_i\), with an overall minus sign in the archived graph normalization. The removed factor is \(-\lambda D\): the receipt verifies all \(32^2\) label pairs. In Weyl normal order \(d B_i\) has \(X_i\) as its \(p^3D^7\) term; its only lower term is \(p^4D^5\), a covariant \(m=4\) symbol. Thus the completed operator gives an actual \(d_2(B_i u)\) on every source input, with no closure or homology assumption. The two coefficients of this \(m=4\) completion, in order \(M_{672},M_{128}\), are uniquely fixed by the shared rows on both sources:
\[
 X_1:(6144,-256),\qquad X_4:(-24576,6144),\qquad X_5:(0,-40960).
\]
Here uniqueness uses the three independent product pivots; the fourth product \(M_{672}u_{44}\) is zero. Consequently these three completed operators may be removed from the search for a non-exact output, including for a single common input. The five remaining graph indices are \(2,3,6,7,8\); this is not a claim that they are individually non-exact.

## Restoring the common input removes every ratio except one

Let the input be \(a u_{44}+b u_{84}\). Once the three shared closure rows are killed, let \((c_1,c_2,c_3)\) be the carried coefficients of the three nonzero \(m=4\) products. For a genuine single operator they must be
\[
 (c_1,c_2,c_3)=(b\,s_{672},a\,s_{128},b\,s_{128})
\]
for a single \(m=4\) combination \(s_{672}M_{672}+s_{128}M_{128}\). The affine equation is \(b c_2=a c_3\); \(a=0\) requires \(c_2=0\), and \(b=0\) requires **both** \(c_1=c_3=0\). This restores the same input on both slots, rather than independently choosing coefficients on product columns.

Set \(t=a/b\) on \(b\ne0\). Take the five remaining graph coefficients as unknowns, and join the sampled equations to \(c_2-tc_3=0\) using the actual \(\Delta c\) already computed for each graph/input. The [exact pencil receipt](scalar-superfield-pure-spinor-raw-n8-single-input-screen-20261201.json) gives two explicit \(5\times5\) minors whose primitive gcd is \((13t-4)^2\). Hence the five coefficients must vanish except at \(t=4/13\). The \(a=0\) and \(b=0\) endpoint matrices each have rank five with the correct endpoint constraints. At \(a:b=4:13\), the necessary matrix has rank three: the only two directions left, modulo the proved exact operators, are graphs 2 and 3. With \(u_*=4u_{44}+13u_{84}\), their single-operator completions are
\[
 X_2-6144 M_{672}+256 M_{128}, \qquad X_3-5120 M_{128}.
\]
These are candidates from necessary rows until the following exact identity is used.

## The last two outputs are identically zero

Let \(B(0)\) be the canonical scalar quadratic derivative at this null momentum. In the pinned normal frame it is \(-\frac12\sum_j c_j r_j t_{15-j}\). Its action on the two even source singlets has odd active type \(128\) and radical degree nine. Evaluate the active dual-highest row at Fock mask 127. The two exact exterior-nine images each have 57 nonzero coordinates. They satisfy \(4B(0)u_{44}+13B(0)u_{84}=0\) on that row, including the nonzero coefficient pair \(13,-4\) at mask \((0,1,2,3,4,5,8,14,15)\). Both full maps are transverse intertwiners from the irreducible active dual \(128\), so agreement with zero on its highest vector proves
\[
 B(0)u_*=0
\]
on the entire Morita multiplicity. This is an exact left-Clifford contraction, not an inference from sampled field outputs.

Graphs 2 and 3 each have an isolated scalar \(D,D\) vertex. Its normalized Weyl two-form equals \(-2B\); the receipt checks every one of the 496 exterior label pairs. Remove that vertex and multiply by \(-2\) to form \(Y_i\). The top Weyl term of \(Y_i B\) is \(X_i\). Its single-contraction term belongs to \(m=4\), and its double-contraction term has \(m=5,r=3\), which evaluates to zero at null momentum by the established boost count (at least five radical derivatives would be needed). Thus \(Y_iB(0)\) supplies a zero output on \(u_*\) with the same top graph. Since the shared pivot rows force a unique \(m=4\) product correction, this is exactly the output of the corresponding completion displayed above. The two formal candidate directions are therefore **zero outputs**, not merely vectors in a measured closure kernel and not physical cohomology.

It follows that any closed product of a single operator and a single input in the exhibited family is zero or \(d_2\)-exact. It cannot represent the known non-exact physical class. This does not require a cohomological trace or an unverified dual functional.

For arbitrary sums on distinct inputs the sampled rank-six closure matrix leaves ten formal coefficient directions. Six are known exact from graphs 1, 4 and 5 on the two inputs, and two are the proved zero combinations above. The remaining two formal directions are not decided: a complete closure or exactness test on those directions is still needed to settle the broader linear span. No dense assembly, different source, kinetic, GPU job or broader graph search was used. The [closure probe script](../scripts/offshell11/probe_quartic_pure_spinor_raw_n8_joined_closure.py) regenerates the rows with `--max-rows-per-b 5`; the [pencil and factor checker](../scripts/offshell11/seal_quartic_pure_spinor_raw_n8_single_input_screen.py) verifies the exact conclusions from them.

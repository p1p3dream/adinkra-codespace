# Gauge-compatible universal factorization of the old fermion defect

Date: 16 November 2026. Scope: the frozen P04 old-gravitino closure block only.

Let $S$ be the 32-dimensional charge spinor, $F=V\otimes S$ the 352-dimensional old gravitino field, and $K_\psi(p):S\to F$ the old gauge map, $K_\psi(p)\epsilon=p\otimes\epsilon$. Write $D_{\alpha\beta}(p):F\to F$ for the symmetric momentum-linear frozen closure defect in the normalization of the [universal auxiliary factorization](direct-splitting-p04-universal-degree01-factorization-boundary-20261031.md). Its exact [P04 gauge-preserving reduction](11d-offshell-work/P04/charge-channels-20261030/README.md) establishes that every $D_{\alpha\beta}K_\psi$ lies in $\operatorname{im}K_\psi$ as a polynomial gauge relation.

Take the bosonic auxiliary module $A=S\otimes F$, of dimension 11,264, and **declare** the auxiliary gauge map

\[
K_A(p)=1_S\otimes K_\psi(p):S\otimes S\longrightarrow S\otimes F.
\]

For any symmetric gauge-preserving degree-one tensor $T_{\alpha\beta}(p)$, define

\[
X_\beta(f)=e_\beta\otimes f,\qquad
Y_\alpha(e_\beta\otimes f)=16T_{\alpha\beta}(p)f.
\]

These maps are Lorentz-equivariant. The charge-index basis map $X_\beta$ is constant and $Y_\alpha$ is momentum-linear. They descend through the declared gauges because

\[
X_\beta K_\psi(\epsilon)=K_A(e_\beta\otimes\epsilon),\qquad
Y_\alpha K_A(e_\beta\otimes\epsilon)
=16T_{\alpha\beta}K_\psi(\epsilon)\in\operatorname{im}K_\psi.
\]

Symmetry of $T$ gives the exact old-fermion composition identity

\[
\frac{Y_\alpha X_\beta+Y_\beta X_\alpha}{32}=T_{\alpha\beta}.
\]

Taking $T=-D$ therefore cancels the frozen old-fermion defect **on the declared gauge quotients**. At any nonzero momentum $K_\psi$ has rank 32, so $K_A$ has rank 1,024 and $A/\operatorname{im}K_A$ has dimension 10,240. This is a concrete gauge-compatible two-arrow factorization, stronger than a raw tensor factorization that leaves auxiliary gauge unspecified.

It does **not** establish a full gauge-stable 32-charge complex. No old-boson, mixed, or auxiliary-auxiliary closure block is solved here, and no invariant action or physical quotient is constructed. In fact, the raw bosonic field module $231+11{,}264=11{,}495$ is below the first strict 32-charge bosonic Clifford block of 32,768. Thus this one-generation auxiliary is an exact defect-cancellation control, not a complete off-shell formulation; see the [fixed-boson size stop](direct-splitting-p04-fixed-boson-32charge-size-stop-20261116.md).

There is also a local auxiliary-to-auxiliary rank gate. At nonnull momentum choose a charge combination $q$ with nonzero translation square. If the only fermionic quotient is the old $F/\operatorname{im}K_\psi$ of dimension 320, then the $A\to A$ block of $Q_q^2$ factors through that 320-dimensional space. Its rank is at most 320, whereas the required nonzero scalar multiple of $1_{A/\operatorname{im}K_A}$ has rank 10,240. Any repair by extra fermionic quotient directions must supply at least **9,920** dimensions to this block before the stronger full-Clifford size gate is even considered. This is a necessary rank bound, not an existence statement or a specification of those fermions.

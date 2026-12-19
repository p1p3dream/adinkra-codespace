# Split-sign Ward pairing on the raw scalar's two 120 copies

The whole \(2\times120\) right-Clifford isotype passes the normalized opposite-timelike test. In the fixed complex exterior-degree \(2,14\) coordinates, a real split form is the **off-diagonal** matrix \(X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\). In the real fixed coordinates it is \(\operatorname{diag}(1,-1)\). The split form is not the diagonal assignment \(+1,-1\) to the two individual complex exterior degrees.

## Actual normalizer and relative phase

Use the scalar PBW word frame \(q_I\cdot1\), identified with the charge exterior space at each normalized rest sign. Write \(P=(-1)^{\deg}\), \(Q_+=\epsilon+\iota\), \(Q_-=\epsilon-\iota\). The frame change to raw monomials on the negative rest sign includes \((-1)^{\deg}\), since the momentum-dependent insertion in \(q_I\cdot1\) changes sign. The compact charge complex structure is the archived \(J\). For reflection of spatial axis 1 the real charge matrix is \(T=J\gamma_1\); the checker verifies \(T^2=1\), \(TJT=-J\), and all ten Clifford reflection signs. Choose the continued spin lift \(iT\). Its scalar PBW transport is \(g_k=i^k\Lambda^k T\). This follows by conjugating each charge in the scalar word, not by assigning a transform to the multiplicity. In particular \(gQ_+(q)g^{-1}=Q_-(iTq)\) and \(g^2=P\).

At positive rest momentum the real scalar PBW words form the real regular Clifford representation, hence the matrix algebra on the real minimal oscillator. The real orthogonal charge normalizer \(\mathcal T=\Lambda^\bullet T\) acts on that algebra by conjugation with the Fock operator \(S=f_0\cdots f_{15}\). Here the \(e_j\) span the \(T=+1\) real subspace, \(f_j=Je_j\), and they are normalized as real Clifford modes. In the chiral oscillator \(f_j=i(\epsilon_j-\iota_j)\), so
\[
 S z_I=(-1)^{\sum_{j\in I}j}z_{I^c},\qquad S^2=1.
\]
The Majorana real structure is \(R=S\circ K_0\), where \(K_0\) is coefficient conjugation in these adapted modes. It commutes with the real Clifford generators. The right multiplicity is the dual oscillator, so its conjugation is \(S^{-T}\); the same signed complement applies.

To fix the relative phase, use the literal exterior-square map
\[
 \phi(q\wedge r)_{ijk}=q^T\gamma_i\gamma_j\gamma_k r,\qquad q,r\in S_+ .
\]
The checker builds the actual \(120\) by \(120\) matrix from the real Clifford archive in a \(T\)-adapted chiral basis. With the normalized wedge metrics it gives \(\phi\phi^\dagger=8I\). Since \(K_0\) on \(S_+\) is \(T\) followed by Majorana coefficient conjugation, \(\phi K_0=\tau\overline{\phi}\), where \(\tau\) is the actual spatial reflection on \(\Lambda^3 10\) (84 unchanged, 36 negated). Thus with \(U_2=(\phi/\sqrt8)^{-1}\) and \(U_{14}(v)=R U_2(\bar v)\),
\[
 S U_2(v)=U_{14}(\tau v),\qquad S U_{14}(v)=U_2(\tau v).
\]
The two right-copy labels therefore have real structure \(X\) times conjugation and real normalizer \(X\) times \(\tau\); these are derived in the same Clifford phases. The assignment is unchanged on passage to the normalized dual oscillator.

## Ward and formal opposite pairing

Write the kinetic as \(K_+\colon U_+\to U_-^\vee\) with the negative fibre in the row slot. The formal convention is \(K_-=P K_+^T\), even symmetric and odd skew on exchange of the two signs. The forward and reverse Ward blocks combine into
\[
 K_+ Q_+ = (P Q_-)^T K_+ .
\]
In the real PBW frame set \(E_k=(-1)^{k(k+1)/2}\). Insertion and deletion give \(E(P Q_-)^T E=Q_+\); hence \(K_+=E G\), with \(G\) even and in the right commutant. The operator \(E g\) is \(\mathcal T\) on even PBW degrees and \(-i\mathcal T\) on odd ones. The requirement \(g^T K_- g=K_+\) is therefore
\[
 G=\mathcal T^{-1}G^{T_{\mathbb R}}\mathcal T .
\]
The opposite space defined by \(g\) is also \(E\) of the positive isotype, since \(E g\) preserves it. The form can be extended by zero on the other scalar right types at the two rest signs.

On normalized complex degree coordinates the real transpose is \(X G_C^T X\), not the literal transpose in that complex coordinate chart. With \(\mathcal T=X\otimes\tau\), the constraint is \(G_C=G_C^T\); Majorana reality requires \(X\overline{G_C}X=G_C\). Real symmetric same-fibre forms therefore have \(G_C=aI+bX\) with \(a,b\) real. The choice \(a=0,b=1\) is nondegenerate and split in the real fixed vectors \((v,v)/\sqrt2,(iv,-iv)/\sqrt2\) for real \(v\). A diagonal \(+,-\) assignment in the individual complex degree labels fails the Majorana condition.

These statements prove a Ward form on the entire isotype at both normalized endpoints. They do not provide a regular Lorentz projector, an ordinary paired compression, or a physical kinetic normalization.

## Shortest remaining test

First express the normalized \(K_+=E G\) representative in the fixed raw scalar and opposite Berezin frames, retaining the pair phase fixed by \(\phi\). An overall scale is still free; it must eventually be fixed by the same ordinary metric and Rarita readout, not used to normalize the two copies independently. Endpoint invariance alone does not choose a polynomial continuation.

Use \(p(s)=k+(s/2)n\) with \(k^2=n^2=0\), \(k\cdot n=-1\), so \(-p(s)^2=s\). Transport the whole Casimir-\(21\) projector and the off-diagonal pairing together and express them in the fixed null PBW coordinates at both signs. Before solving any physical arrows, test the leading Laurent coefficients on a fixed transverse \(84\) highest generator and its reflected \(36\) partner sector, including one active charge descendant as a sign control. Use the saturated image / actual kernel over the normal local ring; a projector pole in a moving basis alone is not an obstruction. The cheap veto is an uncancelled pole in the bilinear on actual regular source lifts or a vanishing first normal pairing on a required physical generator. Passing those checks is not a full null rank or wave-spectrum result.

Replay with NumPy:
```sh
out=$(mktemp)
python3 scripts/offshell11/p05_full32_scalar_opposite_ward.py > "$out"
cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_opposite_ward-20261203.json
```

Receipt SHA-256: `0a02fb8bc5df7a09c81ab0561079906467a2d28888b5b8d92f6b9d56786c7fe1`.

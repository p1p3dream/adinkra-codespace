# Quantitative shared-hook bound: d(G4) >= z

**Scope.** The strict free-deletion mixed derivative and single-label injection as in TOP-FOUR and FIVE-MIXED. The top consists only of S^s + Z^z, with Z=3111. All four hook surpluses vanish. The surplus at G4 is not assumed zero. In the notation u(G4)=s+z+d(G4), the necessary bound is u(G4)>=s+2z, or d(G4)>=z. This holds uniformly, including s=0. There is no list, multiplicity cap, grading assumption, or assertion of sufficiency.

Let E and J be the S and Z multiplicity spaces, dimensions s and z. At all the tight hook channels the common forward and opposite kernel spaces are A contained in J and D=Ann(A) contained in J*. To see this, the nonzero H4 diagonal transfer makes its forward and opposite kernels annihilators because their dimension sum is at least z. The positive adjacent hook edges identify the annihilator pair at each of the remaining tight nodes, exactly as in FIVE-MIXED. No use of the G4 capacity is made in this step.

Write K and K' for the full forward and opposite G4 kernel subspaces in E+J and E*+J*. Use **both** directions of the nonzero H4/G4 mixed transfer. H4 has only the Z spectator, and the transfer on each such copy is the same nonzero scalar on multiplicities. Thus

    K is contained in E + Ann(D) = E + A,
    K' is contained in E* + Ann(A) = E* + D.

These are projection constraints on the full kernels. They neither say that a pure Z line is in K nor that the kernels on G4 are each other's full annihilators when d(G4)>0.

Now K has no nonzero pure Z element. Such an element would lie in A by the first containment, so its pure Z top line misses every H_j and G4. It has only G1,G2,G3 first outputs. Under the transverse torus (3,-1,-1,-1) these have highest possible weights 6,8,10, whereas the pure Z has an extremal weight 12 (from (3,-1,-1,-1) in doubled orthogonal coordinates). The two opposite all-equal spin weights have torus weight zero and pair nontrivially; a normalized sum is a torus-fixed unit q. Its action would kill the extremal weight-12 input, contradicting the single-label injection. The same argument on the indexed dual shows that K' has no nonzero pure Z* element. Hence both projections to E and E* are injective.

Under the mixed diagonal G4 transfer the Z components pair to zero: they lie in A and D already. The diagonal transfer on the S spectator is nonzero (volume-dual Clifford multiplication on the G4 channel of S tensor S), so the projected subspaces in E and E* must annihilate each other. This uses a common multiplicity scalar for all copies of S; no equality between the S and Z reduced coefficients is needed. In fact the argument no longer needs the diagonal G4 coefficient on Z. We obtain

    dim K + dim K' <= s.

The zero mixed product at G4 gives the reverse capacity bound

    dim K + dim K' >= 2(s+z) - u(G4) = s + z - d(G4).

Combining them yields the claimed d(G4)>=z. Equality, if attained, forces exact saturation of that capacity bound and makes the projected S kernels exact annihilators; the original G4 kernels may still be nontrivial graphs over these projected subspaces. No existence at equality is inferred.

The character maxima, hook chain, cross-edge and G4/S diagonal nonvanishing are the previously documented FIVE-MIXED/TOP-FOUR inputs. No inventory was consulted or replayed, and no new numerical rank was needed.

# The theta-five Cartan scalar has a full polynomial lift

This is an all-orders statement about **G alone**, not the joint
kernel. A lift through order four in the joint problem exists
by [GD-QUARTIC](GD-QUARTIC.md). Take its B3 projection. The ideal
input does not enter G. The following finishes that projection to
all orders, and applies to every Cartan solution through order four
at leading degree five.

At order r the Cartan error has ghost 4 and theta 4+2r. It is
d4(0)-closed since the Cartan differential squares to zero and all
earlier errors vanish. The obstruction lies in that cohomology,
tensored with Sym^r of the momentum vector and restricted to
Spin(11) invariants. Semisimplicity lets us solve invariantly when
the corresponding classes vanish. Use the same Gorenstein duality
as in GD-QUARTIC: complementary ghost 2, theta 12-2r, total 14-2r.

* r=5: the dual total is four. Of harmonics 1,3,5 in Sym5 only
  the vector occurs in ghost 2, once. At that type the entire strand
  from ghost 0 to 4 has multiplicities (0,1,1,0,0). The arrow from
  ghost 1 is nonzero. Write Omega for the invariant exterior two-form
  in GD-CUBIC, with coefficient +1 on the ordered letters (0,31).
  Use the equivariant map from the coefficient dual spinor times
  a vector to the spinor by Clifford multiplication, then wedge
  with Omega. On the lowest spinor and highest vector this gives
  Omega times theta_1 up to a nonzero constant: in the exterior
  spin model it adds the first bit to the empty mask. Equivalently
  the unique opposite-extreme vector in exterior degree three
  has this value, since it has the required weight and satisfies
  the five extremal equations with one-dimensional solution space.
  The Cartan ghost-two probe contracts at 31. This gives
  -theta_0 theta_1, nonzero. Thus the whole relevant cohomology
  vanishes. [Strand check](gd_last_cartan.log) and
  [33-update arrow check](gd_final_arrow.log).
* r=6: the dual has ghost 2 and theta zero. It vanishes by
  generation in degree one: multiplication B1 times B1 onto B2.
* r>=7: dual theta is negative. The regular Artinian section
  leaves only sixteen exterior generators, so there is no such
  cohomology.

This induction terminates: the allowed corrections are at theta
5+2r, hence stop at r=13. At r=14 the potential error is already
beyond the exterior range. There is no denominator or infinite
formal series in this result. It does **not** say that a simultaneous
D correction can be made at every later stage. In particular at
order five the joint problem must still control D on the actual
Cartan kernel, not assume D is zero or onto. The theta-eleven
scalar is separate.

[Counts](gd_last_cartan.rs) are shifted B5 folds. The
[arrow evaluator](gd_final_arrow.rs) takes arguments 1 1 and a
fresh path; the full input and contraction are printed in the log.

# Frozen cubic-hook source-channel gate

Scope: a derivative-dressed source channel for a two-form auxiliary, not a
full off-shell target or a completed component/source SUSY intertwiner.
Keep the grading n+2q=18 inherited from graviton theta16. Test q=3,n=12.

The ordinary scalar inventory contains31000 once at theta8,10,12. First
construct its theta8 highest vector with all five B5 raising maps. Its
weight is (8,2,0,0,0) in doubled orthogonal coordinates. The preflight matrix
has276 rows and152 columns; the initial exact solve gave rank151, nullity1.
Then multiply twice by the invariant symplectic two-form in theta space.
This realizes the same irrep at theta12. Each wedge is independently gathered,
each resulting highest vector is checked, and nonzero support is required.
No coefficientwise normalization may silently change the wedge operator.

The abstract tensor realization of31000 is the trace-free Young hook
H_(a1 a2 a3 a4);b, symmetric in four slots, total five-slot symmetrization
zero, and all metric traces zero. The polynomial map is

    F_p(H)_ab = p^c p^d p^e (H_cdea;b-H_cdeb;a).

It has cubic momentum degree and no momentum denominator. At non-null p,
the target two-form branches as Spin10(10+45). To prove generic rank55 it
suffices, by little-group covariance and multiplicity one, to produce a
trace-free hook whose image has both nonzero components.

Use metric diag(-1,1,...,1), covector a=(-1,1,0,...), u=(0,0,1,0,...), and
p=(1,0,...). Define the integer tensor

    H_(a1...a4);b = 4 a_a1 a_a2 a_a3 a_a4 u_b
                  -sum_s u_as product_(t!=s) a_at a_b.

Its polynomial form is4(a.x)^4u_b-4(a.x)^3(u.x)a_b. The null and orthogonality
conditions a²=a.u=0 imply all required traces vanish. Its cubic image is
5(a.p)^3(a_a u_b-a_b u_a), with nonzero longitudinal02 and transverse12
entries. The gate checks tensor symmetries, Young relation, both independent
trace types and every image entry directly. These certify the abstract
rank55 map, not a numerical sample guessed to have generic rank.

The complete field-extraction Clebsch matrix, physical basis normalization,
gauge kernel, and compatibility with the auxiliary SUSY maps are NOT supplied
by this gate. A highest vector gives a concrete irrep realization and fixes
an abstract equivariant map up to scale, but does not substitute for those
remaining joins. This channel is a specific escape from the first-order
embedding bottleneck, not a universal construction or irreducibility result.

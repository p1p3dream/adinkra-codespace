# Independent retained-row substitution

Given an authenticated join ticket, this verifier tests its final column directly on each previously measured row. It does not re-execute the live join or use its elimination coefficients. It solves for all row functionals compatible with the ticket's bound observations and previously certified triangular pivots. The final vector must give minus the new raw value for *every* solution in each of these affine families. Unmeasured entries are not set to zero.

From this directory:

    cargo run --locked --release -- ../twelve-row-update.json cdd778901e7e2c8b6730e7fceea0cb592609993f7a663b36234da82cc237eaf6

See the [twelve-row output](twelve-row-audit.json). As a negative control, incrementing final coefficient 0 by one fails substitution even when the modified ticket's digest is supplied. The program verifies linear algebra using already authenticated observations, not the signs or physical evaluation of the source stencils. It does not evaluate the new independent test or promote the existing rank.

The completed panel can be checked with:

    cargo run --locked --release -- ../thirteen-row-update.json b579d22d0c988e40924a7f85bf20e5a5305606790186086a4f3f8889a50e3eb5

[Completed audit](thirteen-row-audit.json): all 13 rows vanish for every compatible completion. The last row by itself leaves 11 old response entries free in this independent reconstruction. No zero completion was assumed.

### Read-only rank interpretation for site 1401

The independently compiled site1401_admit binary consumes a *finished* and authenticated v2 result. It checks the 13-row ticket and its independent substitution, exact target witness, actual lower basis, input tuple, upstream fold digests, terminal/audit agreement and signed literal checkpoint coverage. It reports the minor 61590·s modulo 65521. A zero here leaves the certified rank lower bound 13; it proves neither dependence over the rationals nor wave membership. A nonzero residue certifies at least 14 and bounds the rational kernel dimension by one.

On the prepared host, authorized-stage-1401.sh runs the existing locked v2 stage only with an externally supplied authorization file and digest, then admits its result without launching a second physical read. It never creates the authorization. Arithmetic tests and negative authorization controls were run. No production acceptance or site-1401 scalar is claimed here.

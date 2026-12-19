"""Complete depth of the 2x120 scalar lattice via Clifford coefficient matrices."""
import json
from itertools import combinations
from flint import nmod_mat
from p05_full32_scalar_physical_filtration import word

def run():
    axes=range(16);pairs=list(combinations(axes,2));q=101
    def rows(r):
        ans=[]
        for I in combinations(axes,r):
            v=[]
            for pair in pairs:
                # For total xor label zero take psi_ab = coefficient * a_a a_b.
                sign,mask=word(pair+I+pair)
                assert mask==sum(1<<i for i in I)
                v.append(sign)
            ans.append(v)
        return ans
    blocks=[rows(r) for r in range(4)]
    panels=[blocks[0],blocks[1],blocks[0]+blocks[2],blocks[1]+blocks[3]]
    ranks=[nmod_mat(M,q).rank() for M in panels]
    assert ranks==[1,16,120,120]
    # All four ranks attain the rational dimension bound, by nonzero minors mod q.
    # Each total xor sector in the regular Clifford module is obtained by right
    # multiplication by the corresponding invertible word. Divide its regular
    # multiplicity by 256 to obtain ranks for one simple 256-spinor module.
    layer=[ranks[0],ranks[1],ranks[2]-ranks[0],ranks[3]-ranks[1]]
    dims=[i*256*256 for i in layer]
    assert sum(dims)==2*120*65536
    return dict(prime=q,panel_rows=[len(M) for M in panels],columns=len(pairs),
                exact_ranks=ranks,theta_layer_dimensions=dims,
                max_theta_degree=3,max_primitive_denominator_s_exponent=6,
                paired_trait_min_order_after_delta_minus_five=32-6-6-20,
                scope="Both saturated lattices on the specified scalar normal trait; not regularity on all momentum space, gauge removal, or the null spectrum.")
if __name__=='__main__':print(json.dumps(run(),indent=2))

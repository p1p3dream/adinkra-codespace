// Only factorized identities: the archived census is an input.
const CENSUS: &str =
    include_str!("../../p05_117_transverse_restriction_20261212/regular/strict_parent/census.log");
const SECOND: &str =
    include_str!("../../p05_117_transverse_restriction_20261212/regular/strict_parent/check.log");
fn main() {
    for (sign, suffix) in [("-1", "-1"), ("+1", "1")] {
        assert!(CENSUS
            .lines()
            .any(|l| l == format!("doubled 3311({sign}) geometric multiplicity 43")));
        assert!(SECOND
            .lines()
            .any(|l| l == format!("117 [3, 3, 1, 1, {suffix}] dim 560 copies 43")));
    }
    let trace: i64 = -2 * 43 * 560;
    assert_eq!(trace, -48160);
    assert!(SECOND.contains(&format!("total 117 components {}", -trace * 65536)));
    let terms = [1i64, 32, 517, 5632];
    assert_eq!(terms[3] - terms[2] + terms[1] - terms[0], 5146);
    println!(
        "two signs: multiplicity trace {trace} on unit, selected rank {}, ordinary H-rank 5146",
        -trace * 65536
    );
    // Conjugation of a normalized blade by a normalized generator has
    // sign (-1)^(length - membership). The extra chirality sign reverses it.
    let mut support = vec![];
    for len in 0..=32 {
        if (len == 0 || len % 2 == 0) && (len == 32 || len % 2 == 1) {
            support.push(len);
        }
    }
    assert_eq!(support, [32]);
    // Normalize t^2=q. e_i^2=1 or q, normalized blades use one t^-1 per
    // radical generator. Check the inverse inclusion on all exponent pairs.
    let mut count = 0u64;
    let mut sharp = 0u64;
    let mut bin = [0u64; 17];
    bin[0] = 1;
    for n in 1..=16 {
        for k in (1..=n).rev() {
            bin[k] += bin[k - 1]
        }
    }
    for r in 0..=16 {
        for a in 0..=16 {
            let many = bin[r] * bin[a];
            count += many;
            assert!(2 * 8 >= r);
            if 2 * 7 < r {
                sharp += many;
            }
            if support.contains(&(r + a)) {
                assert_eq!((r, a), (16, 16));
            }
        }
    }
    assert_eq!(count, 1u64 << 32);
    assert_eq!(sharp, 17 * 65536);
    // A test on a free diagonal block: ordinary trace is present on
    // the identity, whereas the chirality trace is present on the volume.
    let vol_sign = (-1i64).pow(32 * 31 / 2);
    assert_eq!(vol_sign, 1);
    assert_eq!(16 / 2, 8);
    println!("{count} PBW words by bidegree, surviving twist lengths {support:?}; q^7 misses {sharp} normalized blades; q^8 covers all");
    // Reduced four-generator controls on actual signed monomials at t=3.
    // Keep active first two, radical last two. Realize normalized Cl4
    // over Gaussian integers as two Pauli pairs with preceding Z strings.
    let mut nz = vec![];
    for mask in 0u32..16 {
        let mut tr = [0i64; 2];
        let mut plain = [0i64; 2];
        for column in 0u32..4 {
            let mut x = column;
            let mut phase = 0;
            let mut mag = 1;
            for j in (0..4).rev() {
                if mask >> j & 1 == 0 {
                    continue;
                }
                let axis = j / 2;
                phase += 2 * (x & ((1 << axis) - 1)).count_ones();
                if j % 2 == 1 {
                    phase += 1 + 2 * ((x >> axis) & 1)
                }
                x ^= 1 << axis;
                if j >= 2 {
                    mag *= 3
                }
            }
            if x == column {
                let val = mag * if phase % 4 >= 2 { -1 } else { 1 };
                plain[(phase % 2) as usize] += val;
                tr[(phase % 2) as usize] += val * (-1i64).pow(x.count_ones());
            }
        }
        if tr != [0, 0] {
            nz.push((mask, tr));
        }
        assert_eq!(plain, if mask == 0 { [4, 0] } else { [0, 0] });
    }
    assert_eq!(nz, [(15, [-36, 0])]);
    println!("Cl4 signed matrices q=9: chirality trace {nz:?}, ordinary trace 4 only on scalar. Volume orientation sign is conventional.");
}

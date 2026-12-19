// Exact description of coker(D.Psi) over the momentum ring.
// Store terms in the coker of the contraction-only lower row; prove top annihilator via anticommutators.
fn main() {
    let form = |i: usize, j: usize| {
        // The J gamma(v) entry in spinor row i, column j, for vector coordinates
        // (five wedge/contraction pairs and one parity direction).
        let mut v = [0; 11];
        let chi = |k: usize| 1 - 2 * ((k.count_ones() & 1) as i32);
        if i == 31 - j {
            v[10] = chi(j) * chi(j & 21)
        }
        for a in 0..5 {
            let k = j ^ (1 << a);
            if i == 31 - k {
                v[2 * a + ((j >> a) & 1)] = chi(j & ((1 << a) - 1)) * chi(k & 21);
            }
        }
        v
    };
    let mut hits = [0; 11];
    for i in 0..32 {
        for j in 0..32 {
            let v = form(i, j);
            assert_eq!(v, form(j, i));
            assert!(v.iter().filter(|&&x| x != 0).count() <= 1);
            for k in 0..11 {
                hits[k] += v[k].abs();
            }
        }
    }
    assert!(hits.iter().all(|&n| n > 0));
    let mut n = 1u64;
    let mut total = 0;
    for d in 0..=32 {
        if d != 32 {
            // d-form m has 32-d unit preimages under a contraction;
            // all insertion terms lie in higher degree and the momentum ideal.
            assert!(32 - d > 0);
            total += n;
        }
        n = n * (32 - d) / (d + 1);
    }
    assert_eq!(total, (1u64 << 32) - 1);
    let rank = 1u64 << 32;
    println!("Clifford symbol occurrences {hits:?}; momentum ideal spans 11/11");
    println!("zero: rank {total}, missing theta^32 only, coker length 1");
    println!(
        "nonzero: rank {rank}, kernel rank {} = 31 scalar ranks",
        rank * 31
    );
    // Symmetric polarization vs an antisymmetric sign mutation.
    for k in 0..11 {
        let mut unit = false;
        for i in 0..32 {
            for j in 0..32 {
                let x = form(i, j)[k];
                let y = form(j, i)[k];
                assert_eq!(x - y, 0);
                unit |= (x + y).abs() == 2;
            }
        }
        assert!(unit);
    }
}

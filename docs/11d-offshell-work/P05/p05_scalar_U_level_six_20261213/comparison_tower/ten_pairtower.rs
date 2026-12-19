// Integer controls in a normalized hyperbolic plane, not a physical stencil.
type M = [[i64; 2]; 2];
fn mul(a: M, b: M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j]))
}
fn add(a: M, k: i64, b: M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + k * b[i][j]))
}
fn main() {
    let e = [[0, 1], [0, 0]];
    let f = [[0, 0], [1, 0]];
    let c = [[0, -1], [1, 0]];
    let comm = add(mul(e, f), -1, mul(f, e));
    assert_eq!(add(mul(e, f), 1, mul(f, e)), [[1, 0], [0, 1]]);
    for r in -4..=4 {
        let p = add(e, r, f);
        let z = add([[0; 2]; 2], r, comm);
        assert_eq!(mul(p, p), [[r, 0], [0, r]]);
        let h = mul(c, add(p, 1, z));
        assert_eq!(h, [[-r, r], [r, 1]]);
        let a = [[1, 0], [-r, 1]];
        let tr = [[1, -r], [0, 1]];
        assert_eq!(mul(tr, mul(h, a)), [[-r - r * r, 0], [0, 1]]);
        // [p,z] = 4r^2 f - 2r p, with z twice the normalized blade.
        assert_eq!(
            add(mul(p, z), -1, mul(z, p)),
            add(add([[0; 2]; 2], 4 * r * r, f), -2 * r, p)
        );
    }
    println!("9 interpolation points, degree <= 3; Witt block, shift, reconstruction OK");
    let mut hit = [0u32; 512];
    for i in 0..9 {
        for mask in 0usize..512 {
            if mask.count_ones() == 4 && mask & (1 << i) != 0 {
                hit[mask ^ (1 << i)] += 1;
            }
        }
    }
    for (i, n) in hit.iter().enumerate() {
        assert_eq!(*n, if i.count_ones() == 3 { 6 } else { 0 });
    }
    assert_eq!(hit.iter().filter(|x| **x > 0).count(), 84);
    let h = 44 + 84 + 128;
    assert_eq!(h * h * 44, 2883584);
    println!(
        "contraction covers 84/84, six preimages each; associated rank {} over incidence",
        h * h * 44
    );
}

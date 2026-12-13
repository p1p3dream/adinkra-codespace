fn poly(ones: usize, n: usize) -> Vec<i128> {
    let mut p = vec![1];
    for j in 0..n {
        let mut q = vec![0; p.len() + 1];
        for (i, &c) in p.iter().enumerate() {
            q[i + 1] += c;
            if j < ones {
                q[i] -= c;
            }
        }
        p = q;
    }
    p
}
fn main() {
    let n: usize = include_str!("../garden/independent.log")
        .split("restriction multiplicity ")
        .nth(1)
        .unwrap()
        .split(',')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    let zero = poly(0, n);
    let id = poly(n, n);
    let mut survivors = vec![];
    for r in 0..=n {
        let f = poly(r, n);
        if f == zero || f == id {
            survivors.push(r);
        }
    }
    assert_eq!(survivors, [0, 128]);
    // A non-scalar projection onto half the space would survive with two scalar blocks.
    let mut mixed = vec![0; n + 1];
    mixed[n / 2..].copy_from_slice(&poly(n / 2, n / 2));
    assert_eq!(mixed, poly(64, n));
    assert_ne!(mixed, zero);
    assert_ne!(mixed, id);
    println!("characteristic polynomials: 129 ranks, 129 coefficients each, survivors={survivors:?}; two-block control admits 64");
}

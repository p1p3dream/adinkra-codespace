fn dim(a: [i64; 5]) -> i128 {
    let rho = [8, 6, 4, 2, 0];
    let mut b = rho;
    for i in 0..5 {
        for k in 0..=i.min(3) {
            b[k] += a[i] * if i < 3 { 2 } else { 1 }
        }
    }
    b[4] += a[4] - a[3];
    let f = |v: [i64; 5]| {
        let mut t = 1i128;
        for i in 0..5 {
            for j in 0..i {
                t *= i128::from(v[j] * v[j] - v[i] * v[i]);
            }
        }
        t
    };
    assert_eq!(f(b) % f(rho), 0);
    f(b) / f(rho)
}
fn main() {
    for h in [8, 9] {
        let mut min = i128::MAX;
        let mut count = 0;
        for mut j in 0..5 * 5 * 5 * 10 * 10 {
            let a = std::array::from_fn(|i| {
                let radix = if i < 3 { 5 } else { 10 };
                let z = j % radix;
                j /= radix;
                z
            });
            if a[0] * 2 + a[1] * 2 + a[2] * 2 + a[3] + a[4] == h {
                min = min.min(dim(a));
                count += 1;
            }
        }
        println!("doubled first {h}: {count} D5 types, min {min}");
        assert!(min >= 660);
    }
    // D4 branching shape test on the top: numerical boundary examples only.
    for i in 0..=6 {
        for j in 0..=i {
            for k in 0..=j {
                for l in 0..=k {
                    let count = (1 + i - j) * (1 + j - k) * (1 + k - l) * (1 + 2 * l);
                    if count <= 2 {
                        println!(
                            "B4 doubled tails {:?} -> {count} summands",
                            [2 * i, 2 * j, 2 * k, 2 * l]
                        );
                    }
                }
            }
        }
    }
}

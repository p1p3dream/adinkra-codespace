use std::collections::BTreeMap as Map;
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn main() {
    for k in [3] {
        let sets: Vec<_> = (0u32..512).filter(|x| x.count_ones() == k).collect();
        let n = sets.len();
        let eig = |h: u32| ((k - h) * (9 - k - h)) as i128 - h as i128;
        let mut rows = vec![];
        for h in 0..=k {
            let mut z = vec![0i128; n];
            z[0] = 1;
            let mut d = 1;
            for j in 0..=k {
                if j == h {
                    continue;
                }
                z = (0..n)
                    .map(|i| {
                        (0..n)
                            .filter(|&r| (sets[r] ^ sets[i]).count_ones() == 2)
                            .map(|r| z[r])
                            .sum::<i128>()
                            - eig(j) * z[i]
                    })
                    .collect();
                d *= eig(h) - eig(j);
            }
            let g = z.iter().copied().fold(d, gcd) * d.signum();
            d /= g;
            for v in &mut z {
                *v /= g
            }
            assert_eq!(z.iter().map(|v| v * v).sum::<i128>(), d * z[0]);
            assert_eq!(z[0] * n as i128 % d, 0);
            let dim = z[0] * n as i128 / d;

            let cross = |m: u32| {
                sets.iter()
                    .zip(&z)
                    .filter(|(&i, _)| i & m == i)
                    .map(|(_, x)| x)
                    .sum::<i128>()
            };
            let r = [
                z[0],
                z[sets.iter().position(|&x| x == 25).unwrap()],
                cross(15),
                cross(57),
            ];
            println!("{h}: {r:?}/{d}");
            rows.push(r);
        }
        let [a, b] = [&rows[2], &rows[3]];
        for i in [0, 2] {
            let d = a[i] * b[i + 1] - a[i + 1] * b[i];
            assert_ne!(d, 0);
            println!("det at {i}: {d}");
        }
        assert_ne!(a[1] * b[1], 0);
        let a = [[15, -2, 9], [40, -2, -16], [10, 1, 2]];
        for i in 0..3 {
            let u = a[i];
            let v = a[(i + 1) % 3];
            assert_ne!(u[1] * v[2] - u[2] * v[1], 0);
        }
    }
}

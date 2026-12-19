mod alg {
    #![allow(dead_code)]
    include!("count.rs");
    fn b4dim(w: &[i32]) -> i128 {
        let rho = [7, 5, 3, 1];
        let (mut x, mut y) = (1i128, 1i128);
        for i in 0..4 {
            let a = (w[i] + rho[i]) as i128;
            let r = rho[i] as i128;
            x *= a;
            y *= r;
            for j in i + 1..4 {
                let b = (w[j] + rho[j]) as i128;
                let s = rho[j] as i128;
                x *= a * a - b * b;
                y *= r * r - s * s;
            }
        }
        assert_eq!(x % y, 0);
        x / y
    }
    pub fn compact() {
        let mut perm = vec![];
        permutations(&mut [0, 1, 2, 3, 4], 0, &mut perm);
        let rho = [9, 7, 5, 3, 1];
        let top = [8, 2, 2, 2, 0];
        let l: V = std::array::from_fn(|i| rho[i] + top[i]);
        type Row = BTreeMap<V, i64>;
        let mut t = Row::new();
        for (p, s) in perm {
            for flip in 0u32..32 {
                let k: V = std::array::from_fn(|i| {
                    if flip >> i & 1 == 0 {
                        l[p[i]] - rho[i]
                    } else {
                        -l[p[i]] - rho[i]
                    }
                });
                if k[0] >= -8 {
                    *t.entry(k).or_default() += if flip.count_ones() % 2 == 0 { s } else { -s };
                }
            }
        }
        // Multiply by the inverse of the nine positive-root factors not in B4.
        // Keep only boost >= -4. Each such root has boost +1.
        for (i, s) in [
            (0, 0),
            (1, 1),
            (1, -1),
            (2, 1),
            (2, -1),
            (3, 1),
            (3, -1),
            (4, 1),
            (4, -1),
        ] {
            let mut z = Row::new();
            for (k, x) in t {
                let mut w = k;
                while w[0] >= -8 {
                    *z.entry(w).or_default() += x;
                    w[0] -= 2;
                    if i != 0 {
                        w[i] -= 2 * s;
                    }
                }
            }
            t = z;
        }
        let mut roster = BTreeMap::new();
        for (w, n) in t {
            if n != 0 && w[1] >= w[2] && w[2] >= w[3] && w[3] >= w[4] && w[4] >= 0 {
                assert!(n > 0 && w[0] % 2 == 0);
                let k = w[0] / 2;
                let dims = b4dim(&w[1..]);
                println!(
                    "boost {k:2} weight {:?} dim {dims:4} multiplicity {n}",
                    w[1..].iter().map(|i| i / 2).collect::<Vec<_>>()
                );
                roster
                    .entry(k)
                    .or_insert_with(Vec::new)
                    .push((w[1..].to_vec(), dims, n));
            }
        }
        for (mu, rows) in &roster {
            assert_eq!(rows, &roster[&-mu]);
            let counts: Vec<_> = (0..=4)
                .filter(|d| (*d + *mu - 1) % 2 == 0 && *d + *mu < 1)
                .collect();
            let sum = rows
                .iter()
                .map(|(_, d, n)| d * i128::from(*n))
                .sum::<i128>();
            println!("boost {mu:2} total {sum:4} negative raw counts {counts:?}");
        }
        assert_eq!(roster[&-4], vec![(vec![2, 2, 2, 0], 84, 1)]);
        assert_eq!(
            roster
                .values()
                .flatten()
                .map(|(_, d, n)| d * i128::from(*n))
                .sum::<i128>(),
            58344
        );
    }
}
fn main() {
    alg::compact();
}

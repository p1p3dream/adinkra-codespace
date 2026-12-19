mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let z = nums(include_str!("ten_ladder.log").lines().nth(1).unwrap());
        let a = &z[z.len() - 64..];
        let scale = 3628800i128;
        let dims = [9, 36, 84, 126, 44, 231, 594, 924];
        let k = 27720i128 * 11 * 13;
        let b: [[i128; 8]; 8] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let v = k * a[8 * i + j] as i128;
                assert_eq!(v % (scale * dims[i]), 0);
                v / (scale * dims[i])
            })
        });
        for x in b {
            assert_eq!(x.iter().sum::<i128>(), 9 * k);
        }
        let f = |i: usize| {
            let mut v: [i128; 8] = std::array::from_fn(|j| i128::from(i == j));
            for a in [9, 5, -3] {
                v = std::array::from_fn(|j| {
                    b[j].iter().zip(v).map(|(&q, z)| q * z).sum::<i128>() - k * a * v[j]
                });
            }
            v
        };
        let mut piv: M<usize, ([i128; 8], [i128; 8])> = M::new();
        for i in [0, 2, 5, 1] {
            let mut v = f(i);
            let mut x = [0i128; 8];
            x[i] = 1;
            for (&j, &(q, r)) in &piv {
                let a = v[j];
                let t = q[j];
                let g = gcd(a, t);
                for d in 0..8 {
                    v[d] = v[d] * (t / g) - q[d] * (a / g);
                    x[d] = x[d] * (t / g) - r[d] * (a / g);
                }
            }
            if let Some(j) = v.iter().position(|&n| n != 0) {
                piv.insert(j, (v, x));
                println!("pivot column {i} row {j}");
            } else {
                println!("dependence {x:?}")
            }
        }
        println!("rank {}", piv.len());
    }
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
}
fn main() {
    f::run()
}

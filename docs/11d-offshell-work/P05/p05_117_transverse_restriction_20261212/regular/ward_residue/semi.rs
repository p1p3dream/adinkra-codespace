#[allow(dead_code)]
mod ch {
    include!("../character/count.rs");
    fn exterior(v: &[W], j: usize) -> Sum {
        let mut g = vec![Sum::new(); j + 1];
        g[0].insert([0; 4], 1);
        for &x in v {
            for i in (1..=j).rev() {
                for (y, m) in g[i - 1].clone() {
                    *g[i].entry(add(x, y)).or_default() += m;
                }
            }
        }
        g.pop().unwrap()
    }
    fn alternant(z: &Sum) -> i64 {
        let r = [6, 4, 2, 0];
        let mut ans = 0;
        for mut n in 0..24 {
            let mut wr = r;
            let mut sign = 1;
            for i in 0..4 {
                let j = i + n % (4 - i);
                n /= 4 - i;
                if i != j {
                    sign = -sign;
                }
                wr.swap(i, j);
            }
            ans += sign * z.get(&add([1; 4], sub(r, wr))).unwrap_or(&0);
        }
        ans
    }
    pub fn run() {
        let spin: Vec<W> = (0..16)
            .map(|i| std::array::from_fn(|j| 1 - 2 * (i >> j & 1)))
            .collect();
        let mut y = Sum::new();
        for m in 0..256 {
            let mut w = [0; 4];
            for i in 0..8 {
                w = if m >> i & 1 == 0 {
                    add(w, spin[2 * i])
                } else {
                    sub(w, spin[2 * i])
                };
            }
            let a = w.map(|k| k / 2);
            if a[0] % 2 == 0 {
                *y.entry(a).or_default() += 1;
            }
        }
        assert_eq!(
            highest(y.clone(), true),
            Sum::from([([4, 0, 0, 0], 1), ([2, 2, 2, 0], 1)])
        );
        let m = exterior(&spin, 3);
        assert_eq!(
            highest(m.clone(), true),
            Sum::from([([3, 1, 1, 1], 1), ([3, 3, 1, 1], 1)])
        );
        let z = mul(&y, &m);
        let g = highest(z.clone(), false);
        let b = highest(z.clone(), true);
        let sum: i64 = b.iter().map(|(&w, n)| spin9dim(w) * n).sum();
        assert_eq!(sum, 71680);
        let n = alternant(&z);
        assert_eq!(g[&[1; 4]], n);
        assert_eq!(g[&[-1; 4]], n);
        assert!(!g.contains_key(&[0; 4]));
        assert_eq!(n, b.values().sum::<i64>());
        println!("Y+ dimension {sum}; Spin(9) types {}, copies {n}; GL4 trivial 0, each half determinant {n}",b.len());
        println!("Spin(9) highest weights with multiplicities {b:?}");
    }
}
fn main() {
    ch::run();
}

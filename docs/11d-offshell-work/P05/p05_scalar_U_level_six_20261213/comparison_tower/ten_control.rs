// Check the cubic and quartic covariants on the smooth line using the existing spin convention.
mod spin {
    include!("neutral.rs");
    pub fn test() {
        let z = sum(unit(0), unit(7), 1);
        let dot = |a: S, b: S| pair(a, gamma(3, gamma(4, b)));
        let beta = |a: S, b: S| {
            let mut q = [0; 11];
            for j in 0..10 {
                q[j] = 2 * pair(a, gamma((j + 5) % 10, b));
            }
            q[10] = pair(a, gamma(10, b));
            q
        };
        let eval = |a: S, b: S| {
            beta(z, a)
                .into_iter()
                .enumerate()
                .fold([0; 32], |r, (i, n)| sum(r, gamma(i, b), n))
        };
        let check = |f: S| {
            assert_eq!(gamma(8, f), [0; 32]);
            assert_eq!(gamma(9, f), [0; 32]);
        };
        let mut c = vec![];
        let mut p = vec![];
        let mut tr = vec![];
        for a in 0..32 {
            let b = unit(a);
            let q = beta(z, b);
            p.push(q.to_vec());
            let y = eval(b, z);
            check(y);
            assert_eq!(dot(z, y), 0);
            c.push(y.to_vec());
            // trace 3 of z*z*y and 30 times its trace-free part in Sym^3 of the eight.
            let r = sum([0; 32], y, dot(z, z));
            tr.push(r.to_vec());
        }
        assert_ne!(dot(z, z), 0);
        assert_eq!(rank(p), 9);
        assert_eq!(rank(c), 7);
        assert_eq!(rank(tr), 7);
        for i in 0..8 {
            for j in 0..8 {
                let v = dot(unit(i), unit(j));
                assert_eq!(v, dot(unit(j), unit(i)));
                assert_eq!(v.abs(), (i + j == 7) as i64);
            }
        }
        let mut ranks = vec![];
        for v in [z, sum(unit(0), unit(7), -1)] {
            let mut a = vec![];
            for i in 0..8 {
                for j in i..8 {
                    for k in j..8 {
                        let mut n =
                            10 * (z[i] * z[j] * v[k] + z[i] * v[j] * z[k] + v[i] * z[j] * z[k]);
                        for (b, c, d) in [(i, j, k), (j, k, i), (k, i, j)] {
                            n -= dot(unit(b), unit(c)) * (dot(z, z) * v[d] + 2 * dot(z, v) * z[d]);
                        }
                        a.push(n)
                    }
                }
            }
            assert!(a.iter().any(|&u| u != 0));
            ranks.push(a)
        }
        assert_eq!(rank(ranks), 2);
        assert_eq!(gen(8, z), [0; 32]);
        assert_ne!(gen(8, gamma(10, z)), gamma(10, gen(8, z)));
        assert_eq!(dot(unit(0), unit(0)), 0);
        println!("smooth: polar 9, gamma(beta) 7, metric {}, trace and harmonic projections both survive. Cartan norm control 0",dot(z,z));
    }
}
fn main() {
    spin::test()
}

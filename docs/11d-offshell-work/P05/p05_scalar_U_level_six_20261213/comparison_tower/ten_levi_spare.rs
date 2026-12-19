mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = [0; 3];
        let mut u = Set::new();
        for s in include_str!("ten_levi_cases.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
        {
            let k = nums(s);
            assert!(u.insert(k.clone()));
            if k[0] != 77 {
                println!("{s}");
                n[2] += 1;
                continue;
            }
            let mut ok = true;
            for &i in &k {
                let b = |r| i64::from(i == r);
                let c = |w| a.rows[&w][i as usize];
                let g = |j: usize| {
                    let mut z = [0; 5];
                    z[0] = 14;
                    z[1..j + 1].fill(2);
                    c(z)
                };
                assert_eq!(c([15, 1, 1, 1, 1]), b(77));
                for (&w, r) in &a.rows {
                    if w[0] >= 15 && w != [15, 1, 1, 1, 1] {
                        assert_eq!(r[i as usize], 0);
                    }
                }
                assert_eq!(g(2) + g(3), 2 * b(77) + b(44));
                if k.contains(&46) {
                    continue;
                }
                assert_eq!(g(0) + g(1), 2 * b(77) + b(42));
                assert_eq!(g(1) + g(2), 2 * b(77) + b(43));
                assert_eq!(g(3), b(77) + b(45));
                assert_eq!(g(4), b(77));
                assert_eq!(g(1), b(77) + b(45) - b(44) + b(43));
                let w = c([13, 3, 3, 1, 1]);
                let diff = w + g(1) - (3 * b(77) + b(45) + b(43));
                assert_eq!(diff, b(29) - b(30));
                ok &= diff == 0;
            }
            if !k.contains(&44) {
                println!("budget {k:?}");
                n[0] += 1
            } else if !k.contains(&46) && ok {
                assert_ne!(k.contains(&42), k.contains(&43));
                println!("spare {k:?}");
                n[1] += 1
            } else {
                println!("{s}");
                n[2] += 1
            }
        }
        assert_eq!(u.len(), 35);
        assert_eq!(n, [1, 6, 28]);
        println!("cuts {n:?}");
    }
}
fn main() {
    x::run()
}

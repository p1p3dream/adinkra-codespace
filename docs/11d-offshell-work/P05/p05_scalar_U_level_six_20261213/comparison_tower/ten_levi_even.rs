mod f {
    include!("ten_sparse.rs");
    type A = [i64; 7];
    fn dot(x: A, y: A) -> i64 {
        (0..7).map(|i| x[i] * y[i]).sum()
    }
    pub fn run() {
        let a = data();
        let mut cnt = 0;
        let mut even = M::new();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let t = nums(l);
            let key = a.keys.binary_search(&label(&t)).unwrap();
            for e in t[5..].chunks_exact(6) {
                even.entry(label(e)).or_insert([0; N])[key] = e[5];
            }
        }
        let mut tests = 0;
        for l in include_str!("ten_marked_form.log")
            .lines()
            .filter(|l| l.starts_with("pending [45, 44,"))
        {
            let k: [usize; 7] = nums(l)
                .into_iter()
                .map(|x| x as usize)
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            if k[..6] != [45, 44, 30, 29, 28, 20] || ![9, 11].contains(&k[6]) {
                continue;
            }
            let rays: Vec<A> = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|l| l.starts_with(&format!("list {k:?} ")))
                    .unwrap()
                    .split_once(']')
                    .unwrap()
                    .1,
            )
            .chunks(7)
            .map(|x| x.try_into().unwrap())
            .collect();
            let restrict = |x: &Row| k.map(|i| x[i]);
            for (&w, c) in &a.rows {
                if w[0] >= 13 {
                    let z = restrict(c);
                    for x in &rays {
                        let y = dot(*x, z);
                        let b = |j| k.iter().position(|&i| i == j).map_or(0, |i| x[i]);
                        assert_eq!(
                            y,
                            match w {
                                [14, 2, 2, 2, 0] => b(45),
                                [13, 1, 1, 1, 1] => b(45) + b(29) - b(28) - b(30),
                                [13, 3, 1, 1, 1] => b(45) - b(29) + b(28) + b(30),
                                [13, 3, 3, 1, 1] => b(45) + b(29) - b(30),
                                [13, 3, 3, 3, 1] => b(45) + b(30),
                                _ => 0,
                            }
                        );

                        assert_eq!(b(44), b(45));
                    }
                }
            }
            if rays.iter().any(|r| r[0] == 0) {
                println!("unbounded {k:?}");
                continue;
            }
            let hi: A = std::array::from_fn(|j| rays.iter().map(|r| r[j] / r[0]).max().unwrap());
            let mut n = [0; 4];
            let mut left = vec![];
            for p in 1..=hi[2] {
                for q in 1..=hi[3] {
                    for r in 1..=hi[4] {
                        for s in 1..=hi[5] {
                            for t in 1..=hi[6] {
                                let x = [1, 1, p, q, r, s, t];
                                tests += 1;
                                assert!(tests < 2000000);
                                if k[2] == 29 && p != q || k[2] == 30 && q != r + p {
                                    continue;
                                }
                                n[0] += 1;
                                let val = |w: W| a.rows.get(&w).map_or(0, |z| dot(x, restrict(z)));
                                if constraints_here(&a, &k, x) {
                                    continue;
                                }
                                n[1] += 1;
                                if a.pf
                                    .iter()
                                    .any(|(&w, z)| val(w) == 0 && dot(x, restrict(z)) != 0)
                                {
                                    continue;
                                }
                                n[2] += 1;
                                if val(NAMES[8]) == 0 {
                                    continue;
                                }
                                n[3] += 1;
                                let bad: Vec<_> = even
                                    .iter()
                                    .filter_map(|(&w, z)| {
                                        let t = dot(x, restrict(z));
                                        if val(w) == 0 && t != 0 {
                                            Some((w, t))
                                        } else {
                                            None
                                        }
                                    })
                                    .collect();
                                println!("{k:?} {x:?} {} first {:?}", bad.len(), bad.first());
                                if bad.is_empty() {
                                    left.push(x);
                                }
                            }
                        }
                    }
                }
            }
            if left.is_empty() {
                cnt += 1
            }
            println!("bounded {k:?} {hi:?} {n:?} {:?}", left.first());
        }
        println!("exclusions {cnt} boxes {tests}");
    }
    fn constraints_here(a: &Table, k: &[usize; 7], x: A) -> bool {
        let v = |w: W| dot(x, k.map(|i| a.rows[&w][i]));
        a.rows.values().any(|c| dot(x, k.map(|i| c[i])) < 0)
            || [(6, 0), (3, 0), (4, 0), (8, 0), (6, 1), (7, 1)]
                .iter()
                .any(|&(i, j)| v(NAMES[i]) < v(NAMES[j]))
    }
}
fn main() {
    f::run()
}

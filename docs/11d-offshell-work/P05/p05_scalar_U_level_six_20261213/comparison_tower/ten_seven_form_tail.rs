mod cert {
    include!("ten_sparse.rs");
    type P = [i128; 7];
    fn dot(x: P, y: P) -> i128 {
        x.iter().zip(y).map(|(&a, b)| a * b).sum()
    }
    fn rays(l: &str) -> Vec<P> {
        let v = nums(l.split_once(']').unwrap().1);
        assert_eq!(v.len() % 7, 0);
        assert!(!v.is_empty());
        v.chunks(7)
            .map(|x| std::array::from_fn(|i| x[i] as i128))
            .collect()
    }
    fn id(l: &str) -> [usize; 7] {
        let v = nums(l.split(']').next().unwrap());
        assert_eq!(v.len(), 7);
        std::array::from_fn(|i| v[i] as usize)
    }

    pub fn run() {
        let a = data();

        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| (id(s), s))
            .collect();
        let mut cuts = 0;
        let mut done = include_str!("ten_seven_form.log").lines();
        let mut rem = M::new();
        for l in include_str!("ten_seven_transfer.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
        {
            let key = id(l);
            if let Some(x) = done.next() {
                assert_eq!(id(x), key);
                println!("{x}");
                cuts += usize::from(x.starts_with("form "));
                continue;
            }
            let r = rays(rank[&key]);
            let m = a.keys[key[0]][0] + 8;
            let mut tops = Set::new();
            let mut next = Set::new();
            let mut sign = Set::new();
            for x in r {
                let val = |w: W| {
                    a.rows.get(&w).map_or(0, |c| {
                        key.iter()
                            .zip(x)
                            .map(|(&i, z)| i128::from(c[i]) * z)
                            .sum::<i128>()
                    })
                };
                let t = val([m, 2, 2, 0, 0]);
                for &w in a.rows.keys() {
                    if w[0] >= m - 1 && val(w) != 0 {
                        assert!(w[0] <= m);
                        let tail = w[1..].iter().fold(0, |a, &b| a * 10 + b);
                        if w[0] == m {
                            tops.insert(tail);
                        } else {
                            next.insert(tail);
                        }
                    }
                }
                sign.insert((val([m - 1, 3, 3, 1, 1]) - t).signum());
            }
            if m >= 10
                && tops == Set::from([2200])
                && next.is_subset(&Set::from([1111, 3111, 3311]))
                && sign == Set::from([0])
            {
                assert!([44, 106].contains(&key[0]));
                cuts += 1;
                println!("form {key:?}");
                continue;
            }
            *rem.entry((key[0], tops, next)).or_insert(0) += 1;
            println!("pending {key:?}");
        }
        for (k, v) in rem {
            eprintln!("{k:?}: {v}");
        }
        println!("form cuts {cuts}, {} pending", 311 - cuts);
    }
}
fn main() {
    cert::run()
}

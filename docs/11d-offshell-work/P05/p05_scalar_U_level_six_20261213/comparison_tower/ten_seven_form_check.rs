mod cert {
    include!("ten_sparse.rs");
    fn id(l: &str) -> [usize; 7] {
        let v = nums(l.split(']').next().unwrap());
        assert_eq!(v.len(), 7);
        std::array::from_fn(|i| v[i] as usize)
    }

    pub fn run() {
        let a = data();
        let mut todo: Set<_> = include_str!("ten_seven_transfer.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
            .map(id)
            .collect();
        assert_eq!(todo.len(), 311);
        let mut count = M::new();
        let mut keep = 0;
        for l in include_str!("ten_seven_form_tail.log").lines().take(311) {
            let key = id(l);
            assert!(todo.remove(&key));
            if l.starts_with("pending ") {
                keep += 1;
                continue;
            }
            assert!(l.starts_with("form "));
            let n = a.keys[key[0]][0];
            assert!([6, 8].contains(&n));
            let [p, q, r, s, o, _, _] = key.map(|i| a.keys[i]);
            assert_eq!(
                [p, q, r, s],
                [
                    [n, 2, 2, 0, 0],
                    [n, 2, 0, 0, 0],
                    [n - 1, 3, 1, 1, 1],
                    [n - 1, 1, 1, 1, 1]
                ]
            );
            assert!(o[0] <= n - 2);
            let m = n + 8;
            for (&w, cs) in &a.rows {
                if w[0] < m - 1 {
                    continue;
                }
                let x = cs[key[0]] + cs[key[1]];
                let y = cs[key[2]];
                let z = cs[key[3]];
                let expected = if w == [m, 2, 2, 0, 0] || w == [m - 1, 3, 3, 1, 1] {
                    (1, 0, 0)
                } else if w == [m - 1, 1, 1, 1, 1] {
                    (1, -1, 1)
                } else if w == [m - 1, 3, 1, 1, 1] {
                    (1, 1, 0)
                } else {
                    (0, 0, 0)
                };
                assert_eq!((x, y, z), expected);
                assert!(key[4..].iter().all(|&j| cs[j] == 0));
            }
            let p0 = a.rows[&[m, 0, 0, 0, 0]];
            let p1 = a.rows[&[m, 2, 0, 0, 0]];
            assert!(p0[key[0]] == -p0[key[1]] && p0[key[0]] != 0);
            assert!(key.iter().all(|&i| p0[i] == -p1[i]));
            *count.entry(m).or_insert(0) += 1;
        }
        assert!(todo.is_empty());
        assert_eq!(keep, 220);
        println!("independent package-prefix proof {count:?}, {keep} pending");
    }
}
fn main() {
    cert::run()
}

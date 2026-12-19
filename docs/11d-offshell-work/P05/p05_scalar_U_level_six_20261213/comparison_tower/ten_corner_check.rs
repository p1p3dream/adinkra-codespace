mod ind {
    include!("ten_sparse.rs");
    fn w(v: &str) -> W {
        if v.len() == 6 {
            let mut z = w(&v[1..]);
            z[0] += 10;
            z
        } else {
            assert_eq!(v.len(), 5);
            std::array::from_fn(|i| i64::from(v.as_bytes()[i] - b'0'))
        }
    }
    pub fn run() {
        let tab = data();
        let mut tags = Set::new();
        let mut seen = Set::new();
        for l in include_str!("ten_seven_peak.log")
            .lines()
            .filter(|x| x.starts_with("pending "))
        {
            assert!(seen.insert(l));
            let key = nums(l);
            if key[..6] != [45, 44, 28, 27, 19, 18] {
                println!("{l}");
                continue;
            }
            let j = key[6] as usize;
            assert!(tags.insert(j));
            let s = include_str!("ten_seven_rank.log")
                .lines()
                .find(|s| s.starts_with(&format!("list {key:?} ")))
                .unwrap();
            let v = nums(s.split_once(']').unwrap().1);
            assert_eq!(v.len() % 7, 0);
            assert!(v.len() > 0);
            let mut n = 0;
            for x in v.chunks(7) {
                let [t, f, z, _, y, u, b] = <[i64; 7]>::try_from(x).unwrap();
                assert_eq!(t, f);
                assert!(0 <= y && y <= t && u >= y);
                let e = u - y;
                let mut expected = M::new();
                for (a, which) in [
                    (t, "77551 95553 104444 106442 106620 115511 115531 124440"),
                    (y, "66644 66662 77553 77731 86640 88442 88620 95551 106440"),
                    (u, "77711"),
                    (e, "88600"),
                    (t + z + y, "86444"),
                    (t + y, "86642 97531"),
                    (t - y, "66660 88440"),
                    (t + z + u, "97511"),
                ] {
                    for k in which.split_whitespace() {
                        assert_eq!(expected.insert(w(k), a), None)
                    }
                }
                if j == 9 {
                    for k in ["66644", "77711"] {
                        *expected.get_mut(&w(k)).unwrap() += b;
                    }
                    assert!(b <= t - y || b == 0);
                }
                if j == 10 {
                    for (sign, names) in [
                        (-1, "66660 77711"),
                        (1, "66664 75555 77553 77731 86444 86640 86642 95551"),
                    ] {
                        for k in names.split_whitespace() {
                            *expected.entry(w(k)).or_default() += b * sign
                        }
                    }
                }
                for (&p, c) in &tab.rows {
                    if p.iter().sum::<i64>() >= 26
                        || p[..4].iter().sum::<i64>() >= 24
                        || p[..3].iter().sum::<i64>() >= 21
                    {
                        let v: i64 = key.iter().zip(x).map(|(&i, &d)| c[i as usize] * d).sum();
                        assert_eq!(
                            expected.remove(&p).unwrap_or(0),
                            v,
                            "key={key:?}, weight={p:?}"
                        );
                    }
                }
                assert!(expected.values().all(|&i| i == 0));
                if j != 17 && t == y {
                    assert_eq!(e, 0)
                }
                n += 1;
            }
            println!(
                "checked {key:?} rays {n} branch {}",
                match j {
                    9 => "corner",
                    10 => "compression",
                    17 => "extended",
                    _ => "unchanged",
                }
            );
        }
        assert_eq!(tags, (0..18).filter(|x| *x != 11 && *x != 16).collect());
        assert_eq!(seen.len(), 157);
        println!("16 prefix checks; {} pending", seen.len() - tags.len());
    }
}
fn main() {
    ind::run()
}

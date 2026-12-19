mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }

    fn value(r: &Row, ids: &[usize]) -> i128 {
        ids.iter().map(|&i| i128::from(r[i])).sum()
    }

    pub fn run() {
        let mut a = data();
        let mut i = 0;
        for l in include_str!("ten_integer.log")
            .lines()
            .filter(|s| s.starts_with("even "))
        {
            let v = nums(l);
            assert_eq!(label(&v), a.keys[i]);
            assert_eq!(v.len() % 6, 5);
            for t in v[5..].chunks(6) {
                assert!(t[4] > 0 && t[4] % 2 == 0);
                a.pf.entry(label(t)).or_insert([0; N])[i] = t[5];
            }
            i += 1;
        }
        assert_eq!(i, N);
        assert_eq!(a.pf.len(), 542);
        let mut r = constraints(&a);
        let mut edge = [0; N];
        for j in 12..27 {
            edge[j] = a.rows[&[12, 2, 2, 0, 0]][j] + a.rows[&[12, 2, 2, 2, 0]][j];
        }
        println!("edge {:?}", &edge[12..27]);
        r.push(edge);

        let d: Row = std::array::from_fn(|j| dimension(a.keys[j]));
        r.pop();
        for mut ids in [vec![45, 46, 30, 31, 27, 28, 27, 42, 43, 11, 17]] {
            let p: i64 = ids.iter().map(|&j| d[j]).sum();
            println!("root {p}");
            for j in [76, 147] {
                println!("row {j} {:?}", a.rows.keys().nth(j));
            }
            for (w, r) in &a.pf {
                if w[4] == 0 {
                    continue;
                }
                let m = a.rows.get(w).copied().unwrap_or([0; N]);
                let t = value(r, &ids);
                if t == 0 || value(&m, &ids) != 0 {
                    continue;
                }
                let choices: Vec<_> = (0..=76)
                    .filter(|&i| m[i] > 0 || i128::from(r[i]) * t < 0)
                    .map(|i| (d[i], i, m[i], r[i]))
                    .collect();
                println!(
                    "missing {w:?} trace {t} min {:?} affordable {:?}",
                    choices.iter().min(),
                    choices
                        .iter()
                        .filter(|c| c.0 + p <= 65536)
                        .collect::<Vec<_>>()
                );
            }
            for (k, r) in r.iter().enumerate() {
                let u = value(r, &ids);
                if u >= 0 {
                    continue;
                }
                let pos: Vec<_> = (0..=27)
                    .chain(42..=43)
                    .filter(|&i| r[i] > 0)
                    .map(|i| (i, d[i], r[i]))
                    .collect();
                println!("row {k} val {u} positive {pos:?}");
            }
            println!(
                "all affordable extra keys {:?}",
                (0..=76)
                    .filter(|&i| d[i] + p <= 65536)
                    .map(|i| (i, d[i]))
                    .collect::<Vec<_>>()
            );
        }
    }
}
fn main() {
    check::run();
}

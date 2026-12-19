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

    type B = [i64; 4];
    fn graph(t: B, nu: i64) -> Vec<(B, B)> {
        assert!(nu == 0 || nu == 1);
        let mut e = vec![];
        let mut queue = vec![t.map(|x| x + 1)];
        let mut seen = Set::new();
        while let Some(k) = queue.pop() {
            if !seen.insert(k) {
                continue;
            }
            for i in 0..4 {
                if k[i] <= t[i] {
                    continue;
                }
                let mut d = k;
                d[i] -= 2;
                if d[3] < 0 || d.windows(2).any(|z| z[0] < z[1]) {
                    continue;
                }
                queue.push(d);
            }
        }
        let full = seen.clone();
        if nu == 1 {
            seen.retain(|k| k[0] > t[0] || (1..4).all(|i| k[i] > t[i]));
        }
        let root = t.map(|v| v + 1);
        for &k in seen.iter().rev() {
            if k == root {
                continue;
            }
            let p = *seen
                .iter()
                .rev()
                .find(|j| j.iter().zip(k).map(|(&a, b)| (a - b).abs()).sum::<i64>() == 2 && **j > k)
                .unwrap();
            e.push((k, if k[3] == 0 { p } else { k }));
        }
        assert!(full.len() > 1);
        e
    }
    pub fn verify() {
        let a = data();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| (id(s), s))
            .collect();
        let mut left: Set<_> = include_str!("ten_seven_form_tail.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
            .map(id)
            .collect();
        assert_eq!(left.len(), 220);
        let mut open = 0;
        let mut count = 0;
        for l in include_str!("ten_seven_hit.log").lines().take(220) {
            let key = id(l);
            assert!(left.remove(&key));
            if l.starts_with("pending ") {
                open += 1;
                continue;
            }
            let mut line = l.split('"');
            let unit = nums(line.next().unwrap().split_once(']').unwrap().1);
            let mut rows = vec![];
            while let Some(tag) = line.next() {
                let z = nums(tag);
                let t: B = z[..4].try_into().unwrap();
                let n = nums(line.next().unwrap());
                assert_eq!(n.len(), 1);
                assert!(n[0] > 0);
                rows.push((t, graph(t, z[4]), n[0]));
            }
            let mut mutation = false;
            for x in rays(rank[&key]) {
                let m = a.keys[key[0]][0] + 8;
                let val = |w: W| {
                    a.rows.get(&w).map_or(0, |c| {
                        key.iter()
                            .zip(x)
                            .map(|(&i, z)| i128::from(c[i]) * z)
                            .sum::<i128>()
                    })
                };
                let at = |h: i64, w: B| val([h, w[0], w[1], w[2], w[3]]);
                let strict: i128 = unit
                    .chunks(2)
                    .map(|v| {
                        assert!(v[1] > 0);
                        i128::from(v[1]) * x[v[0] as usize]
                    })
                    .sum();
                let mut result = 0;
                for (t, edges, n) in &rows {
                    let mut test = at(m - 1, t.map(|v| v + 1)) - 2 * at(m, *t);
                    for &(u, v) in edges {
                        let common: i128 = a
                            .rows
                            .keys()
                            .filter(|w| {
                                w[0] == m
                                    && (0..4).all(|i| {
                                        (u[i] - w[i + 1]).abs() == 1 && (v[i] - w[i + 1]).abs() == 1
                                    })
                            })
                            .map(|&w| val(w))
                            .sum();
                        test += at(m - 1, u) - common;
                        if u != v {
                            test += at(m - 1, v) - common;
                        }
                    }
                    result += test * i128::from(*n);
                }
                assert!(result + strict <= 0);
                mutation |= strict > 0 && strict - result > 0;
            }
            assert!(mutation);
            count += 1;
        }
        assert!(left.is_empty());
        assert_eq!(open, 194);
        println!("{count} independent highest-pair trees, reversed-price controls rejected, {open} pending");
    }
}
fn main() {
    cert::verify()
}

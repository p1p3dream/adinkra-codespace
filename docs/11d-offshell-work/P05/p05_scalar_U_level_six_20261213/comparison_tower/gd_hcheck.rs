include!("gd_linear.rs");
fn read(file: &str) -> Vec<V> {
    std::fs::read_to_string(file)
        .unwrap()
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|a| {
                    let (x, n) = a.split_once(':').unwrap();
                    (x.parse::<usize>().unwrap(), n.parse::<i64>().unwrap())
                })
                .collect()
        })
        .collect()
}
fn det(mut z: Vec<Vec<i64>>) -> i64 {
    let mut a = 1;
    let n = z.len();
    for j in (0..n).rev() {
        let Some(x) = (0..=j).rev().find(|&i| z[i][j] != 0) else {
            return 0;
        };
        if x != j {
            a = -a;
            z.swap(x, j)
        }
        a = a * z[j][j] % P;
        let h = inv(z[j][j]);
        for i in 0..j {
            let b = (h * z[i][j]) % P;
            for l in 0..j {
                z[i][l] = (z[i][l] - b * z[j][l]) % P
            }
        }
    }
    a.rem_euclid(P)
}
fn audit(v: &[V], w: W, t: u32) {
    let mut p = Frame::default();
    for (i, b) in v.iter().enumerate() {
        for (&x, &n) in b {
            assert!(x <= MASK && x.count_ones() == t && ext(x) == w && n.abs() < P && n != 0)
        }
        for j in [0, 6, 7, 8, 9] {
            assert!(apply(b, |m| tr(m, j, None)).is_empty())
        }
        assert!(p.push(b.clone(), i));
    }
}
fn main() {
    let d = std::env::args().nth(1).unwrap();
    let f = cover();
    let log = std::fs::read_to_string("gd_hjoin.log").unwrap();
    for k in [1, 3] {
        let a = read(&format!("{d}/gd_h3_{k}0.txt"));
        let u = read(&format!("{d}/gdshort{k}.txt"));
        let sy = read(&format!("{d}/gdsy{k}.txt"));
        let w = |v: W| {
            let mut z = v.map(|c| -c);
            z[0] += 2 * k;
            z
        };
        audit(&a, w([3; 5]), 11);
        audit(&u, w(HIGH[1]), 9);
        audit(&sy, w([4; 5]), 10);
        let mut b = Frame::default();
        for (i, v) in sy.iter().enumerate() {
            let y = v
                .iter()
                .filter(|(m, _)| **m >= 1 << 31)
                .map(|(&x, &n)| (x ^ (1 << 31), n))
                .collect();
            b.push(y, i);
        }
        let count = if k == 1 { 3 } else { 12 };
        assert_eq!(b.0.len(), if k == 1 { 0 } else { 2 });
        let mut rows = vec![];
        let mut cols = vec![];
        for l in log
            .lines()
            .filter(|l| l.starts_with(&format!("k{k} ")) && l.contains("pivot"))
        {
            let z: Vec<_> = l.split_whitespace().collect();
            rows.push((z[1] == "G", z[2].parse::<usize>().unwrap()));
            cols.push(z[4].parse::<usize>().unwrap())
        }
        assert_eq!(rows.len(), count);
        let mut mat = vec![];
        let mut planted = vec![];
        for c in cols {
            let h = (c >= a.len()) as usize;
            let mut node = V::new();
            if h == 0 {
                node = a[c].clone()
            } else {
                for (&x, &n) in &u[c - a.len()] {
                    for i in 0..16usize {
                        let j = 31 - i;
                        let pair = (1 << i) | (1 << j);
                        if x & pair == 0 {
                            inc(
                                &mut node,
                                x | pair,
                                n * s(i & 21) * s(x & ((1 << j) - (1 << i))),
                            )
                        }
                    }
                }
            }
            let mut y = vec![0i64; rows.len()];
            let mut r = vec![0i64; rows.len()];
            for (l, &(isg, m)) in rows.iter().enumerate() {
                if isg && h == 0 {
                    y[l] = node.get(&m).copied().unwrap_or(0);
                    r[l] = y[l]
                }
            }
            // Pull just the selected output entries, then apply the raising words forward.
            let mut words = Map::<usize, Vec<(usize, usize, i64)>>::new();
            for (&(i, j), g) in &f.terms {
                if i == j {
                    continue;
                }
                for (&c, &n) in g {
                    if f.words[c].0 != h {
                        continue;
                    }
                    for (l, &(isg, m)) in rows.iter().enumerate() {
                        let bits = (1 << i) | (1 << j);
                        if !isg && m & bits == 0 {
                            let v = m | bits;
                            let sign = -s(v & ((1 << i) - 1)) * s((v ^ (1 << i)) & ((1 << j) - 1));
                            words.entry(c).or_default().push((l, v, n * sign));
                        }
                    }
                }
            }
            let mut memo = Map::from([(vec![], node)]);
            for (ix, entries) in words {
                let path = &f.words[ix].1;
                for t in 1..=path.len() {
                    if !memo.contains_key(&path[..t]) {
                        let z = apply(&memo[&path[..t - 1]], |m| tr(m, path[t - 1], None));
                        memo.insert(path[..t].to_vec(), z);
                    }
                }
                let z = &memo[path];
                for (i, m, n) in entries {
                    y[i] = (y[i] + n * z.get(&m).copied().unwrap_or(0)) % P;
                }
            }
            mat.push(y);
            planted.push(r)
        }
        let v = det(mat);
        assert_eq!(v, if k == 1 { 2147481703 } else { 1019544695 });
        assert_eq!(det(planted), 0);
        println!(
            "k{k} reverse det {v} omitted D singular, d4 rank {}",
            b.0.len()
        );
    }
}

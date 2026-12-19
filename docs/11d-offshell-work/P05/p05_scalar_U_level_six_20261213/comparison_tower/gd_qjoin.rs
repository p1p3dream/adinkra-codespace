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
fn wedge(m: usize, i: usize) -> V {
    if m >> i & 1 == 1 {
        V::new()
    } else {
        V::from([(m | (1 << i), s(m & ((1 << i) - 1)))])
    }
}
fn omega(m: usize) -> V {
    let mut v = V::new();
    for i in 0..16 {
        for (u, c) in wedge(m, 31 - i) {
            ax(&mut v, &wedge(u, i), c * s(i & 21))
        }
    }
    v
}
fn dot(x: &V, v: &V) -> i64 {
    x.iter()
        .fold(0, |r, (i, n)| (r + v.get(i).copied().unwrap_or(0) * n) % P)
}
fn back(f: &Cover, t: usize, h: usize) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        for (&w, &n) in v {
            if f.words[w].0 != h {
                continue;
            }
            for (m, c) in wedge(t, i) {
                ax(a.entry(w).or_default(), &wedge(m, j), c * n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, v) in a {
        let mut x = v;
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000);
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn main() {
    let tmp = std::env::args().nth(1).unwrap();
    let f = cover();
    for j in 0..10 {
        assert!(apply(&omega(0), |x| tr(x, j, None)).is_empty());
    }
    let mut left = Map::<(usize, W), Vec<usize>>::new();
    for i in 0..65536usize {
        left.entry((i.count_ones() as usize, ext(i)))
            .or_default()
            .push(i)
    }
    for k in [2, 4] {
        let b = read(&format!(
            "{tmp}/{}.txt",
            if k == 2 { "gdmin" } else { "gdqs43" }
        ));
        let c = read(&format!("{tmp}/gdqa{k}.txt"));
        assert_eq!((b.len(), c.len()), if k == 2 { (11, 8) } else { (18, 10) });
        let a = c
            .iter()
            .map(|v| apply(&apply(v, omega), omega))
            .collect::<Vec<_>>();
        let mut g = Frame::default();
        for (i, x) in b.iter().enumerate() {
            for (&t, &n) in x {
                if t >> 31 != 0 {
                    inc(&mut g.0.entry(t).or_default().0, i, n)
                }
            }
        }
        let mut matrix = Frame::default();
        let mut minor = 1;
        for (&m, (z, _)) in &g.0 {
            if let Some((&j, &n)) = matrix.project(z.clone()).0.first_key_value() {
                minor = minor * n % P;
                println!("k{k} G {m} pivot {j} {n}");
                assert!(matrix.push(z.clone(), m));
            }
        }
        let mut target = HIGH[0].map(|x| -x);
        target[0] += 2 * k;
        let mut pool = vec![];
        for y in 0..65536usize {
            let l = y.count_ones() as usize;
            if l > 11 {
                continue;
            }
            let w = add(target, ext(y << 16).map(|v| -v));
            if let Some(v) = left.get(&(11 - l, w)) {
                for &x in v {
                    pool.push(x | (y << 16))
                }
            }
        }
        pool.sort_by_key(|&w| w.wrapping_mul(0x92f73daabcd33289));
        let want = if k == 2 { 15 } else { 24 };
        let mut count = 0;
        for m in pool.into_iter().take(64) {
            count += 1;
            let u = back(&f, m, 0);
            let v = back(&f, m, 1);
            let mut row = V::new();
            for (j, x) in b.iter().enumerate() {
                inc(&mut row, j, dot(&u, x))
            }
            for (j, x) in a.iter().enumerate() {
                inc(&mut row, b.len() + j, dot(&v, x))
            }
            if let Some((&j, &n)) = matrix.project(row.clone()).0.first_key_value() {
                minor = minor * n % P;
                println!("k{k} D {m} pivot {j} {n}");
                assert!(matrix.push(row, m));
            }
            if matrix.0.len() == want {
                break;
            }
        }
        println!(
            "k{k} read {count} rank {} need {want} minor {}",
            matrix.0.len(),
            minor.rem_euclid(P)
        );
    }
}

include!("gd_linear.rs");
use std::fs;
fn get(x: &mut &[u8]) -> usize {
    let (a, b) = x.split_at(8);
    *x = b;
    usize::from_le_bytes(a.try_into().unwrap())
}
fn check(h: usize, src: &str, g: &Vector, f: &Cover) -> Vec<V> {
    let buf = fs::read(src).unwrap();
    let mut x = &buf[..];
    assert_eq!(get(&mut x), 66);
    let n = get(&mut x);
    assert_eq!(n, [6, 9][h]);
    let mut raw = Frame::default();
    let mut cols = vec![];
    let mut tamper = false;
    for slot in 0..n {
        let mut a = Map::<usize, V>::new();
        let mut piv = V::new();
        for _ in 0..get(&mut x) {
            let t = get(&mut x);
            let (p, q) = (t % 16, t / 16);
            assert!(p >= 1 && p <= q && q <= 11);
            let w = add(HIGH[h], add(g.weight[p - 1], g.weight[q - 1]));
            let mut v = V::new();
            for _ in 0..get(&mut x) {
                let y = get(&mut x);
                let n = get(&mut x) as i64;
                assert!(y <= MASK && y.count_ones() == 9 && n != 0 && n.abs() < P);
                assert_eq!(add(w, ext(y)), [0; 5]);
                assert!(v.insert(y, n).is_none());
                if y.wrapping_mul(2654435761) % 131 < 3 {
                    piv.insert(y | (t << 32), n);
                }
            }
            assert!(a.insert(t, v).is_none());
        }
        // Test the full symmetric action in the ordered tensor square. Use half on distinct pairs.
        for j in 5..10 {
            let mut r = Map::<usize, V>::new();
            let mut killed = Map::<usize, V>::new();
            for (&t, v) in &a {
                let (i, k) = (t % 16, t / 16);
                let co = if i == k { 1 } else { (P + 1) / 2 };
                let z = apply(v, |m| tr(m, j, None));
                for (u, l) in [(i, k), (k, i)]
                    .into_iter()
                    .take(if i == k { 1 } else { 2 })
                {
                    ax(r.entry(u + 16 * l).or_default(), &z, co);
                    for (&y, &b) in &g.act[j][u - 1] {
                        ax(r.entry(y + 1 + 16 * l).or_default(), v, b * co % P)
                    }
                    for (&y, &b) in &g.act[j][l - 1] {
                        ax(r.entry(u + 16 * (y + 1)).or_default(), v, b * co % P);
                        if !tamper {
                            ax(killed.entry(u + 16 * (y + 1)).or_default(), v, b * co % P)
                        }
                    }
                }
            }
            assert!(r.values().all(|v| v.is_empty()));
            tamper |= killed.values().any(|v| !v.is_empty());
        }
        assert!(raw.push(piv, slot));
        let y = a.get(&170).cloned().unwrap_or_default();
        let mut z = V::new();
        if h == 0 {
            z = apply(&y, |m| diff(m, 31, None));
        } else {
            // At the extreme vector tag no raising can feed in. Reverse both contractions with a minus sign.
            let mut index = Map::new();
            for (&(i, j), v) in &f.terms {
                for (&k, &n) in v {
                    let (sector, p) = &f.words[k];
                    if *sector != 1 {
                        continue;
                    }
                    let b = index.entry(k).or_insert_with(|| {
                        p.iter()
                            .fold(y.clone(), |w, &j| apply(&w, |m| tr(m, j, None)))
                    });
                    for (&m, &r) in b.iter() {
                        let bits = (1 << i) | (1 << j);
                        if i == j || m & bits != bits {
                            continue;
                        }
                        let u = m ^ (1 << i);
                        let sign = s(m & ((1 << i) - 1)) * s(u & ((1 << j) - 1));
                        inc(&mut z, m ^ bits, -sign * n * r);
                    }
                }
            }
        }
        cols.push(z)
    }
    assert!(x.is_empty() && tamper);
    println!("h{h} ordered-square checks {n} dropped-leg detected {tamper}");
    cols
}
fn main() {
    let g = vector();
    let f = cover();
    for h in 0..2 {
        let v = check(h, &std::env::args().nth(h + 1).unwrap(), &g, &f);
        let mut rows = Map::new();
        for (i, c) in v.iter().enumerate() {
            for (&x, &n) in c {
                inc(rows.entry(x).or_default(), i, n)
            }
        }
        let mut b = Frame::default();
        let mut det = 1;
        for (&x, r) in rows.iter().rev() {
            let mut y = b.project(r.clone()).0;
            if let Some((i, n)) = y.pop_first() {
                det = det * n % P;
                println!("pivot theta={x} slot={i} value={n}");
                assert!(b.push(r.clone(), x));
            }
        }
        assert_eq!(b.0.len(), 3);
        println!(
            "block {h} rank 3 ordered pivot product {}",
            det.rem_euclid(P)
        );
    }
}

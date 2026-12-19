#![allow(dead_code)]
include!("algebra.inc");
include!("split.inc");
fn ys(gs: &[G], v: usize) -> Form {
    let mut out = Form::new();
    for m in (0u32..512).filter(|m| [2, 3].contains(&m.count_ones())) {
        let a = prod(gs, m);
        let tag = m.count_ones() == 2;
        for j in 0..16 {
            let i = im(a, j);
            if i >= j {
                continue;
            }
            let b = ((1 << i) | (1 << j)) * 32 + im(a, v) as u32;
            let z = sg(a, j) * sg(a, v);
            *out.entry(b).or_default() += if tag { 24 * z } else { -24 * z };
            if tag {
                *out.entry(b + 16).or_default() += z;
            }
        }
    }
    out.retain(|_, v| *v != 0);
    out
}
fn zs(gs: &[G], w: u32) -> Form {
    let mut out = Form::new();
    for (p, n) in j2(gs, prod(gs, w), false, 2) {
        out.insert(p / 16 * 32 + p % 16, -24 * n);
    }
    for (p, n) in restricted(gs, w, 2) {
        out.insert(p / 16 * 32 + 16 + p % 16, n);
    }
    out
}
fn wed(m: u32, y: &Form) -> Form {
    let mut z = Form::new();
    for (&a, &v) in y {
        let mut b = a / 32;
        if m & b != 0 {
            continue;
        }
        let mut t = v;
        for j in (0..16).rev() {
            if m >> j & 1 != 0 {
                t *= sign(b, j);
                b |= 1 << j;
            }
        }
        z.insert(32 * b + a % 32, t);
    }
    z
}
fn weight(h: &[G], b: u32, k: usize) -> u32 {
    let mut t = 0;
    for (n, &u) in h.iter().enumerate() {
        if spin(u, b).1 * sg(u, k) < 0 {
            t |= 1 << n;
        }
    }
    t
}
fn main() {
    let gs = gamma();
    let h = group(&gs);
    let stab: Vec<_> = h.iter().copied().filter(|&u| im(u, 0) == 0).collect();
    let t = weight(&stab, 0, 0);
    let trace: Form = (0..16).map(|i| ((1 << i) * 32 + 16 + i, 1)).collect();
    let mut rows = vec![];
    for m in (0u32..65536).filter(|m| m.count_ones() == 3 && weight(&stab, *m, 0) == 0) {
        // Diagonal lifts have a possible global minus: triple itself
        // must have the same character as the zeroth spinor.
        rows.push(wed(m, &trace));
    }
    println!("trace wedges {}", rows.len());
    let y: Vec<_> = (0..16).map(|v| ys(&gs, v)).collect();
    for m in (0u32..65536).filter(|m| m.count_ones() == 2) {
        for v in 0..16 {
            if weight(&stab, m, v) == t {
                rows.push(wed(m, &y[v]));
            }
        }
    }
    println!("including Y {}", rows.len());
    for m in (0u32..512).filter(|m| m.count_ones() == 4) {
        let z = zs(&gs, m);
        let &b = z.keys().next().unwrap();
        let k = weight(&stab, b / 32, (b % 16) as usize);
        assert!(z
            .keys()
            .all(|&b| weight(&stab, b / 32, (b % 16) as usize) == k));
        for j in 0..16 {
            if k ^ weight(&stab, 0, j) == t {
                rows.push(wed(1 << j, &z));
            }
        }
    }
    let ids: std::collections::BTreeSet<_> = rows.iter().flat_map(|x| x.keys().copied()).collect();
    let table: Fmap<_, _> = ids.into_iter().enumerate().map(|(j, x)| (x, j)).collect();
    let mut r = vec![];
    for x in rows {
        let mut v = vec![0; table.len()];
        for (k, y) in x {
            assert_eq!(weight(&stab, k / 32, (k % 16) as usize), t);
            v[table[&k]] = y;
        }
        r.push(v);
    }
    println!(
        "all inputs {}, fourth columns {}, rank {} mod 65521",
        r.len(),
        table.len(),
        reduce(&mut r, 65521)
    );
}

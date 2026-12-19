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

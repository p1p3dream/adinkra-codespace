include!("nucleus.inc");
fn im(a: G, x: usize) -> usize {
    a[x].unsigned_abs() as usize - 1
}
fn sg(a: G, x: usize) -> i64 {
    i64::from(a[x].signum())
}
fn spin(a: G, b: u32) -> (u32, i64) {
    let mut m = 0;
    let mut s = 1;
    for i in (0..16).rev() {
        if b >> i & 1 != 0 {
            let j = im(a, i);
            s *= sg(a, i) * sign(m, j);
            m |= 1 << j;
        }
    }
    (m, s)
}
fn group(gs: &[G]) -> Vec<G> {
    let mut h = vec![];
    for m in 0u32..512 {
        if m.count_ones() % 2 == 1 {
            continue;
        }
        let mut g = eye();
        for i in 0..9 {
            if m >> i & 1 != 0 {
                g = mul(g, gs[i]);
            }
        }
        h.push(g);
    }
    assert_eq!(h.len(), 256);
    h
}
fn chr(g: G, r: usize) -> i64 {
    let mut c = 1;
    for i in 0..r {
        if mul(gamma_for(i), g) != mul(g, gamma_for(i)) {
            c = -c;
        }
    }
    c
}
fn gamma_for(i: usize) -> G {
    gamma()[i]
}
fn col(om: &Form, psi: &[Form], gs: &[G], b: usize, m: u32, k: usize) -> Form {
    let mut out = Form::new();
    let mut t = |f: &Form, l: usize, s: i64| {
        for (&a, &z) in f {
            if a & m == m {
                let mut u = a;
                let mut y = s * z;
                for i in (0..16).rev() {
                    if m >> i & 1 != 0 {
                        y *= sign(u, i);
                        u ^= 1 << i;
                    }
                }
                *out.entry(u * 16 + l as u32).or_default() += y;
            }
        }
    };
    t(om, k, if b == 0 { 1 } else { -24 });
    if b != 0 {
        for i in 0..9 {
            t(&psi[i], im(gs[i], k), sg(gs[i], k));
        }
    }
    out
}
fn reduce(m: &mut [Vec<i64>], p: i64) -> usize {
    let mut r = 0;
    for j in 0..m[0].len() {
        if let Some(i) = (r..m.len()).find(|&i| m[i][j] % p != 0) {
            m.swap(i, r);
            for k in r + 1..m.len() {
                let t = m[k][j];
                if t == 0 {
                    continue;
                }
                for z in j..m[0].len() {
                    m[k][z] = (m[k][z] * m[r][j] - m[r][z] * t) % p;
                }
            }
            r += 1;
        }
    }
    r
}
// Lowest five Clifford grades; mask identifies the gamma product.
fn prod(gs: &[G], m: u32) -> G {
    let mut y = eye();
    for i in 0..9 {
        if m >> i & 1 != 0 {
            y = mul(y, gs[i]);
        }
    }
    y
}
fn j2(gs: &[G], a: G, left: bool, grade: u32) -> Form {
    let mut m = Form::new();
    for b in (0u32..512).filter(|q| q.count_ones() == grade) {
        let u = prod(gs, b);
        let v = if left { mul(a, u) } else { mul(u, a) };
        for j in 0..16 {
            let i = im(u, j);
            if i >= j {
                continue;
            }
            for k in 0..16 {
                if i == k || j == k {
                    continue;
                }
                let r = (1 << i) | (1 << j);
                let h = (r | (1 << k)) * 16 + im(v, k) as u32;
                *m.entry(h).or_default() += sg(u, j) * sg(v, k) * sign(r, k);
            }
        }
    }
    m.retain(|_, x| *x != 0);
    m
}
fn contract(
    x: &Form,
    b: usize,
    cache: &mut Fmap<(usize, u32), Form>,
    g: &[G],
    om: &Form,
    psi: &[Form],
) -> Form {
    let mut y = Form::new();
    for (&idx, &v) in x {
        let t = cache
            .entry((b, idx))
            .or_insert_with(|| col(om, psi, g, b, idx / 16, (idx % 16) as usize));
        for (&q, &s) in t.iter() {
            *y.entry(q).or_default() += s * v;
        }
    }
    y.retain(|_, z| *z != 0);
    y
}

#![allow(dead_code)]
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
fn main() {
    let (g, om, psi) = seed();
    let h = group(&g);
    let stab: Vec<_> = h.iter().copied().filter(|&u| im(u, 0) == 0).collect();
    assert_eq!(stab.len(), 16);
    assert!(stab.iter().all(|u| (0..16).all(|i| im(*u, i) == i)));
    let mut totals = (0, 0);
    for (r, copies) in [1, 9, 36, 84, 126].into_iter().enumerate() {
        let signs: Vec<_> = stab.iter().map(|&u| chr(u, r)).collect();
        let reps = |k| {
            (0u32..65536)
                .filter(|m| {
                    m.count_ones() == k
                        && stab
                            .iter()
                            .zip(&signs)
                            .all(|(&u, &t)| spin(u, *m).1 * sg(u, 0) == t)
                })
                .collect::<Vec<_>>()
        };
        let inp = reps(3);
        let out = reps(5);
        let mov: Vec<_> = (0..16)
            .map(|i| {
                let &u = h.iter().find(|&&a| im(a, 0) == i).unwrap();
                (u, sg(u, 0) * chr(u, r))
            })
            .collect();
        let mut mat = vec![];
        for b in 0..2 {
            for &m in &inp {
                let mut row = vec![0; out.len()];
                for &(u, z) in &mov {
                    let (mm, s) = spin(u, m);
                    let a = col(&om, &psi, &g, b, mm, im(u, 0));
                    for (&v, &x) in &a {
                        if v & 15 == 0 {
                            let i = out.binary_search(&(v >> 4)).unwrap();
                            row[i] += z * s * x;
                        }
                    }
                }
                mat.push(row);
            }
        }
        let n = mat.len();
        let rank = reduce(&mut mat, 65521);
        let forced = usize::from(r > 0) + usize::from(r == 2 || r == 3);
        println!("grade {r} x {copies}: {n} -> {}, rank >= {rank}, nullity <= {}, inherited {forced}, unknown {}",out.len(),n-rank,n-rank-forced);
        totals.0 += n * copies;
        totals.1 += rank * copies;
    }
    println!(
        "columns {} rank >= {} nullity <= {}",
        totals.0,
        totals.1,
        totals.0 - totals.1
    );
    assert_eq!(totals.0, 17920);
}

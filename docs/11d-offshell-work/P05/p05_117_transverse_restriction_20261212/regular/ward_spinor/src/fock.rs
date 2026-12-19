const C: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
fn orientation(m: u16) -> (usize, i64) {
    let mut old = vec![];
    let mut pair = 0;
    for (k, i) in C.into_iter().enumerate() {
        for (j, a) in [i, 15 - i].into_iter().enumerate() {
            if m & (1 << a) != 0 {
                pair |= 1 << (2 * k + j);
                old.push(a);
            }
        }
    }
    let n = old
        .iter()
        .enumerate()
        .map(|(i, a)| old[i + 1..].iter().filter(|b| a > *b).count())
        .sum::<usize>();
    (pair, sign(n as u32))
}
fn twist(f: usize) -> i64 {
    let mut n = 0;
    let mut y = 0;
    for k in 0..8 {
        if (f >> (2 * k)) & 1 != 0 {
            n += y;
        }
        y += (f >> (2 * k + 1)) & 1;
    }
    sign(n as u32)
}
fn fock(v: &M<u16, i64>, p: i64) -> Vec<i64> {
    let mut a = vec![0; 65536];
    for (&m, &v) in v {
        let (j, s) = orientation(m);
        a[j] = (s * v).rem_euclid(p);
    }
    let inv = (p + 1) / 2;
    for (k, i) in C.into_iter().enumerate() {
        let h = H[i];
        let x = 1 << (2 * k);
        let y = x * 2;
        for j in 0..65536 {
            if j & (x | y) != 0 {
                continue;
            }
            let a0 = a[j];
            let a3 = a[j | x | y];
            a[j] = (inv * (a0 - h * a3)).rem_euclid(p);
            a[j | x] = (inv * a[j | x]).rem_euclid(p);
            a[j | x | y] = (inv * (h * a0 + a3)).rem_euclid(p);
        }
    }
    for (j, v) in a.iter_mut().enumerate() {
        *v = (*v * twist(j)).rem_euclid(p);
    }
    a
}
fn fidx(x: usize, y: usize) -> usize {
    let mut j = 0;
    for k in 0..8 {
        j |= (((x >> k) & 1) + 2 * ((y >> k) & 1)) << (2 * k);
    }
    j
}
fn inverse_row(m: u16) -> Vec<(usize, usize, i64)> {
    let (j, s) = orientation(m);
    let mut a = vec![(0, 0, s)];
    for (k, i) in C.into_iter().enumerate() {
        let h = H[i];
        let terms: &[(usize, usize, i64)] = match (j >> (2 * k)) & 3 {
            0 => &[(0, 0, 1), (1, 1, h)],
            1 => &[(1, 0, 2)],
            2 => &[(0, 1, 1)],
            3 => &[(0, 0, -h), (1, 1, 1)],
            _ => unreachable!(),
        };
        a = a
            .iter()
            .flat_map(|&(x, y, c)| {
                terms
                    .iter()
                    .map(move |&(u, v, b)| (x | (u << k), y | (v << k), c * b))
            })
            .collect();
    }
    for (x, y, c) in &mut a {
        *c *= twist(fidx(*x, *y));
    }
    a
}

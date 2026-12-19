fn s(x: usize) -> i64 {
    1 - 2 * (x.count_ones() % 2) as i64
}
fn g(i: usize, v: usize) -> Option<(usize, i64)> {
    let j = i.min(15 - i);
    let b = 1 << j;
    if (v & b != 0) != (i < 8) {
        return None;
    }
    Some((v ^ b, s(v & (b - 1)) * if i < 8 { 2 * s(j & 5) } else { 1 }))
}
fn word(w: &[usize], mut x: usize) -> Option<(usize, i64)> {
    let mut n = 1;
    for &i in w.iter().rev() {
        let (y, c) = g(i, x)?;
        x = y;
        n *= c;
    }
    Some((x, n))
}
fn alt(q: &mut [usize], d: usize, sg: i64, v: usize, out: &mut [i64; 256]) {
    if d == q.len() {
        if let Some((k, c)) = word(q, v) {
            out[k] += sg * c;
        }
        return;
    }
    for i in d..q.len() {
        q.swap(i, d);
        alt(q, d + 1, if i == d { sg } else { -sg }, v, out);
        q.swap(i, d);
    }
}
fn sand(w: &[usize], v: usize) -> [i64; 256] {
    let mut r = [0; 256];
    if w.is_empty() {
        r[v] = 1;
        return r;
    }
    for (k, c) in sand(&w[1..], v).into_iter().enumerate() {
        if c != 0 {
            if let Some((j, z)) = g(w[0], k) {
                r[j] += c * z;
            }
        }
    }
    if let Some((j, c)) = g(w[0], v) {
        for (k, z) in sand(&w[1..], j).into_iter().enumerate() {
            r[k] += c * z * s(if (w.len() - 1) % 2 == 0 { 0 } else { 1 });
        }
    }
    r
}
fn main() {
    let mut tests = 0;
    let mut contraction_cases = 0;
    for q in [
        vec![0, 1, 2, 3],
        vec![0, 2, 13, 15],
        vec![1, 5, 10, 14],
        vec![0, 1, 2, 3, 4, 5],
        vec![0, 1, 2, 13, 14, 15],
        vec![1, 3, 5, 10, 12, 14],
    ] {
        let scale = 1 << q.len();
        let fact = (1..=q.len() as i64).product::<i64>();
        for v in 0..256 {
            let mut a = [0; 256];
            alt(&mut q.clone(), 0, 1, v, &mut a);
            let b = sand(&q, v);
            for j in 0..256 {
                assert_eq!(a[j] * scale, b[j] * fact);
            }
            let mut ordered = [0; 256];
            if let Some((k, c)) = word(&q, v) {
                ordered[k] = c * fact;
            }
            contraction_cases += usize::from(ordered != a);
            tests += 1;
        }
    }
    assert!(contraction_cases > 0);
    println!("PASS {tests} exact width-four/six exterior Clifford controls; {contraction_cases} differ from unchecked ordered multiplication");
}

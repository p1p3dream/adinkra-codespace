include!("four.inc");
fn one(m: u32, q: &Form) -> Form {
    let mut a = Form::new();
    for i in 0..16 {
        if m >> i & 1 == 0 {
            continue;
        }
        for (&id, &x) in q {
            let r = id >> 5;
            if r >> i & 1 == 0 || m & r != (1 << i) {
                continue;
            }
            let z = (m >> (i + 1)).count_ones();
            let mut t = sign(r, i) * (-1i64).pow(z);
            let mut w = r ^ (1 << i);
            for j in (0..16).rev() {
                if i != j && m >> j & 1 != 0 {
                    t *= sign(w, j);
                    w |= 1 << j;
                }
            }
            *a.entry(32 * w + (id & 31)).or_default() += x * t;
        }
    }
    a
}
fn main() {
    let g = gamma();
    let y: Vec<_> = (0..16).map(|i| ys(&g, i)).collect();
    let mut a = vec![Form::new(); 3];
    let mut b = vec![Form::new(); 9];
    let trace: Form = (0..16).map(|i| ((1 << i) * 32 + 16 + i, 1)).collect();
    b[7] = wed(1, &trace);
    b[8] = y[0].clone();
    for m in 0u32..512 {
        let r = m.count_ones();
        if !(2..=4).contains(&r) {
            continue;
        }
        let u = prod(&g, m);
        let v = im(u, 0);
        let h = sg(u, 0);
        if r == 4 {
            let z = zs(&g, m);
            plus(&mut a[2], &wed(1 << v, &z), h);
            plus(&mut b[2], &one(1 << v, &z), h);
            for i in 0..16 {
                if i == v {
                    continue;
                }
                for k in 0..2 {
                    let p = ((1 << v) | (1 << i)) * 32 + 16 * k + im(u, i) as u32;
                    *b[5 + k as usize].entry(p).or_default() -= h * sg(u, i) * sign(1 << i, v);
                }
            }
        } else {
            let l = r as usize - 2;
            for j in 0..16 {
                let i = im(u, j);
                if i >= j {
                    continue;
                }
                let q = (1 << i) | (1 << j);
                let t = h * sg(u, j);
                plus(&mut a[l], &wed(q, &y[v]), t);
                plus(&mut b[l], &one(q, &y[v]), t);
                *b[l].entry(q * 32 + v as u32).or_default() -= 1152 * t;
                *b[3 + l].entry(q * 32 + 16 + v as u32).or_default() -= t;
            }
        }
    }
    for t in &a {
        println!(
            "symbol {:?}",
            a.iter().map(|x| inner(t, x)).collect::<Vec<_>>()
        );
    }
    for t in &b {
        println!(
            "term {:?}",
            b.iter().map(|x| inner(t, x)).collect::<Vec<_>>()
        );
    }
}

use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 1000000007;
fn inv(x: i64) -> i64 {
    let mut t = x;
    let mut y = 1;
    let mut n = P - 2;
    while n != 0 {
        if n % 2 != 0 {
            y = y * t % P;
        }
        n /= 2;
        t = t * t % P;
    }
    y
}
fn sg(m: u32) -> i64 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn sgn(m: u32, i: u32) -> i64 {
    sg(m % (1 << i))
}
fn op(i: u32, h: u32) -> (u32, i64) {
    if h == 8 {
        return (i, sg(i));
    }
    let j = h % 4;
    if (i >> j & 1 == 1) != (h >= 4) {
        return (i, 0);
    }
    (i ^ 1 << j, sgn(i, j))
}
fn wt(x: u32) -> W {
    std::array::from_fn(|i| if x >> i & 1 == 1 { 1 } else { -1 })
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn axis(i: u32) -> W {
    std::array::from_fn(|j| {
        if j as u32 == i {
            2
        } else if j as u32 + 4 == i {
            -2
        } else {
            0
        }
    })
}
fn weight(m: u32, f: fn(u32) -> W) -> W {
    let mut x = m;
    let mut w = [0; 4];
    while x != 0 {
        let j = x.trailing_zeros();
        x &= x - 1;
        w = plus(w, f(j))
    }
    w
}
fn dom(w: W) -> bool {
    w[3] >= 0 && w.windows(2).all(|z| z[0] >= z[1])
}
type Row = M<(u32, u32), i64>;

fn fact(t: u32) -> i64 {
    (1..=t as i64).product()
}
fn direct(s: u32, f: u32, r: u32, target: u32) -> Row {
    let j = f.count_ones();
    let mut y = Row::from([((s, f), 1)]);
    for side in [0, 1] {
        for _ in r..if side == 0 { j } else { target } {
            let mut z = Row::new();
            for (&(b, g), &v) in &y {
                for i in 0..=8 {
                    if (g >> i & 1) == side {
                        continue;
                    }
                    let (a, c) = op(b, if side == 0 || i == 8 { i } else { i ^ 4 });
                    if c != 0 {
                        *z.entry((a, g ^ (1 << i))).or_default() +=
                            v * c * sgn(g, i) * if side == 1 && i != 8 { 2 } else { 1 };
                    }
                }
            }
            z.retain(|_, v| *v != 0);
            y = z;
        }
    }
    let d = fact(j - r) * fact(target - r);
    for val in y.values_mut() {
        *val *= 576 / d;
    }
    y
}
fn block(s: u32, f: u32, r: u32, i: u32) -> Row {
    let j = f.count_ones();
    let h = i.min(j);
    let mut x = direct(s, f, h, i);
    for a in (r + 1..=h).rev() {
        x = residual(&x, &[((i - a) * (10 - i - a)) as i64]);
        let d = ((i - a + 1) * (j - a + 1)) as i64;
        for val in x.values_mut() {
            assert_eq!(*val % d, 0);
            *val /= d;
        }
    }
    assert_eq!(x, direct(s, f, r, i));
    x
}
fn main() {
    for k in [11] {
        println!("length {k}");
        let forms: Vec<_> = (0u32..512).filter(|m| m.count_ones() <= 3).collect();
        let mut n = 0;
        for v in [[3, 3, 3, 3]] {
            let mut b = vec![];
            for m in 0u32..65536 {
                if m.count_ones() != k {
                    continue;
                }
                let w = weight(m, wt);
                for &f in &forms {
                    if plus(w, weight(f, axis)) == v {
                        b.push((m, f));
                    }
                }
            }

            let off = 0;
            n += b.len();
            let mut rows = M::<(u32, u32, u32), M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for j in 0..4 {
                    for a in 0..16 {
                        if m >> a & 1 == 0 {
                            continue;
                        }
                        let (c, d) = op(a, if j == 3 { 8 } else { j + 5 });
                        let (z, e) = op(c, j);
                        if d * e == 0 || m >> z & 1 == 1 {
                            continue;
                        }
                        let h = m ^ (1 << a);
                        *rows
                            .entry((j, h | (1 << z), f))
                            .or_default()
                            .entry(i + off)
                            .or_default() += sgn(m, a) * sgn(h, z) * d * e;
                    }
                    for (a, z, d) in if j == 3 {
                        [(8, 3, 2), (7, 8, -1)]
                    } else {
                        [(j + 1, j, 1), (j + 4, j + 5, -1)]
                    } {
                        if f >> a & 1 == 0 || f >> z & 1 == 1 {
                            continue;
                        }
                        let h = f ^ (1 << a);
                        *rows
                            .entry((j, m, h | (1 << z)))
                            .or_default()
                            .entry(i + off)
                            .or_default() += sgn(f, a) * sgn(h, z) * d;
                    }
                }
            }

            let orig = rows.clone();
            let mut queues = vec![Vec::new(); b.len()];
            let mut visits = 0usize;
            for mut row in rows.into_values() {
                row.retain(|_, x| *x != 0);
                if let Some((&i, _)) = row.first_key_value() {
                    queues[i].push(row);
                }
            }
            let mut piv = M::new();
            for i in 0..b.len() {
                let mut r = std::mem::take(&mut queues[i]);
                if r.is_empty() {
                    continue;
                }
                let pos = (0..r.len()).min_by_key(|&j| r[j].len()).unwrap();
                let mut y = r.swap_remove(pos);
                assert!(y[&i] % P != 0);
                let a = inv(y[&i]);
                for t in y.values_mut() {
                    *t = *t * a % P;
                }
                for mut z in r {
                    let c = z[&i];
                    visits += y.len();
                    assert!(visits < 200000000);
                    for (&j, &x) in &y {
                        let v = z.entry(j).or_default();
                        *v = (*v - c * x) % P;
                        if *v == 0 {
                            z.remove(&j);
                        }
                    }
                    if let Some((&j, _)) = z.first_key_value() {
                        assert!(j > i);
                        queues[j].push(z);
                    }
                }
                piv.insert(i, y);
            }
            let mut basis = vec![];
            for j in 0..b.len() {
                if piv.contains_key(&j) {
                    continue;
                }
                let mut z = vec![0; b.len()];
                z[j] = 1;
                for (&i, y) in piv.iter().rev() {
                    z[i] = -y.iter().map(|(&p, &t)| t * z[p] % P).sum::<i64>() % P
                }
                let den = (1..=20000i64)
                    .find(|&d| {
                        z.iter().all(|x| {
                            let n = (x * d).rem_euclid(P);
                            n.min(P - n) <= 100000
                        })
                    })
                    .expect("scale");
                for x in &mut z {
                    *x = (*x * den + P / 2).rem_euclid(P) - P / 2
                }
                assert_eq!(z[j], den);
                for row in orig.values() {
                    assert_eq!(0, row.iter().map(|(&i, &c)| z[i] * c).sum::<i64>());
                }
                basis.push(z);
            }
            println!(
                "v {v:?} cols {} free {} visits {visits}",
                b.len(),
                basis.len()
            );

            let spec: Vec<_> = basis
                .iter()
                .map(|y| {
                    let j = b[y.iter().position(|&x| x != 0).unwrap()].1.count_ones();
                    assert!(b
                        .iter()
                        .zip(y)
                        .all(|(k, c)| *c == 0 || k.1.count_ones() == j));
                    j
                })
                .collect();
            let mut wedge = M::<u32, M<(u32, u32), Vec<(usize, i64)>>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for r in (1..16).step_by(2) {
                    if m >> r & 1 != 0 {
                        continue;
                    }
                    let (s, d) = op(15 - r, 0);
                    let sign = d * sg(r & 10) * sgn(m, r);
                    for (t, z) in basis.iter().enumerate() {
                        if z[i] != 0 {
                            wedge
                                .entry(m | (1 << r))
                                .or_default()
                                .entry((s, f))
                                .or_default()
                                .push((t, z[i] * sign));
                        }
                    }
                }
            }
            if basis.is_empty() {
                continue;
            }
            let mut systems = vec![];
            for target in 0..=3u32 {
                let mut vars = vec![];
                let mut idx = M::new();
                for (t, &j) in spec.iter().enumerate() {
                    for r in 0..=target.min(j) {
                        idx.insert((t, r), vars.len());
                        vars.push((t, r));
                    }
                }
                let len = vars.len();
                let mut piv = M::<usize, Vec<i64>>::new();
                let mut exact = vec![];
                let mut put = |mut row: Vec<i64>| {
                    let keep = row.clone();
                    for x in &mut row {
                        *x %= P
                    }
                    for j in 0..row.len() {
                        let c = row[j];
                        if c == 0 {
                            continue;
                        }
                        if let Some(y) = piv.get(&j) {
                            for i in j..len {
                                row[i] = (row[i] - c * y[i]) % P;
                            }
                        } else {
                            let d = inv(c);
                            for x in &mut row {
                                *x = *x * d % P;
                            }
                            piv.insert(j, row);
                            exact.push(keep);
                            break;
                        }
                    }
                };
                let mut diag = vec![];
                for (k, &(_, r)) in vars.iter().enumerate() {
                    if r == 3 {
                        let mut z = vec![0; len];
                        z[k] = 1;
                        put(z);
                    }
                }
                for (t, &j) in spec.iter().enumerate() {
                    for d in 0..=target.min(j) {
                        if (target + j - 2 * d) % 4 >= 2 {
                            continue;
                        }
                        let mut row = vec![0; len];
                        for r in 0..=d {
                            row[idx[&(t, r)]] = fact(d) / fact(r) / fact(d - r);
                        }
                        if j == target && d == j {
                            diag.push((t, row))
                        } else {
                            put(row)
                        }
                    }
                }
                let mut cache = M::new();
                let mut count = 0usize;
                for group in wedge.values() {
                    let mut out = M::<(u32, u32), Vec<i64>>::new();
                    for (&(s, f), vals) in group {
                        for r in 0..=target.min(f.count_ones()) {
                            let image = cache
                                .entry((s, f, r))
                                .or_insert_with(|| block(s, f, r, target));
                            for (&ix, &coeff) in image.iter() {
                                let row = out.entry(ix).or_insert_with(|| vec![0; len]);
                                for &(t, x) in vals {
                                    row[idx[&(t, r)]] += x * coeff;
                                }
                            }
                        }
                    }
                    for row in out.into_values() {
                        count += 1;
                        put(row);
                    }
                }
                drop(put);

                println!("target {target} rows {count} vars {len} rank {}", piv.len());
                let mut matrix = M::new();
                for r in exact {
                    put_exact(&mut matrix, r.into_iter().map(Big::from).collect());
                }
                assert_eq!(matrix.len(), piv.len());
                systems.push((target, vars, idx, diag, matrix));
            }
            let p = basis.len();
            // Seed four spaces: F for the forward transpose; O and the nine
            // rotated F channels are simultaneous constraints on dual kernels.
            let mut probes = vec![];
            if true {
                for ch in 0..=4 {
                    let mut occ = M::new();
                    for (i, &(m, f)) in b.iter().enumerate() {
                        if f.count_ones() < ch {
                            continue;
                        }
                        for r in 0..16 {
                            if m >> r & 1 == 0 {
                                continue;
                            }
                            for (t, u) in basis.iter().enumerate() {
                                if u[i] != 0 {
                                    occ.entry(m ^ (1 << r))
                                        .or_insert_with(M::new)
                                        .entry((r, f))
                                        .or_insert_with(Vec::new)
                                        .push((t, u[i] * sgn(m, r)));
                                }
                            }
                        }
                    }
                    let mut raw = M::new();
                    let mut dual = M::new();
                    let mut forward = M::new();
                    let mut cache = M::new();
                    for slot in 0..=10 {
                        let data = if slot == 0 { &occ } else { &wedge };
                        for group in data.values() {
                            let mut output = M::new();
                            for (&(s, f), terms) in group {
                                if f.count_ones() < ch {
                                    continue;
                                }
                                let (a, d) = if slot < 2 { (s, 1) } else { op(s, slot - 2) };
                                if d == 0 {
                                    continue;
                                }
                                for (&ix, &c) in cache
                                    .entry((a, f))
                                    .or_insert_with(|| project(a, f, ch))
                                    .iter()
                                {
                                    let row = output.entry(ix).or_insert_with(|| vec![0i64; p]);
                                    for &(t, x) in terms {
                                        row[t] = (row[t] + d * x * (c % P)) % P;
                                    }
                                }
                            }
                            for row in output.into_values() {
                                if slot == 0 {
                                    compress(&mut raw, row.clone());
                                }
                                if slot == 1 {
                                    compress(&mut forward, row)
                                } else {
                                    compress(&mut dual, row)
                                }
                            }
                        }
                    }
                    probes.push((ch, raw, dual, forward));
                }
            }

            for &supp in &[13i32, 15, 14] {
                let mut loss = Mat::new();
                for (j, &s) in spec.iter().enumerate() {
                    if supp >> s & 1 == 0 {
                        let mut row = vec![Big::zero(); p];
                        row[j] = Big::one();
                        put_exact(&mut loss, row)
                    }
                }
                for step in 0..=p {
                    let mut next = loss.clone();
                    let mut dims = [0; 5];
                    for (target, vars, idx, diag, rows) in &systems {
                        if supp >> target & 1 == 0 {
                            continue;
                        }
                        let mut sys = rows.clone();
                        let len = vars.len();
                        for (&i, row) in &loss {
                            for r in 0..=spec[i].min(*target) {
                                let mut y = vec![Big::zero(); len];
                                for (j, c) in row.iter().enumerate() {
                                    if !c.is_zero() {
                                        y[idx[&(j, r)]] = c.clone();
                                    }
                                }
                                put_exact(&mut sys, y);
                            }
                        }
                        let mut images = Mat::new();
                        if step == 1 && supp == 13 {
                            println!("basis {spec:?} {vars:?}");
                            for q in null(&sys, len) {
                                println!("return {target} vector {q:?}");
                            }
                        }
                        if supp == 13 && step == 1 && *target == 2 {
                            let solutions = null(&sys, len);
                            assert_eq!(solutions.len(), 1);
                            let u = &solutions[0];
                            let mut nonzero = false;
                            for j in 0..p {
                                let sp = spec[j];
                                let z = (0..=sp.min(2))
                                    .map(|r| u[idx[&(j, r)]].clone())
                                    .collect::<Vec<_>>();
                                println!("target2 basis {j} degree {sp} {z:?}");
                                if sp == 2 {
                                    assert!(z[0].is_zero());
                                    assert_eq!(z[2], &z[1] * 2);
                                    nonzero |= !z[1].is_zero();
                                }
                            }
                            assert!(nonzero);
                            println!("slot equations {} columns {} pivots {}, G3 to G2 see coefficients, G2 diagonal EC+2",len,sys.len(),len-sys.len());
                        }
                        for v in null(&sys, len) {
                            let mut row = vec![Big::zero(); p];
                            for (t, u) in diag {
                                row[*t] = u.iter().zip(&v).map(|(&x, y)| x * y).sum();
                            }
                            put_exact(&mut images, row);
                        }
                        dims[*target as usize] = images.len();
                        for z in null(&images, p) {
                            if spec[z.iter().position(|x| !x.is_zero()).unwrap()] == *target {
                                put_exact(&mut next, z);
                            }
                        }
                    }
                    assert_eq!(p - next.len(), dims.iter().sum());
                    println!("iteration {step} ranks {dims:?}");
                    if next.len() == loss.len() || next.len() == p {
                        println!("support {supp} step {step} dims {dims:?}");
                        let hv = null(&next, p);
                        let mut base = M::new();
                        let mut hc = vec![];
                        for y in hv {
                            let row = y.iter().map(reduce).collect::<Vec<_>>();
                            let t = spec[y.iter().position(|x| !x.is_zero()).unwrap()];
                            assert!(y
                                .iter()
                                .enumerate()
                                .all(|(j, c)| c.is_zero() || t == spec[j]));
                            compress(&mut base, row.clone());
                            hc.push((t, row));
                        }
                        assert_eq!(base.len(), hc.len());
                        for (ch, raw, dual, forward) in &probes {
                            let cols = hc.iter().filter(|(t, _)| t >= ch).collect::<Vec<_>>();
                            let mut result = vec![];
                            for group in [raw, dual, forward] {
                                let mut piv = M::new();
                                for row in group.values() {
                                    compress(
                                        &mut piv,
                                        cols.iter()
                                            .map(|(_, x)| {
                                                row.iter()
                                                    .zip(x)
                                                    .map(|(x, y)| x * y % P)
                                                    .sum::<i64>()
                                                    % P
                                            })
                                            .collect(),
                                    );
                                }
                                let residual = cols.len() - piv.len();
                                let before = piv.len();
                                let mut counts = vec![];
                                for s in 0..5 {
                                    let mut r = piv.clone();
                                    for (i, (t, _)) in cols.iter().enumerate() {
                                        if *t == s {
                                            let mut y = vec![0; cols.len()];
                                            y[i] = 1;
                                            compress(&mut r, y);
                                        }
                                    }
                                    counts.push(r.len() - before);
                                }
                                if *ch <= 2 && result.len() == 1 {
                                    println!("combined slot {} support {supp} rank {before}/{} projections {counts:?}",ch,cols.len());
                                    if *ch == 0 && supp == 15 {
                                        assert_eq!(residual, 1);
                                        assert_eq!(counts[1], 1);
                                        assert_eq!(counts[0], 1);
                                    } else {
                                        assert_eq!(residual, 0);
                                    }
                                }
                                result.push((residual, counts));
                            }
                            println!("slot {ch} cols {} O D F {:?}", cols.len(), result);
                        }
                        break;
                    }
                    loss = next;
                }
            }
        }
    }
}
use num_bigint::BigInt as Big;
use num_integer::Integer;
use num_traits::{One, Zero};
type Mat = M<usize, Vec<Big>>;
fn primitive(a: &mut [Big]) {
    let mut g = Big::zero();
    for x in a.iter() {
        g = g.gcd(x);
        if g.is_one() {
            return;
        }
    }
    if !g.is_zero() {
        for x in a {
            *x /= &g;
        }
    }
}
fn put_exact(p: &mut Mat, mut a: Vec<Big>) {
    primitive(&mut a);
    for j in 0..a.len() {
        if a[j].is_zero() {
            continue;
        }
        if let Some(b) = p.get(&j) {
            let g = a[j].gcd(&b[j]);
            let (x, y) = (&a[j] / &g, &b[j] / &g);
            for k in j..a.len() {
                a[k] = &y * &a[k] - &x * &b[k];
            }
            primitive(&mut a[j..]);
        } else {
            p.insert(j, a);
            break;
        }
    }
}
fn null(p: &Mat, n: usize) -> Vec<Vec<Big>> {
    let mut ans = vec![];
    for j in 0..n {
        if p.contains_key(&j) {
            continue;
        }
        let mut v = vec![Big::zero(); n];
        v[j] = Big::one();
        for (&i, row) in p.iter().rev() {
            let y: Big = v.iter().zip(row).map(|(x, t)| x * t).sum();
            if y.is_zero() {
                continue;
            }
            let g = y.gcd(&row[i]);
            let d = &row[i] / &g;
            for x in &mut v {
                *x *= &d;
            }
            v[i] = -y / g;
        }
        primitive(&mut v);
        for row in p.values() {
            assert!(v.iter().zip(row).map(|(x, t)| x * t).sum::<Big>().is_zero());
        }
        ans.push(v);
    }
    ans
}
fn lc(r: &Row) -> Row {
    let mut out = Row::new();
    for (&(s, f), &x) in r {
        for i in 0..9 {
            if f >> i & 1 == 0 {
                continue;
            }
            let (a, d) = op(s, i);
            let h = f ^ (1 << i);
            for j in 0..9 {
                if h >> j & 1 != 0 {
                    continue;
                }
                let (b, e) = op(a, if j == 8 { 8 } else { j ^ 4 });
                *out.entry((b, h | (1 << j))).or_default() +=
                    x * d * e * sgn(f, i) * sgn(h, j) * if j == 8 { 1 } else { 2 };
            }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn residual(r: &Row, roots: &[i64]) -> Row {
    let mut z = r.clone();
    for &t in roots {
        let mut d = lc(&z);
        for (&i, &x) in &z {
            *d.entry(i).or_default() -= t * x;
        }
        d.retain(|_, x| *x != 0);
        z = d;
    }
    z
}

fn compress(u: &mut M<usize, Vec<i64>>, mut row: Vec<i64>) {
    for x in &mut row {
        *x %= P
    }
    for j in 0..row.len() {
        let c = row[j];
        if c == 0 {
            continue;
        }
        if let Some(y) = u.get(&j) {
            for (x, t) in row.iter_mut().zip(y) {
                *x = (*x - c * t) % P;
            }
        } else {
            let d = inv(c);
            for x in &mut row {
                *x = *x * d % P
            }
            u.insert(j, row);
            break;
        }
    }
}
fn reduce(x: &Big) -> i64 {
    use num_traits::ToPrimitive;
    (x % P).to_i64().unwrap()
}
fn project(s: u32, f: u32, i: u32) -> Row {
    let r = block(s, f, i, i);
    let roots: Vec<_> = (0..i).map(|h| ((i - h) * (10 - i - h)) as i64).collect();
    residual(&r, &roots)
}

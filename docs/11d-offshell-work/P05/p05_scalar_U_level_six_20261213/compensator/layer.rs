#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
const P: i64 = 65521;
fn inv(x: i64) -> i64 {
    let (mut z, mut a, mut b) = (1, x, P - 2);
    while b > 0 {
        if b & 1 != 0 {
            z = z * a % P;
        }
        a = a * a % P;
        b /= 2;
    }
    z
}
fn bit(i: usize) -> usize {
    1 << (i % 8)
}
fn c(i: usize, x: usize) -> i64 {
    sign(x as u32, i % 8) * if i >= 8 && x & bit(i) != 0 { -1 } else { 1 }
}
fn spin(m: u32) -> (usize, Vec<i64>) {
    let b = (m >> 8).count_ones();
    let mut r = (0..256).map(|_| (-1i64).pow(b / 2)).collect::<Vec<_>>();
    let mut off = 0;
    for i in (0..16).rev() {
        if (m >> i) & 1 != 0 {
            for (j, x) in r.iter_mut().enumerate() {
                *x *= c(i, j ^ off);
            }
            off ^= bit(i);
        }
    }
    (off, r)
}
// Spin9 polynomial on Lambda^(2,4); on Lambda8 use the normalized
// invariant and its noncompact-direction derivatives, not a Spin10 projector.
fn b4(g: &[G], m: u32, roots: &[i64]) -> Form {
    let mut a = Form::from([(m, 1)]);
    for &e in roots {
        let mut z = Form::new();
        plus(&mut z, &a, -e);
        for i in 0..9 {
            for j in 0..i {
                let f = mul(g[i], g[j]);
                plus(&mut z, &act(f, &act(f, &a)), -1);
            }
        }
        a = z;
    }
    a
}
fn main() {
    let (gs, o, ps) = seed();
    let mut words = std::collections::BTreeMap::new();
    let set = o
        .keys()
        .map(|m| ((m ^ m >> 8) & 255) as usize)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(set.len(), 16);
    for i in &set {
        for j in &set {
            assert!(set.contains(&(i ^ j)));
        }
    }
    let mut reps = vec![];
    let mut block = [(999, 999); 256];
    for i in 0..256 {
        if block[i].0 == 999 {
            for (k, j) in set.iter().enumerate() {
                block[i ^ j] = (reps.len(), k);
            }
            reps.push(i);
        }
    }
    for (name, degree, roots) in [
        ("36", 2, vec![72]),
        ("84", 2, vec![56]),
        ("44+495", 4, vec![80, 96, 120]),
        ("231", 4, vec![72, 80, 120, 128]),
        ("1050", 4, vec![72, 96, 128]),
    ] {
        let mut pivots = vec![vec![Vec::<i64>::new(); 256]; 16];
        let mut count = 0;
        let mut cases = vec![o.clone()];
        cases.extend(ps.clone());
        for i in 0..9 {
            for j in i..9 {
                cases.push(act(gs[i], &ps[j]));
            }
        }
        let mask = (0u32..65536)
            .map(|x| (x * 28229 + 7171) & 65535)
            .filter(|x| x.count_ones() == degree)
            .take(60)
            .map(|x| b4(&gs, x, &roots));
        let mut chain = mask.take(32).chain(cases.into_iter());
        while let Some(z) = chain.next() {
            let d = z.keys().next().map_or(0, |m| m.count_ones());
            if z.is_empty() {
                continue;
            }
            let mut mat = vec![[0i64; 256]; 256];
            let mut par = None;
            for (&m, &v) in &z {
                let h = (m >> 8).count_ones() & 1;
                if let Some(t) = par {
                    assert_eq!(h, t);
                }
                par = Some(h);
                let (off, r) = words.entry(m).or_insert_with(|| spin(m));
                for j in 0..256 {
                    mat[j][j ^ *off] += v * r[j];
                }
            }
            let mut inblock = None;
            for j in 0..256 {
                let mut row = [0i64; 256];
                let mut part = None;
                for i in 0..16 {
                    let y = j ^ bit(i);
                    for x in 0..256 {
                        let v = mat[y][x];
                        if v == 0 {
                            continue;
                        }
                        let (a, b) = block[x ^ bit(i)];
                        if let Some(t) = part {
                            assert_eq!(a, t);
                        }
                        part = Some(a);
                        row[16 * i + b] = v * c(i, j) % P;
                    }
                }
                let Some(a) = part else {
                    continue;
                };
                let mut relation = 0;
                for i in 0..16 {
                    for b in 0..16 {
                        let x = reps[a] ^ set.iter().nth(b).unwrap() ^ bit(i);
                        relation += row[i * 16 + b] * c(i, x) * if i >= 8 { -1 } else { 1 };
                    }
                }
                if d == 8 {
                    assert_eq!(relation % P, 0);
                }
                let pivot = &mut pivots[a];
                if let Some(t) = inblock {
                    assert_eq!(a ^ block[j].0, t);
                }
                inblock = Some(a ^ block[j].0);
                for k in 0..256 {
                    let s = row[k] % P;
                    if s == 0 {
                        continue;
                    }
                    if pivot[k].is_empty() {
                        let r = inv(s);
                        pivot[k] = row.iter().map(|x| x % P * r % P).collect();
                        break;
                    }
                    for l in k..256 {
                        row[l] -= s * pivot[k][l];
                    }
                }
            }
            count += 1;
            if pivots.iter().all(|p| p.iter().all(|x| !x.is_empty())) {
                break;
            }
        }
        let ranks = pivots
            .iter()
            .map(|p| p.iter().filter(|x| !x.is_empty()).count())
            .collect::<Vec<_>>();
        println!(
            "case {name} inputs {count} rank {} {ranks:?}",
            ranks.iter().sum::<usize>()
        );
    }
}

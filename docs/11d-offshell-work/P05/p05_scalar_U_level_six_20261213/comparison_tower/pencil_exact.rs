// Construct the pencil on all weights first, glue by signed two-term
// equations, then impose the positive simple root strings on components.
use std::collections::{BTreeMap as Map, BTreeSet as Set};
type W = [i32; 5];
type R = Map<usize, i128>;
fn s(a: usize) -> i128 {
    if a.count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn put(r: &mut R, j: usize, a: i128) {
    let x = r.entry(j).or_default();
    *x += a;
    if *x == 0 {
        r.remove(&j);
    }
}
fn rank(vs: Vec<R>) -> usize {
    let mut b = Map::<usize, R>::new();
    for mut r in vs.into_iter().rev() {
        while let Some((&j, _)) = r.last_key_value() {
            let d = r.values().copied().fold(0, gcd);
            for x in r.values_mut() {
                *x /= d
            }
            if let Some(v) = b.get(&j) {
                let k = r[&j];
                for x in r.values_mut() {
                    *x *= v[&j]
                }
                for (&q, &y) in v {
                    put(&mut r, q, -k * y)
                }
            } else {
                b.insert(j, r);
                break;
            }
        }
    }
    b.len()
}
fn dim(w: W) -> i128 {
    let mut y = [0i128; 5];
    let mut a = 1;
    let mut b = 1;
    for j in 0..5 {
        y[j] = w[j] as i128 + 8 - 2 * j as i128;
        for i in 0..j {
            a *= y[i] * y[i] - y[j] * y[j];
            b *= 4 * ((j - i) * (8 - i - j)) as i128
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn main() {
    let modes = (0usize..32)
        .filter(|i| i.count_ones() & 1 == 0)
        .rev()
        .collect::<Vec<_>>();
    let bit = |a| 1usize << modes.iter().position(|&x| x == a).unwrap();
    let mut tabs = Map::<W, Vec<R>>::new();
    let mut rel = Map::<(usize, usize, usize), R>::new();
    let mut labels = Map::new();
    for m in 0..65536usize {
        if m & bit(0) == 0 || m & bit(15) != 0 {
            continue;
        }
        let wt: W = std::array::from_fn(|j| {
            modes
                .iter()
                .filter(|&&i| m & bit(i) != 0)
                .map(|&x| 2 * ((x >> j) & 1) as i32 - 1)
                .sum()
        });
        for h in 0..=4 {
            let mut u = wt.map(|v| v + 4);
            u[4] -= 2 * h as i32;
            if !u[..4].windows(2).all(|v| v[0] >= v[1]) || u[3] < u[4].abs() {
                continue;
            }
            let id = h * 65536 + m;
            labels.insert(id, u);
            for j in 0..4 {
                let a = bit(31 - (1 << j));
                let b = bit(16 + (1 << j));
                if m & a != 0 {
                    put(
                        rel.entry((j, h, m ^ a)).or_default(),
                        id,
                        s(m & (a - 1)) * if j % 2 == 0 { -1 } else { 1 },
                    )
                }
                if m & b == 0 {
                    put(
                        rel.entry((j, h + 1, m ^ b)).or_default(),
                        id,
                        -s(m & (b - 1)),
                    )
                }
            }
        }
    }
    let mut graph = Map::<usize, Vec<(usize, i128)>>::new();
    let mut dead = Set::new();
    for v in rel.values() {
        match v.len() {
            1 => {
                dead.insert(*v.keys().next().unwrap());
            }
            2 => {
                let (&i, &a) = v.first_key_value().unwrap();
                let (&j, &b) = v.last_key_value().unwrap();
                assert_eq!(labels[&i], labels[&j]);
                graph.entry(i).or_default().push((j, -a * b));
                graph.entry(j).or_default().push((i, -a * b));
            }
            _ => unreachable!(),
        }
    }
    let mut seen = Set::new();
    let mut nc = 0;
    for (&i, &w) in &labels {
        if seen.contains(&i) {
            continue;
        }
        let mut stack = vec![(i, 1)];
        let mut c = R::new();
        let mut kill = false;
        while let Some((l, a)) = stack.pop() {
            if seen.insert(l) {
                c.insert(l, a);
                kill |= dead.contains(&l);
                if let Some(q) = graph.get(&l) {
                    for &(p, b) in q {
                        stack.push((p, a * b));
                    }
                }
            } else {
                kill |= c[&l] != a
            }
        }
        if !kill {
            tabs.entry(w).or_default().push(c);
            nc += 1
        }
    }
    let mut total = 0;
    let mut tally = Map::new();
    for (w, cs) in tabs {
        let n = cs.len();
        let mut cols = vec![];
        for col in cs {
            let mut r = R::new();
            for j in 0..5 {
                let edges = modes
                    .iter()
                    .filter_map(|&a| {
                        if j == 4 && a & 24 == 0 {
                            Some((bit(a), bit(a + 24)))
                        } else if j < 4 && (a & (3 << j)) == (2 << j) {
                            Some((bit(a), bit(a - (1 << j))))
                        } else {
                            None
                        }
                    })
                    .collect::<Vec<_>>();
                for (&idx, &v) in &col {
                    let m = idx % 65536;
                    let h = idx / 65536;
                    let k = match j {
                        3 => h + 1,
                        4 => 5 - h,
                        _ => 1,
                    };
                    // Divided-power formula: disjoint root edges commute on the exterior space.
                    for q in 0usize..1 << edges.len() {
                        if q.count_ones() as usize != k {
                            continue;
                        }
                        let mut z = m;
                        let mut f = v;
                        for (l, &(a, b)) in edges.iter().enumerate() {
                            if q >> l & 1 == 0 {
                                continue;
                            }
                            if z & a == 0 || z & b != 0 {
                                f = 0;
                                break;
                            }
                            z ^= a;
                            f *= s(z & (a - 1)) * s(z & (b - 1));
                            z ^= b;
                        }
                        if f != 0 {
                            put(&mut r, (5 * j + h) * 65536 + z, f)
                        }
                    }
                }
            }
            cols.push(r)
        }
        let k = n - rank(cols);
        if k > 0 {
            let d = dim(w);
            println!("{w:?} dim={d} mult={k}");
            total += k as i128 * d;
            tally.insert(w, k);
        }
    }
    let mut check = Map::new();
    for l in std::fs::read_to_string("pencil.log")
        .unwrap()
        .lines()
        .filter(|l| l.contains("mult<="))
    {
        let w: W = l[1..l.find(']').unwrap()]
            .split(", ")
            .map(|x| x.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        check.insert(w, l.split("<=").last().unwrap().parse().unwrap());
    }
    assert_eq!(check, tally);
    println!(
        "{} variables, {} signed components, {} surviving types, exact total {total}",
        labels.len(),
        nc,
        tally.len()
    );
}

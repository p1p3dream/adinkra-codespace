include!("gd_linear.rs");
fn read(file: &str) -> Vec<V> {
    std::fs::read_to_string(file)
        .unwrap()
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|a| {
                    let (x, n) = a.split_once(':').unwrap();
                    (x.parse::<usize>().unwrap(), n.parse::<i64>().unwrap())
                })
                .collect()
        })
        .collect()
}
fn wedge(m: usize, i: usize) -> V {
    if m >> i & 1 == 1 {
        V::new()
    } else {
        V::from([(m | (1 << i), s(m & ((1 << i) - 1)))])
    }
}
fn omega(m: usize) -> V {
    let mut v = V::new();
    for i in 0..16 {
        for (u, c) in wedge(m, 31 - i) {
            ax(&mut v, &wedge(u, i), c * s(i & 21))
        }
    }
    v
}
fn dot(x: &V, v: &V) -> i64 {
    x.iter()
        .fold(0, |r, (i, n)| (r + v.get(i).copied().unwrap_or(0) * n) % P)
}
fn back(f: &Cover, t: usize, h: usize) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        for (&w, &n) in v {
            if f.words[w].0 != h {
                continue;
            }
            for (m, c) in wedge(t, i) {
                ax(a.entry(w).or_default(), &wedge(m, j), c * n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, v) in a {
        let mut x = v;
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000);
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn gamma(m: usize) -> V {
    let mut z = V::new();
    let mut t = m & 0x55555555;
    while t != 0 {
        let b = t & t.wrapping_neg();
        t ^= b;
        if m & (b << 1) == 0 {
            inc(&mut z, m ^ (3 * b), 1)
        }
    }
    z
}
fn cross(f: &Cover, g: &Vector, t: usize, h: usize) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        let mut y = V::new();
        for &(r, b) in &g.mul[i] {
            if r >> 32 == 10 {
                for (m, c) in diff(t, (r & MASK).trailing_zeros() as usize, None) {
                    ax(&mut y, &wedge(m, j), b * c)
                }
            }
        }
        for &(r, b) in &g.mul[j] {
            if r >> 32 == 10 {
                for (m, c) in wedge(t, i) {
                    ax(
                        &mut y,
                        &diff(m, (r & MASK).trailing_zeros() as usize, None),
                        b * c,
                    )
                }
            }
        }
        for (&w, &n) in v {
            if f.words[w].0 == h {
                ax(a.entry(w).or_default(), &y, n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, v) in a {
        let mut x = v;
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000);
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn load(file: &str) -> Vec<(usize, V)> {
    std::fs::read_to_string(file)
        .unwrap()
        .lines()
        .map(|s| {
            let mut it = s.split_whitespace();
            let n = it.next().unwrap().parse().unwrap();
            let mut a = V::new();
            for (i, x) in it.enumerate() {
                inc(&mut a, i, x.parse().unwrap());
            }
            (n, a)
        })
        .collect()
}
fn parse(s: &str) -> V {
    let a = s
        .split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|c| c.parse::<i64>().unwrap())
        .collect::<Vec<_>>();
    a.chunks_exact(2).map(|x| (x[0] as usize, x[1])).collect()
}
fn rank(mut a: Vec<Vec<i64>>) -> (usize, i64) {
    let mut n = 0;
    let mut piv = 1;
    let l = a.len();
    for i in (0..a[0].len()).rev() {
        let Some(k) = (n..l).find(|&k| a[k][i] != 0) else {
            continue;
        };
        if k != n {
            a.swap(k, n);
            piv = -piv
        }
        piv = piv * a[n][i] % P;
        let v = inv(a[n][i]);
        for k in n + 1..l {
            let c = a[k][i] * v % P;
            for j in 0..=i {
                a[k][j] = (a[k][j] - c * a[n][j] % P) % P
            }
        }
        n += 1;
    }
    (n, piv.rem_euclid(P))
}
use std::collections::HashMap as H;
fn step(a: H<u32, i64>, out: &mut H<u32, i64>, j: usize) -> usize {
    let mask = if j == 4 { 16 } else { 3 << j };
    let mut ticks = 0;
    for (m, n) in a {
        if n == 0 {
            continue;
        }
        let mut w = m;
        while w != 0 {
            let i = w.trailing_zeros() as usize;
            w &= w - 1;
            if i & mask != 1 << j {
                continue;
            }
            let r = i ^ mask;
            if m >> r & 1 == 1 {
                continue;
            }
            let sign = s((m as usize) & ((1 << r.max(i)) - (2 << r.min(i))));
            let y = m ^ (1 << i) ^ (1 << r);
            let e = out.entry(y).or_default();
            *e = (*e + n * sign) % P;
            ticks += 1
        }
    }
    ticks
}
struct Layer {
    to: usize,
    j: usize,
    op: Vec<(usize, i64)>,
}
fn tree(c: i64) -> Vec<Layer> {
    let mut t = Map::from([(vec![], 0)]);
    let mut tree = vec![Layer {
        to: 0,
        j: 0,
        op: vec![],
    }];
    let mut ops = Map::new();
    for l in std::fs::read_to_string("gd_return.tsv").unwrap().lines() {
        let v: Vec<_> = l
            .split_whitespace()
            .map(|c| c.parse::<i64>().unwrap())
            .collect();
        let mut path = vec![];
        let mut at = 0;
        for &j in &v[3..] {
            path.push(j);
            if !t.contains_key(&path) {
                t.insert(path.clone(), tree.len());
                tree.push(Layer {
                    to: at,
                    j: j as usize,
                    op: vec![],
                })
            }
            at = t[&path];
        }
        let e = ops.entry((at, v[1] as usize)).or_insert(0);
        *e = (*e + v[2] * if v[0] == 0 { 1 } else { c }) % P;
    }
    for ((t, p), n) in ops {
        if n != 0 {
            tree[t].op.push((p, n))
        }
    }
    tree
}
fn applytrans(tree: &[Layer], v: &[(usize, i64)]) -> (H<u32, i64>, usize, usize) {
    let mut stack: Vec<_> = (0..tree.len()).map(|_| H::new()).collect();
    let (mut maximum, mut total) = (0, 0);
    for i in (0..tree.len()).rev() {
        let layer = &tree[i];
        let mut n = 0;
        for &(pair, c) in &layer.op {
            let low = pair & pair.wrapping_neg();
            let high = pair ^ low;
            assert!(high.is_power_of_two());
            for &(x, w) in v {
                if x & pair != pair {
                    continue;
                }
                let sign = s(x & (high - 2 * low));
                let e = stack[i].entry((x ^ pair) as u32).or_insert(0);
                *e = (*e + c * w % P * sign) % P;
                n += 1;
            }
        }
        if i != 0 {
            let b = std::mem::take(&mut stack[i]);
            n += step(b, &mut stack[layer.to], layer.j);
        }
        assert!(n < 15000000);
        total += n;
        maximum = maximum.max(n)
    }
    (std::mem::take(&mut stack[0]), maximum, total)
}
fn d2(f: &Cover, g: &Vector, t: usize, h: usize) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        let mut y = V::new();
        for &(r, b) in &g.mul[i] {
            if r >> 32 != 10 {
                continue;
            }
            for &(p, e) in &g.mul[j] {
                if p >> 32 != 10 {
                    continue;
                }
                for (m, c) in diff(t, (r & MASK).trailing_zeros() as usize, None) {
                    ax(
                        &mut y,
                        &diff(m, (p & MASK).trailing_zeros() as usize, None),
                        b * c * e,
                    );
                }
            }
        }
        for (&w, &n) in v {
            if f.words[w].0 == h {
                ax(a.entry(w).or_default(), &y, n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, mut x) in a {
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000);
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let mut rows: Vec<_> = std::fs::read_to_string(format!("{t}/gd6/sixjet.txt"))
        .unwrap()
        .lines()
        .take(57)
        .map(|l| parse(l.split_once('{').unwrap().1))
        .collect();
    let b = read(&format!("{t}/gd_h3_10.txt"));
    let a = read(&format!("{t}/gdshort1.txt"))
        .iter()
        .map(|u| apply(u, omega))
        .collect::<Vec<_>>();
    let quart = read(&format!("{t}/gdmin.txt"));
    let mut g3 = V::new();
    let mut four = V::new();
    for (i, c) in b.iter().enumerate() {
        inc(&mut g3, 79 + i, c.get(&2147967259).copied().unwrap_or(0));
    }
    rows.push(g3);
    rows.push(V::new());
    rows.push(V::new());
    for (i, c) in quart.iter().enumerate() {
        inc(
            &mut four,
            i,
            c.get(&(996186 | (1 << 31))).copied().unwrap_or(0),
        );
    }
    rows.push(four);
    let raw = std::fs::read_to_string(format!("{t}/gdbr5.txt")).unwrap();
    let m: Vec<usize> = raw
        .lines()
        .map(|l| l.split_whitespace().nth(1).unwrap().parse().unwrap())
        .collect();
    let top = load(&format!("{t}/fr3_7.txt"));
    for j in 0..=7 {
        let (slot, mask) = if j == 7 {
            (60, 996186)
        } else {
            (j, m[j] ^ (1 << 31))
        };
        if mask & 2 != 0 {
            for (i, c) in b.iter().enumerate() {
                inc(
                    &mut rows[slot],
                    79 + i,
                    2 * s(mask & 1) * c.get(&(mask ^ 2)).copied().unwrap_or(0),
                );
            }
        }
    }
    for (h, cols) in [&b, &a].into_iter().enumerate() {
        let offset = if h == 0 { 79 } else { 83 };
        let mut fill = |j: usize, r: V| {
            for (i, c) in cols.iter().enumerate() {
                inc(&mut rows[j], offset + i, dot(&r, c));
            }
        };
        for (i, x) in [50602087, 75571495].into_iter().enumerate() {
            fill(58 + i, back(&f, x, h))
        }
        for j in 7..15 {
            fill(j, cross(&f, &g, m[j], h))
        }
        for (i, (x, _)) in top.iter().enumerate() {
            fill(i + 38, d2(&f, &g, *x, h))
        }
    }
    let mut out = String::new();
    use std::fmt::Write;
    let mut base = Frame::default();
    for j in (57..61).chain(0..57) {
        writeln!(out, "{j} {:?}", rows[j]).unwrap();
        let (res, mut rel) = base.project(rows[j].clone());
        if res.is_empty() {
            inc(&mut rel, j, -1);
            println!("dependent {j} {rel:?}");
        } else {
            base.push(rows[j].clone(), j);
        }
    }
    println!("expected 61 got {}", base.0.len());
    let name = format!("{t}/gd6/lower.txt");
    assert!(!std::path::Path::new(&name).exists());
    std::fs::write(name, out).unwrap()
}

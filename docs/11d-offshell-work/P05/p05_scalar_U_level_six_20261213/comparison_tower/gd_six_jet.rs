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
    let u = load(&format!("{t}/gd6/fr4_7.txt"));
    let mut mat = Frame::default();
    let mut l = V::new();
    for (m, v) in &u {
        let (r, mut a) = mat.project(v.clone());
        if r.is_empty() {
            inc(&mut a, *m, -1);
            l = a
        } else {
            mat.push(v.clone(), *m);
        }
    }
    assert_eq!(mat.0.len(), 19);
    let w = read(&format!("{t}/gd6/gdfb4.txt"))
        .into_iter()
        .map(|v| apply(&v, omega))
        .collect::<Vec<_>>();
    let b = read(&format!("{t}/gdfc3.txt"));
    let mut z = String::new();
    use std::fmt::Write;
    let mut eq: Vec<V> = vec![];
    for s in std::fs::read_to_string(format!("{t}/gdbr5.txt"))
        .unwrap()
        .lines()
        .take(25)
    {
        eq.push(parse(s.split_once('{').unwrap().1));
    }
    let mut test = Frame::default();
    let gprobes = w
        .iter()
        .flat_map(|v| v.keys().copied().filter(|x| x >> 31 == 1))
        .collect::<std::collections::BTreeSet<_>>();
    for m in gprobes {
        let mut r = V::new();
        for (i, v) in w.iter().enumerate() {
            inc(&mut r, 59 + i, v.get(&m).copied().unwrap_or(0));
        }
        if !test.push(r.clone(), m) {
            continue;
        }
        let v = m ^ (1 << 31);
        if v & 2 != 0 {
            for (i, x) in b.iter().enumerate() {
                inc(
                    &mut r,
                    i + 21,
                    2 * s(v & 1) * x.get(&(v ^ 2)).copied().unwrap_or(0),
                );
            }
        }
        println!("upper G probe {m}");
        eq.push(r);
    }
    assert_eq!(test.0.len(), 13);
    let mut e = V::new();
    let mut y = V::new();
    for (&m, &n) in &l {
        ax(&mut y, &back(&f, m, 0), n)
    }
    for (i, x) in w.iter().enumerate() {
        inc(&mut e, 59 + i, dot(&y, x));
    }
    let mut up = Frame::default();
    for q in &eq[25..] {
        up.push(q.range(59..).map(|(&x, &n)| (x, n)).collect(), 0);
    }
    println!("upper D residual on B {:?}", up.project(e.clone()).0);
    let mut x = read(&format!("{t}/gdmin.txt"));
    let mut a = read(&format!("{t}/gdqa2.txt"))
        .into_iter()
        .map(|v| apply(&apply(&v, omega), omega))
        .collect::<Vec<_>>();
    for v in read(&format!("{t}/gd13.top")) {
        a.push(apply(&apply(&v, gamma), gamma));
    }
    x.extend(a);
    assert_eq!(x.len(), 21);
    let db = load(&format!("{t}/fc3read.txt"));
    for ((m, cb), (j, ci)) in db.into_iter().zip(load(&format!("{t}/fr3_7.txt"))) {
        assert_eq!(m, j);
        let mut row = V::new();
        for (i, n) in cb {
            inc(&mut row, 21 + i, n)
        }
        for (i, n) in ci {
            inc(&mut row, 41 + i, n)
        }
        for h in 0..2 {
            let y = cross(&f, &g, m, h);
            for (i, v) in x.iter().enumerate() {
                if h == ((i >= 11) as usize) {
                    inc(&mut row, i, dot(&y, v));
                }
            }
        }
        eq.push(row)
    }
    assert_eq!(eq.len(), 56);
    for h in 0..2 {
        let mut y = V::new();
        for (&m, &n) in &l {
            ax(&mut y, &d2(&f, &g, m, h), n)
        }
        for (i, v) in x.iter().enumerate() {
            if h == ((i >= 11) as usize) {
                inc(&mut e, i, dot(&y, v));
            }
        }
    }
    let mut y = V::new();
    let mut q = V::new();
    for (&m, &n) in &l {
        ax(&mut y, &cross(&f, &g, m, 0), n);
        ax(&mut q, &cross(&f, &g, m, 1), n)
    }
    for (i, v) in b.iter().enumerate() {
        inc(&mut e, 21 + i, dot(&y, v));
    }
    let v = read(&format!("{t}/gdfb3.txt"));
    let trie = tree(7);
    println!("T transfer support {}", q.len());
    for row in q.into_iter().collect::<Vec<_>>().chunks(16000) {
        let (r, mx, total) = applytrans(&trie, row);
        println!("T block {} max {mx} work {total}", row.len());
        for (i, c) in v.iter().enumerate() {
            inc(
                &mut e,
                i + 41,
                r.iter().fold(0, |s, (&a, &n)| {
                    (s + n * c.get(&(a as usize)).copied().unwrap_or(0)) % P
                }),
            );
        }
    }
    eq.push(e);
    let mut test = Frame::default();
    for (i, v) in eq.iter().enumerate() {
        writeln!(z, "{i} {v:?}").unwrap();
        test.push(v.clone(), i);
        if [14, 24, 37, 55, 56].contains(&i) {
            println!("prefix {} rank {}", i + 1, test.0.len());
        }
    }
    writeln!(z, "functional {l:?}").unwrap();
    let name = format!("{t}/gd6/sixjet.txt");
    assert!(!std::path::Path::new(&name).exists());
    std::fs::write(name, z).unwrap()
}

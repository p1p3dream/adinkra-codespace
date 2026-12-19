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
fn main() {
    let tmp = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let y = read(&format!("{tmp}/gdmin.txt"));
    let z = read(&format!("{tmp}/gdqs24.txt"));
    let x = read(&format!("{tmp}/gd_h3_10.txt"));
    let a = read(&format!("{tmp}/gdshort1.txt"));
    let mut g0 = Frame::default();
    let mut g4 = Frame::default();
    for (i, v) in y.iter().enumerate() {
        g0.push(apply(v, |x| diff(x, 31, None)), i);
    }
    assert_eq!(g0.0.len(), 7);
    for (i, v) in z.iter().enumerate() {
        g4.push(v.clone(), i);
    }
    let mut eq = Frame::default();
    let mut mat = vec![];
    for (i, v) in x.iter().enumerate() {
        mat.push(emit(&f, 0, v, None, None));
        eq.push(mat[i].clone(), i);
    }
    for v in &a {
        let r = emit(&f, 1, &apply(v, omega), None, None);
        eq.push(r.clone(), mat.len());
        mat.push(r);
    }
    assert_eq!(eq.0.len(), 3);
    let (r, n) = g.mul[31]
        .iter()
        .find(|(r, _)| r >> 32 == 10)
        .copied()
        .unwrap();
    println!(
        "tag 10 letter {} coefficient {n}",
        (r & MASK).trailing_zeros()
    );
    for i in 0..mat.len() {
        let (u, mut c) = eq.project(mat[i].clone());
        assert!(u.is_empty());
        inc(&mut c, i, -1);
        if c.is_empty() {
            continue;
        }
        assert!(apply(&c, |k| mat[k].clone()).is_empty());
        let v = apply(&c, |h| if h < x.len() { x[h].clone() } else { V::new() });
        let mut t = apply(&v, |m| wedge(m, (r & MASK).trailing_zeros() as usize));
        scale(&mut t, n);
        assert!(apply(&t, |m| diff(m, 31, None)).is_empty());
        assert!(g4.project(t.clone()).0.is_empty());
        let (obs, _) = g0.project(t);
        println!(
            "relation {c:?} component {} obstruction {} pivot {:?}",
            v.len(),
            obs.len(),
            obs.first_key_value()
        );
    }
}

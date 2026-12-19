include!("jscalar_model.rs");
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
fn backwards(c: &Cover, h: usize, m: usize, meter: &mut usize) -> V {
    let mut a = Map::<usize, V>::new();
    for (&(i, j), r) in &c.terms {
        for (x, f) in wedge(m, i) {
            for (y, g) in wedge(x, j) {
                for (&l, &n) in r {
                    if c.words[l].0 == h {
                        inc(a.entry(l).or_default(), y, f * g * n);
                    }
                }
            }
        }
    }
    let mut t = V::new();
    for (l, mut v) in a {
        for &j in c.words[l].1.iter().rev() {
            *meter += v.len();
            assert!(*meter < 15000000);
            v = apply(&v, |k| tr(k, j + 5, None));
        }
        ax(&mut t, &v, 1);
    }
    t
}
fn lower(m: usize) -> V {
    let mut v = V::new();
    for i in 0..16 {
        for (x, f) in diff(m, i, None) {
            ax(&mut v, &diff(x, 31 - i, None), s(i & 21) * f);
        }
    }
    v
}
fn main() {
    let f = read(&std::env::args().nth(1).unwrap());
    assert_eq!(f.len(), 2);
    let (&m, &x) = f[0].first_key_value().unwrap();
    let &m2 = f[1]
        .keys()
        .find(|i| {
            x * f[1][i] % P
                != f[0].get(i).copied().unwrap_or(0) * f[1].get(&m).copied().unwrap_or(0) % P
        })
        .unwrap();
    let d = |a: i64, b: i64, c: i64, d: i64| (a * d - b * c).rem_euclid(P);
    let val = |j: usize, i: usize| f[j].get(&i).copied().unwrap_or(0);
    let input = d(val(0, m), val(0, m2), val(1, m), val(1, m2));
    assert_ne!(input, 0);
    println!("basis rows {m} {m2} det {input}");
    let mut cost = 0;
    let mut ac = vec![];
    for j in 0..2 {
        let c = line_cover(&format!("row1408_{j}.tsv"));
        let mut a = vec![];
        for m in [m, m2] {
            let b = backwards(&c, 1, m, &mut cost);
            let z = apply(&b, lower);
            cost += b.len();
            assert!(cost < 15000000);
            a.push([dot(&z, &f[0]), dot(&z, &f[1])]);
        }
        let r = low(1, 3, None);
        let u = apply(&r[0], omega);
        let mut full = emit(&c, 1, &u, None, None);
        let mut b = V::new();
        for &m in r[0].keys() {
            let z = backwards(&c, 1, m, &mut cost);
            inc(&mut b, m, dot(&z, &u));
        }
        assert_eq!(full.len(), b.len());
        ax(&mut full, &b, -1);
        assert!(full.is_empty());
        println!("anchor {j} low {b:?} middle {a:?} cost {cost}");
        ac.push(a);
    }
    for t in [0, 1, 63] {
        let a = |r: usize, c: usize| (ac[0][r][c] + t * ac[1][r][c]).rem_euclid(P);
        println!("t {t} det {}", d(a(0, 0), a(0, 1), a(1, 0), a(1, 1)));
    }
}

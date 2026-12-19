use std::collections::BTreeMap as M;
type W = [i32; 5];
fn sort(mut v: W, b: bool) -> (W, i64) {
    let mut f = 1;
    let mut m = 1;
    for i in 0..5 {
        if v[i] < 0 {
            m = -m;
            v[i] = -v[i]
        }
        if b && v[i] == 0 {
            return (v, 0);
        }
        for j in 0..i {
            if v[j] == v[i] {
                return (v, 0);
            }
            if v[j] < v[i] {
                f = -f
            }
        }
    }
    v.sort();
    v.reverse();
    if b {
        f *= m
    } else {
        v[4] *= m as i32
    }
    (v, f)
}
type Ch = M<W, i64>;
fn plus(c: &mut Ch, w: W, n: i64) {
    *c.entry(w).or_default() += n;
}
fn wt(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn sum(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn prod(f: &Ch, y: &Ch) -> Ch {
    let rho = [8, 6, 4, 2, 0];
    let mut c = Ch::new();
    for (&v, &a) in f {
        for (&w, &b) in y {
            let (u, t) = sort(sum(sum(v, rho), w), false);
            if t != 0 {
                plus(&mut c, std::array::from_fn(|i| u[i] - rho[i]), t * a * b);
            }
        }
    }
    c.retain(|_, v| *v != 0);
    c
}
type L = [i32; 4];
type Ct = M<L, i64>;
fn read(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter_map(|x| x.parse().ok())
        .collect()
}
fn load(s: &str) -> String {
    std::fs::read_to_string(s).unwrap()
}
fn restrict(c: &Ch) -> Ct {
    let mut z = Ct::new();
    for (&[a, b, h, d, e], &t) in c {
        for i in (b..=a).step_by(2) {
            for j in (h..=b).step_by(2) {
                for k in (d..=h).step_by(2) {
                    for l in (e.abs()..=d).step_by(2) {
                        if i >= 9 {
                            *z.entry([i, j, k, l]).or_default() += t
                        }
                    }
                }
            }
        }
    }
    let mut r = Ct::new();
    for ([a, b, h, d], t) in z {
        for i in (b..=a).step_by(2) {
            for j in (h..=b).step_by(2) {
                for k in (d..=h).step_by(2) {
                    for l in (-d..=d).step_by(2) {
                        if i >= 9 {
                            *r.entry([i, j, k, l]).or_default() += t
                        }
                    }
                }
            }
        }
    }
    r.retain(|_, n| *n != 0);
    r
}
fn alt(w: L) -> Vec<(L, i64)> {
    fn rec(w: L, i: usize, s: i64, out: &mut Vec<(L, i64)>) {
        if i == 4 {
            out.push((w, s));
            return;
        }
        for j in i..4 {
            let mut a = w;
            a.swap(i, j);
            let t = if i == j { s } else { -s };
            rec(a, i + 1, t, out);
            if i < 3 {
                a[i] *= -1;
                a[3] *= -1;
                rec(a, i + 1, t, out)
            }
        }
    }
    let mut r = vec![];
    rec(w, 0, 1, &mut r);
    r
}
fn invert(z: &Ct) -> Ct {
    let r = [6, 4, 2, 0];
    let mut num = Ct::new();
    for (&w, &n) in z {
        for (a, t) in alt(std::array::from_fn(|j| w[j] + r[j])) {
            if a[0] >= 15 {
                *num.entry(std::array::from_fn(|i| a[i] - r[i])).or_default() += n * t
            }
        }
    }
    // geometric series for each positive root, truncating at the largest possible weight box via
    // the dominant-coefficient triangular identity instead of expanding infinite series
    let den = alt(r);
    let mut raw = Ct::new();
    for a in (9..=19).rev() {
        for b in (0..=a).rev().filter(|b| (a - b) % 2 == 0) {
            for c in (0..=b).rev().filter(|c| (a - c) % 2 == 0) {
                for d in (0..=c).rev().filter(|d| (a - d) % 2 == 0) {
                    let w = [a, b, c, d];
                    let mut n = *num.get(&w).unwrap_or(&0);
                    for &(u, t) in &den {
                        if u == r {
                            continue;
                        }
                        let mut p: L = std::array::from_fn(|i| (w[i] + r[i] - u[i]).abs());
                        p.sort();
                        p.reverse();
                        assert!(p > w);
                        n -= t * raw.get(&p).copied().unwrap_or(0);
                    }
                    if n != 0 {
                        assert!(n > 0);
                        raw.insert(w, n);
                    }
                }
            }
        }
    }
    raw
}
fn main() {
    let mut x = Ch::new();
    let mut n = 0;
    for l in load("gd_kernel.log")
        .lines()
        .filter(|l| l.starts_with("exact "))
    {
        let a = read(l);
        let w: W = std::array::from_fn(|j| a[j] as i32);
        assert_eq!(
            a[6] + a[7],
            read(
                load("g_char.txt")
                    .lines()
                    .find(|t| read(t)[..5] == a[..5])
                    .unwrap()
            )[5] + read(
                load("g_char.txt")
                    .lines()
                    .find(|t| read(t)[..5] == a[..5])
                    .unwrap()
            )[8]
        );
        assert!(x.insert(w, a[7]).is_none());
        n += 1
    }
    assert_eq!(n, 78);
    x.insert([11, 3, 1, 1, 1], 1);
    for (mut w, m) in x.clone() {
        w[4] *= -1;
        x.insert(w, m);
    }
    let mut f = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 1 {
            for (w, m) in f.clone() {
                plus(&mut f, sum(w, wt(i)), m)
            }
        }
    }
    let tr = |u: &Ch| u.get(&[0; 5]).copied().unwrap_or(0);
    let sing = |u: &Ch| tr(&prod(u, &f));
    let ext = |u: &Ch| sing(&prod(u, &f));
    let mut i = Ch::new();
    let mut b = Ch::new();
    for r in [-1, 1] {
        for a in [1, 3] {
            i.insert([3, a, 1, 1, r], 1);
            b.insert([3, 3, 3, 3, r * a], 1);
        }
    }
    let b2 = Ch::from([([2, 2, 0, 0, 0], 1), ([2, 0, 0, 0, 0], 1)]);
    let src = ext(&i);
    let target = ext(&b);
    let rel = ext(&b2);
    let hom = sing(&x);
    let d = src - rel + 2 * tr(&f) - hom;
    let invf = prod(&Ch::from([([0; 5], 1)]), &f);
    println!(
        "source I {src} output B {target} rel {rel} singFX {hom} singF {} raw zero weight {}",
        tr(&invf),
        tr(&f)
    );
    println!(
        "generic D on ker G rank {} coker {}",
        d - 2 * tr(&f) + 2 * tr(&invf),
        target - d + 2 * tr(&f) - 2 * tr(&invf)
    );
    println!("contributing F summands");
    for (&u, &m) in &invf {
        let fl = |y: &Ch| {
            let mut dual = u;
            dual[4] *= -1;
            y.get(&dual).copied().unwrap_or(0)
        };
        let src = fl(&prod(&i, &f));
        let tgt = fl(&prod(&b, &f));
        let rel = fl(&prod(&b2, &f));
        let x0 = fl(&x);
        let d = src - rel + if u == [0; 5] { 2 } else { 0 } - x0;
        println!(
            "{u:?} x{m}: I {src} B {tgt} rel {rel} X {x0} rank {d} coker {}",
            tgt - d
        );
    }
}

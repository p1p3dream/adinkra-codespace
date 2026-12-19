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
fn det(mut z: Vec<Vec<i64>>) -> i64 {
    let mut a = 1;
    let n = z.len();
    for j in (0..n).rev() {
        let Some(x) = (0..=j).rev().find(|&i| z[i][j] != 0) else {
            return 0;
        };
        if x != j {
            a = -a;
            z.swap(x, j)
        }
        a = a * z[j][j] % P;
        let h = inv(z[j][j]);
        for i in 0..j {
            let b = (h * z[i][j]) % P;
            for l in 0..j {
                z[i][l] = (z[i][l] - b * z[j][l]) % P
            }
        }
    }
    a.rem_euclid(P)
}
fn audit(v: &[V], w: W, t: u32) {
    let mut p = Frame::default();
    for (i, b) in v.iter().enumerate() {
        for (&x, &n) in b {
            assert!(x <= MASK && x.count_ones() == t && ext(x) == w && n.abs() < P && n != 0)
        }
        for j in [0, 6, 7, 8, 9] {
            assert!(apply(b, |m| tr(m, j, None)).is_empty())
        }
        assert!(p.push(b.clone(), i));
    }
}
fn om(x: usize) -> V {
    let mut z = V::new();
    for i in 0..16 {
        let j = 31 - i;
        let bits = (1 << j) | (1 << i);
        if bits & x == 0 {
            inc(&mut z, x | bits, s(i & 21) * s(x & ((1 << j) - (1 << i))))
        }
    }
    z
}
fn row(m: usize, h: usize, f: &Cover) -> V {
    let mut z = V::new();
    let mut ticks = 0usize;
    for (&(i, j), terms) in &f.terms {
        let b = (1 << i) | (1 << j);
        if i == j || b & m != 0 {
            continue;
        }
        let x = m | b;
        let a = -s(x & ((1 << i) - 1)) * s((x ^ (1 << i)) & ((1 << j) - 1));
        for (&l, &n) in terms {
            let (u, p) = &f.words[l];
            if *u != h {
                continue;
            }
            let mut r = V::from([(x, n * a)]);
            for &t in p.iter().rev() {
                let mut next = V::new();
                let mask = if t == 4 { 16 } else { 3 << t };
                for (y, c) in r {
                    let mut word = y;
                    while word > 0 {
                        let q = word.trailing_zeros() as usize;
                        word &= word - 1;
                        if q & mask != 1 << t {
                            continue;
                        }
                        let new = q ^ mask;
                        if y >> new & 1 != 0 {
                            continue;
                        }
                        let sign = s(y & ((1 << new.max(q)) - (2 << q.min(new))));
                        inc(&mut next, y ^ (1 << q) ^ (1 << new), sign * c);
                        ticks += 1;
                        assert!(ticks < 15000000);
                    }
                }
                r = next;
            }
            ax(&mut z, &r, 1);
        }
    }
    z
}
fn test(m: usize, is_g: bool, c: &[V], u: &[V], f: &Cover) -> Vec<i64> {
    if is_g {
        return c
            .iter()
            .map(|v| v.get(&m).copied().unwrap_or(0))
            .chain(std::iter::repeat_n(0, u.len()))
            .collect();
    }
    let mut out = vec![];
    for (h, x) in [(0, c), (1, u)] {
        let r = row(m, h, f);
        for v in x {
            out.push(
                r.iter()
                    .fold(0, |s, (i, n)| (s + v.get(i).copied().unwrap_or(0) * n) % P),
            )
        }
    }
    out
}
fn main() {
    let d = std::env::args().nth(1).unwrap();
    let f = cover();
    let log = std::fs::read_to_string("gd_qjoin.log").unwrap();
    for k in [2, 4] {
        let a = read(&format!(
            "{d}/{}.txt",
            if k == 2 { "gdmin" } else { "gdqs43" }
        ));
        let u = read(&format!("{d}/gdqa{k}.txt"));
        let sy = read(&format!("{d}/gdqs{k}4.txt"));
        let w = |mut v: W| {
            v = v.map(|x| -x);
            v[0] += 2 * k;
            v
        };
        audit(&a, w([3; 5]), 13);
        audit(&u, w(HIGH[1]), 9);
        audit(&sy, w([4; 5]), 12);
        let c: Vec<_> = u.iter().map(|x| apply(&apply(x, om), om)).collect();
        let mut q = Frame::default();
        for (i, v) in sy.iter().enumerate() {
            q.push(apply(v, |m| diff(m, 31, None)), i);
        }
        assert_eq!(q.0.len(), (k / 2) as usize);
        let mut p = vec![];
        let mut mat = vec![];
        let mut cases = vec![];
        for l in log
            .lines()
            .filter(|l| l.starts_with(&format!("k{k} ")) && l.contains("pivot"))
        {
            let b: Vec<_> = l.split_whitespace().collect();
            let m = b[2].parse::<usize>().unwrap();
            let j = b[4].parse::<usize>().unwrap();
            p.push(j);
            if b[1] == "G" {
                cases.push((m ^ (1 << 31), j))
            }
            mat.push(test(m, b[1] == "G", &a, &c, &f));
        }
        let sel: Vec<Vec<_>> = mat
            .iter()
            .map(|r| p.iter().map(|&j| r[j]).collect())
            .collect();
        let r = det(sel);
        println!("k{k} rank {} reverse det {r}", p.len());
        assert_eq!(r, if k == 2 { 310264698 } else { 154233814 });
        if k != 2 {
            continue;
        }
        let x = read(&format!("{d}/gd_h3_10.txt"));
        let short = read(&format!("{d}/gdshort1.txt"));
        let y = vec![apply(&short[0], om)];
        let mut z = vec![];
        for (m, b) in [(2147967259, true), (50602087, false), (75571495, false)] {
            let mut v = test(m, b, &x, &y, &f);
            v.extend([0; 7]);
            z.push(v);
        }
        let (word, n) = vector().mul[31]
            .iter()
            .find(|(x, _)| x >> 32 == 10)
            .copied()
            .unwrap();
        assert_eq!((word & MASK, n), (2, 2));
        let rows = |m: usize| {
            let mut v = x
                .iter()
                .map(|c| {
                    if m & 2 == 0 {
                        0
                    } else {
                        n * s(m & 1) * c.get(&(m ^ 2)).copied().unwrap_or(0) % P
                    }
                })
                .collect::<Vec<_>>();
            v.push(0);
            for &(_, j) in &cases {
                v.push(a[j].get(&(m | (1 << 31))).copied().unwrap_or(0))
            }
            v.remove(3);
            v
        };
        for v in &mut z {
            v.remove(3);
        }
        assert_eq!(cases.len(), 7);
        for &(m, _) in &cases {
            z.push(rows(m))
        }
        let mut ok = false;
        for m in std::iter::once(996186).chain(sy.iter().flat_map(|v| v.keys().copied())) {
            z.push(rows(m));
            let w = det(z.clone());
            if w != 0 {
                for r in &mut z[3..] {
                    r[..4].fill(0)
                }
                assert_eq!(det(z.clone()), 0);
                println!("border mask {m} joint eleven determinant {w}, zero transfer singular");
                ok = true;
                break;
            }
            z.pop();
        }
        assert!(ok)
    }
}

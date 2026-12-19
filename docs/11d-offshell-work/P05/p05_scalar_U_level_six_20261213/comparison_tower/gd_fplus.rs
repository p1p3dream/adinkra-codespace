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
fn main() {
    let tmp = std::env::args().nth(1).unwrap();
    let read_rows = |file: &str| std::fs::read_to_string(format!("{tmp}/{file}")).unwrap();
    let mut z = Frame::default();
    let mut col = vec![V::new(); 18];
    for (i, l) in read_rows("fr3_7.txt").lines().enumerate() {
        for (j, c) in l.split_whitespace().skip(1).enumerate() {
            inc(&mut col[j], i, c.parse().unwrap())
        }
    }
    for (i, x) in col.into_iter().enumerate() {
        z.push(x, i);
    }
    assert_eq!(z.0.len(), 17);
    let dual: Vec<V> = read_rows("gdfdec3.txt")
        .lines()
        .map(|l| {
            l.split_whitespace()
                .skip(1)
                .map(|x| {
                    let (a, b) = x.split_once(':').unwrap();
                    (a.parse().unwrap(), b.parse().unwrap())
                })
                .collect()
        })
        .collect();
    let mut t = vec![];
    for u in &dual {
        let mut p = u.clone();
        for _ in 0..3 {
            p = apply(&p, |m| {
                let mut x = V::new();
                for i in 0..16 {
                    let b = (1 << i) | (1 << (31 - i));
                    if m & b == b {
                        inc(
                            &mut x,
                            m ^ b,
                            s(i & 21) * s(m & ((1 << (31 - i)) - (2 << i))),
                        )
                    }
                }
                x
            })
        }
        t.push(p)
    }
    let a = read(&format!("{tmp}/gdshort3.txt"));
    for (i, x) in a.iter().enumerate() {
        let mut y = V::new();
        for (j, v) in t.iter().enumerate() {
            inc(&mut y, j, dot(x, v))
        }
        let r = z.project(y).0;
        println!("lifted short {i} residual {r:?}");
        if !r.is_empty() {
            break;
        }
    }
}

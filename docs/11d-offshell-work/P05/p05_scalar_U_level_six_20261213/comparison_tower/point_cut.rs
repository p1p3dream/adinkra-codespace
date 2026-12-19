// Real-conjugate pairs of pure lines, with sparse independence over a prime field.
use std::collections::BTreeMap as Map;
type V = [i64; 32];
const P: i64 = 65521;
fn unit(i: usize) -> V {
    let mut x = [0; 32];
    x[i] = 1;
    x
}
fn sign(i: usize) -> i64 {
    if i.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn gamma(j: usize, x: V) -> V {
    let mut y = [0; 32];
    for (i, a) in x.into_iter().enumerate() {
        if j == 10 {
            y[i] = sign(i) * a;
            continue;
        }
        let b = 1 << (j % 5);
        if (i & b == 0) == (j < 5) {
            y[i ^ b] = sign(i & (b - 1)) * a
        }
    }
    y
}
fn real(x: V) -> V {
    (0..5).rev().fold(x, |v, j| {
        let a = gamma(j, v);
        let b = gamma(5 + j, v);
        std::array::from_fn(|i| a[i] + b[i])
    })
}
fn pure(x: V) -> bool {
    // invariant form coefficient on a mask of degree k: (-1)^(k(k+1)/2)
    // times the sign for concatenating the mask with its complement.
    (0..11).all(|j| {
        let y = gamma(j, x);
        (0..32)
            .map(|i| x[i] * y[i ^ 31] * sign(i & 21))
            .sum::<i64>()
            == 0
    })
}
fn step(x: V, j: usize, s: i64) -> V {
    let a = gamma(j, gamma(10, x));
    std::array::from_fn(|i| x[i] + s * a[i])
}
fn inv(a: i64) -> i64 {
    let (mut x, mut y, mut n) = (1, a, P - 2);
    while n > 0 {
        if n % 2 == 1 {
            x = x * y % P
        }
        n /= 2;
        y = y * y % P
    }
    assert_eq!(x * a % P, 1);
    x
}
type Row = Map<usize, i64>;
fn reduce(x: V, b: &mut Map<usize, Row>) -> Option<usize> {
    let idx: Vec<_> = (0..32).filter(|&i| x[i] != 0).collect();
    let mut r = Row::new();
    for (a, &i) in idx.iter().enumerate() {
        for (d, &j) in idx.iter().enumerate().skip(a) {
            for &k in &idx[d..] {
                let z = (x[i] * x[j] * x[k]).rem_euclid(P);
                if z != 0 {
                    r.insert((i * 32 + j) * 32 + k, z);
                }
            }
        }
    }
    while let Some((&i, &a)) = r.first_key_value() {
        if let Some(p) = b.get(&i) {
            for (&j, &v) in p {
                let z = (r.get(&j).copied().unwrap_or(0) - v * a).rem_euclid(P);
                if z == 0 {
                    r.remove(&j);
                } else {
                    r.insert(j, z);
                }
            }
        } else {
            let u = inv(a);
            for x in r.values_mut() {
                *x = *x * u % P
            }
            b.insert(i, r);
            return Some(i);
        }
    }
    None
}
#[derive(Default)]
struct Table {
    lines: Vec<V>,
    b: Map<usize, Row>,
    tries: usize,
}
impl Table {
    fn take(&mut self, x: V) {
        if self.lines.len() == 5632 {
            return;
        }
        self.tries += 1;
        let y = real(x);
        assert_eq!(real(y), x);
        assert!(pure(x) && pure(y));
        if let Some(i) = reduce(x, &mut self.b) {
            if reduce(y, &mut self.b).is_some() {
                self.lines.extend([x, y]);
            } else {
                self.b.remove(&i);
            }
        }
    }
}
fn main() {
    let mut t = Table::default();
    for i in 0..16 {
        t.take(unit(i))
    }
    for i in 0..32 {
        for j in i + 1..32 {
            if (i ^ j as usize).count_ones() <= 3 {
                for s in [-1, 1] {
                    let mut x = unit(i);
                    x[j] = s;
                    t.take(x);
                }
                for k in j + 1..32usize {
                    if (i ^ k).count_ones() <= 3 && (j ^ k).count_ones() <= 3 {
                        let mut x = unit(i);
                        x[j] = 1;
                        x[k] = 1;
                        t.take(x)
                    }
                }
            }
        }
    }
    eprintln!("coordinate and compatible supports: {}", t.lines.len());
    let mut pos = 0;
    while pos < t.lines.len() && t.lines.len() < 5632 {
        let x = t.lines[pos];
        pos += 2;
        for j in 0..10 {
            for s in [1, -1] {
                t.take(step(x, j, s))
            }
        }
    }
    eprintln!(
        "paired root closure: {}, {} attempts",
        t.lines.len(),
        t.tries
    );
    let mut seed = 13579u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as usize
    };
    for _ in 0..500 {
        if t.lines.len() == 5632 {
            break;
        }
        let mut x = unit(0);
        x[7] = 1;
        for _ in 0..13 {
            x = step(x, next() % 10, 1 + (next() % 2) as i64)
        }
        t.take(x);
    }
    assert_eq!(t.lines.len(), 5632);
    assert_eq!(t.b.len(), 5632);
    eprintln!(
        "{} pairs, {} attempts, max amplitude {}",
        t.lines.len() / 2,
        t.tries,
        t.lines.iter().flatten().map(|&n| n.abs()).max().unwrap()
    );
    for x in t.lines {
        println!(
            "{}",
            x.iter()
                .map(|v| v.to_string())
                .collect::<Vec<_>>()
                .join("\t")
        )
    }
}

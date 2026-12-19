// Store all blades in Cl(9)/(volume-1), with the short representative.
use std::collections::BTreeMap;
type X = BTreeMap<(u16, u16), i128>;
fn s(a: u16, b: u16) -> i128 {
    let k: u32 = (0..9)
        .filter(|i| a & (1 << i) != 0)
        .map(|i| (b & ((1 << i) - 1)).count_ones())
        .sum();
    (-1i128).pow(k)
}
fn put(z: &mut X, a: u16, b: u16, n: i128) {
    let (v, t) = if b.count_ones() > 4 {
        (511 ^ b, s(b, 511))
    } else {
        (b, 1)
    };
    *z.entry((a, v)).or_default() += t * n;
}
fn dot(x: &X, y: &X) -> i128 {
    x.iter().map(|(k, v)| v * y.get(k).unwrap_or(&0)).sum()
}
fn poly(x: &X, r: u32, e: i128, sign: i128) -> X {
    let mut z = X::new();
    for (&(a, b), &n) in x {
        put(&mut z, a, b, n * (9 + i128::from(r * (9 - r)) - e));
        // each aux replacement j -> i contributes R(g_i g_j) times the exterior sign
        for i in 0..9 {
            for j in 0..9 {
                let (p, q) = (1 << i, 1 << j);
                if a & q != 0 && a & p == 0 {
                    put(
                        &mut z,
                        a ^ q ^ p,
                        b ^ p ^ q,
                        n * sign * s(q, a) * s(p, a ^ q) * s(b, p) * s(b ^ p, q),
                    );
                }
            }
        }
    }
    z.retain(|_, v| *v != 0);
    z
}
fn form(r: u32, m: u16, sign: i128) -> X {
    let mut x = X::new();
    for a in 0..512u16 {
        if a.count_ones() == r && a & m == a {
            put(&mut x, a, m ^ a, s(a, m ^ a))
        }
    }
    for &e in &[9, 18][..r as usize] {
        x = poly(&x, r, e, sign)
    }
    x
}
fn main() {
    let mut count = 0;
    for line in include_str!("ten_topfour.log")
        .lines()
        .filter(|l| l.starts_with("1920 "))
    {
        let a = line
            .split(|x: char| !x.is_ascii_digit())
            .filter(|x| !x.is_empty())
            .map(|x| x.parse::<i128>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(a.len(), 9);
        let r = if a[2] == 1 { 1 } else { 2 };
        let j = a[5] as u32;
        let mut ways = [0; 3];
        for m in (0..512u16).filter(|v| v.count_ones() == j) {
            let x = form(r, m, 1);
            let cas = if r == 1 { 18 } else { 25 };
            assert!(poly(&x, r, cas, 1).is_empty());
            assert!(!poly(&form(r, m, -1), r, cas, 1).is_empty());
            let d = dot(&x, &x);
            assert!(d > 0);
            for i in 0..9 {
                let p = 1 << i;
                let mut y = X::new();
                for (&(a, b), &n) in &x {
                    put(&mut y, a, b ^ p, n * s(p, b))
                }
                assert_eq!(dot(&y, &y), d);
                let mut t = m ^ p;
                if t.count_ones() == 5 {
                    t ^= 511
                }
                let z = form(r, t, 1);
                let v = if z.is_empty() {
                    0
                } else {
                    let k = dot(&y, &z);
                    let den = dot(&z, &z) * d;
                    assert_eq!((2520 * 1920 * k * k) % den, 0);
                    2520 * 1920 * k * k / den
                };
                ways[usize::from(m & p == 0)] += v;
                ways[2] += 2520 * 1920 - v;
                count += 1;
            }
        }
        let ways = ways.map(|w| {
            assert_eq!(w % 2520, 0);
            w / 2520
        });
        assert_eq!(ways, a[6..]);
        println!("r {r} j {j}: {ways:?}");
    }
    assert_eq!(count, 9 * (255 + 246));
    println!("{count} gamma products; sign mutations rejected");
}

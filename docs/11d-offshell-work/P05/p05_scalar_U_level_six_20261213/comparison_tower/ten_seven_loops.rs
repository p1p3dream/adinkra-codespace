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
    for &e in &[9, 18, 25, 30][..r as usize] {
        x = poly(&x, r, e, sign)
    }
    x
}

fn main() {
    // T_r has Casimir 9 + r*(10-r). Use one unit blade by signed permutations.
    for r in 3..=4u32 {
        let cas = 9 + i128::from(r * (10 - r));
        let mut back = 0;
        for j in r..=4 {
            let m = (1u16 << j) - 1;
            let dim = if j == 4 { 126 } else { 84 };
            let g = i128::from(j * (9 - j));
            let h = g + 10;
            let next = if j == 4 { g } else { 20 };
            let total = 1920 * dim * 9;
            let target = 1920 * dim * (5 * g + 4 * (9 + cas));
            let fwd =
                (h * total - target - (h - i128::from((j - 1) * (10 - j))) * back) / (h - next);
            let expected = [back, fwd, total - back - fwd];
            assert!(expected[1] > 0 && expected[2] > 0);
            let x = form(r, m, 1);
            let d = dot(&x, &x);
            assert!(d > 0 && poly(&x, r, cas, 1).is_empty());
            assert!(!poly(&form(r, m, -1), r, cas, 1).is_empty());
            let mut ways = [0i128; 3];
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
                let value = if z.is_empty() {
                    0
                } else {
                    let k = dot(&y, &z);
                    let den = dot(&z, &z) * d;
                    let num = k * k * dim * 1920 * 2520;
                    assert_eq!(num % den, 0);
                    num / den
                };
                ways[usize::from(m & p == 0)] += value;
                ways[2] += 2520 * 1920 * dim - value;
            }
            assert_eq!(ways, expected.map(|x| x * 2520));
            assert_eq!(
                back * i128::from((j - 1) * (10 - j)) + fwd * next + expected[2] * h,
                target
            );
            println!("T{r} G{j} 1920*(back,forward or self,hook) {expected:?}; nine axes verified; reversed cross term rejected");
            back = fwd;
        }
    }
}

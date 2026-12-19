// active a_i followed by radical r_i. Append a_i r_i, omitting the common phase.
fn step(a: u32, r: u32, i: u32) -> Option<(u32, u32, i64)> {
    if r >> i & 1 != 0 {
        return None;
    }
    let crosses = r.count_ones() + (a >> (i + 1)).count_ones() + (r >> (i + 1)).count_ones();
    Some((a ^ (1 << i), r | (1 << i), (-1i64).pow(crosses)))
}
fn main() {
    let mut f = 1i64;
    let mut path = vec![0i64; 65536];
    path[0] = 1;
    for a in 0u32..65536 {
        if a > 0 {
            for i in 0..16 {
                if a >> i & 1 != 0 {
                    let z = a ^ (1 << i);
                    let (x, y, t) = step(z, z, i).unwrap();
                    assert_eq!((x, y), (a, a));
                    path[a as usize] += path[z as usize] * t;
                }
            }
        }
        let k = a.count_ones();
        assert_eq!(
            path[a as usize],
            (1..=i64::from(k)).product::<i64>() * (-1i64).pow(k * (k.saturating_sub(1)) / 2)
        );
    }
    for d in 1..=16 {
        f *= i64::from(d);
        let mut hit = vec![false; 65536];
        for b in 0..65536u32 {
            let (mut a, mut r, mut t) = (b, 0, 1);
            for i in 0..d {
                let (x, y, z) = step(a, r, i).unwrap();
                a = x;
                r = y;
                t *= z;
            }
            assert_eq!(r, (1 << d) - 1);
            assert_eq!(a, b ^ r);
            assert!(!hit[a as usize]);
            hit[a as usize] = true;
            assert_eq!(
                t * f,
                path[r as usize] * (-1i64).pow((0..d).map(|i| (b >> (i + 1)).count_ones()).sum())
            );
        }
        assert!(hit.iter().all(|x| *x));
    }
    println!(
        "All 65536 radical masks, all 16 positive degrees, 65536 active pivots per degree; 16!={f}"
    );
    let mut hi = [0; 17];
    for m in 0u32..65536 {
        let h = (m & 255).count_ones() as i32 - (m >> 8).count_ones() as i32;
        hi[(h + 8) as usize] += 1;
    }
    assert_eq!((hi[0], hi[16]), (1, 1));
    let mut window = vec![];
    for e in 0..65 {
        if e - 16 >= 0 && e + 16 <= 32 {
            window.push(e)
        }
    }
    assert_eq!(window, [16]);
    window.retain(|&d| d - 16 > 0);
    assert!(window.is_empty());
    println!("half-spin face endpoints ±8, central level supplies ±8, generic product ±16. Full shifts [16], after bottom injection none.");
}

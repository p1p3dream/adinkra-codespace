#![allow(dead_code)]
include!("nucleus.inc");
// Direct row construction in the 1820-word basis with no group decomposition.
fn main() {
    let (_, om, _) = seed();
    let masks: Vec<_> = (0u32..65536).filter(|x| x.count_ones() == 4).collect();
    let mut piv = Fmap::<u32, Vec<(u32, i64)>>::new();
    let mut gram = vec![];
    let p = 32003;
    for &m in &masks {
        let mut row = Form::new();
        for &n in &masks {
            if m & n != 0 {
                continue;
            }
            if let Some(&t) = om.get(&(n | m)) {
                let mut z = t;
                for j in 0..16 {
                    if n >> j & 1 != 0 {
                        z *= (-1i64).pow((m >> (1 + j)).count_ones());
                    }
                }
                row.insert(n, z);
            }
        }
        gram.push(row.len());
        while let Some((k, z)) = row.pop_last() {
            let z = z.rem_euclid(p);
            if z == 0 {
                continue;
            }
            if let Some(v) = piv.get(&k) {
                for &(j, t) in v {
                    *row.entry(j).or_default() -= t * z;
                }
            } else {
                let mut x = z;
                let mut n = p - 2;
                let mut a = 1;
                while n > 0 {
                    if n % 2 == 1 {
                        a = a * x % p
                    }
                    x = x * x % p;
                    n /= 2;
                }
                assert_eq!(a * z % p, 1);
                piv.insert(
                    k,
                    row.into_iter()
                        .filter(|&(_, t)| t % p != 0)
                        .map(|(j, t)| (j, t % p * a % p))
                        .collect(),
                );
                break;
            }
        }
    }
    println!(
        "direct middle rank {}/1820 mod {p}, nonzeros {}",
        piv.len(),
        gram.iter().sum::<usize>()
    );
    assert_eq!(piv.len(), 1820);
    let mut w = Fmap::new();
    for x in 0u32..65536 {
        let h = (x & 255).count_ones() as i32 - (x >> 8).count_ones() as i32;
        *w.entry(h).or_insert(0) += 1;
        for r in [2, -2, 0, 0, 0, 0, 0, 0, 0, 0] {
            for s in [-1, 1] {
                *w.entry(h + r + s).or_insert(0) += 32;
            }
        }
    }
    assert_eq!(w.values().sum::<i32>(), 641 * 65536);
    let mut d = 0;
    for i in (8..=11).rev() {
        d = w[&i] - d;
        println!("height {i}, fibre {}, exact outgoing rank {d}", w[&i]);
    }
    let cycles = 16 * masks.iter().filter(|&&m| m & 1 == 0).count() as i32;
    println!(
        "mandatory closed {cycles}, capacity {d}, excess {}",
        cycles - d
    );
    assert_eq!(cycles - d, 2959);
}

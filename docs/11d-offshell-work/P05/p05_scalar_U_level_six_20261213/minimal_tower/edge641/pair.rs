#![allow(dead_code)]
include!("four.inc");
fn main() {
    let (gs, om, _) = seed();
    let stab: Vec<_> = group(&gs).into_iter().filter(|&g| im(g, 0) == 0).collect();
    let keys = (0..16)
        .map(|j| (weight(&stab, 0, j), j))
        .collect::<Fmap<_, _>>();
    assert_eq!(keys.len(), 16);
    let words = (0u32..65536)
        .filter(|x| x.count_ones() == 4)
        .collect::<Vec<_>>();
    let mut pos = vec![0; 65536];
    let ch = weight(&stab, 0, 0);
    let slot = words
        .iter()
        .enumerate()
        .map(|(i, &m)| {
            pos[m as usize] = i;
            keys[&(weight(&stab, m, 0))]
        })
        .collect::<Vec<_>>();
    for (&w, &j) in words.iter().zip(&slot) {
        assert_eq!(weight(&stab, w, j), ch);
    }
    let n = words.len();
    let mut rows = vec![vec![0i64; n]; 2 * n];
    let mut num = [0; 2];
    for mask in (0u32..512).filter(|m| [0, 1, 3, 4].contains(&m.count_ones())) {
        let g = prod(&gs, mask);
        let f = if mask == 0 { om.clone() } else { act(g, &om) };
        let k = (mask.count_ones() != 3) as usize;
        let factor = if mask == 0 {
            8
        } else if k == 1 {
            -1
        } else {
            1
        };
        for (&m, &z) in &f {
            let mut a = m;
            while a != 0 {
                if a.count_ones() == 4 {
                    let b = m ^ a;
                    let i = pos[a as usize];
                    let j = pos[b as usize];
                    assert_eq!(im(g, slot[i]), slot[j]);
                    let mut s = factor * sg(g, slot[i]);
                    for bit in 0..16 {
                        if b >> bit & 1 != 0 {
                            s *= sign(a, bit);
                        }
                    }
                    rows[i + n * k][j] += s * z;
                    num[k] += 1;
                }
                a = (a - 1) & m;
            }
        }
    }
    println!("counts {num:?}");
    for k in 0..=1 {
        for i in 0..n {
            for j in 0..n {
                assert_eq!(rows[i + k * n][j], rows[j + k * n][i] * (2 * k as i64 - 1));
            }
        }
    }
    let p = 65521;
    let mut piv = vec![None::<Vec<i64>>; n];
    let mut count = 0;
    for (i, mut r) in rows.into_iter().enumerate() {
        for j in 0..n {
            let t = r[j] % p;
            if t == 0 {
                continue;
            }
            if let Some(v) = &piv[j] {
                for (x, &y) in r[j + 1..].iter_mut().zip(&v[j + 1..]) {
                    *x -= t * y;
                }
            } else {
                let mut e = p - 2;
                let mut u = 1;
                let mut b = t;
                while e > 0 {
                    if e % 2 == 1 {
                        u = u * b % p;
                    }
                    e /= 2;
                    b = b * b % p;
                }
                assert_eq!((u * t).rem_euclid(p), 1);
                for x in &mut r[j..] {
                    *x = (*x % p) * u % p;
                }
                piv[j] = Some(r);
                count += 1;
                break;
            }
        }
        if (i + 1) % n == 0 {
            println!(
                "rank after {}: {} x16={}  loss {}",
                (i + 1) / n,
                count,
                16 * count,
                (1820 - count) * 16
            );
        }
    }
}

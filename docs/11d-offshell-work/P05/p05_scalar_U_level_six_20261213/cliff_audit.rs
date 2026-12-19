#[allow(dead_code)]
mod alt {
    include!("audit.rs");
    fn highest() -> Vec<u64> {
        let mut out = vec![];
        let mut sum = 0;
        let s: Vec<u8> = (0..32u8).filter(|j| j.count_ones() % 2 == 0).collect();
        'm: for m in 0..1u64 << 16 {
            let mut t = [0; 5];
            for (i, &j) in s.iter().enumerate() {
                if m >> i & 1 == 0 {
                    continue;
                }
                t = change(t, w(j), 1);
                for d in 0..4 {
                    let l = if j >> d & 3 == 2 {
                        j - (1 << d)
                    } else if d == 3 && j < 8 {
                        j + 24
                    } else {
                        continue;
                    };
                    if m >> s.iter().position(|&k| k == l).unwrap() & 1 == 0 {
                        continue 'm;
                    }
                }
            }
            let prod = |a: W| {
                let mut r = 1i128;
                for j in 0..5 {
                    for k in j + 1..5 {
                        r *= (a[j] as i128).pow(2) - (a[k] as i128).pow(2)
                    }
                }
                r
            };
            let rho = [8, 6, 4, 2, 0];
            sum += prod(change(rho, t, 1)) / prod(rho);
            out.push(m);
        }
        assert_eq!((out.len(), sum), (27, 65536));
        out
    }
    fn gram(i: u32) -> i64 {
        if (i >> 1 ^ i >> 3) & 1 == 0 {
            1
        } else {
            -1
        }
    }
    fn gamma(i: u32, x: u64) -> (u64, i64) {
        let up = i.count_ones() % 2 == 0;
        let j = (if up { i } else { 31 - i }) / 2;
        if (x >> j & 1 == 1) == up {
            return (x, 0);
        }
        let k = if (x & ((1 << j) - 1)).count_ones() % 2 == 1 {
            -1
        } else {
            1
        };
        (x ^ (1 << j), if up { k } else { 2 * k * gram(i) })
    }
    // gamma_i * c(w) = c(i wedge w) + c(interior_i w)
    fn chevy(m: u64, x: u64) -> (u64, i64) {
        if m == 0 {
            return (x, 1);
        }
        let i = m.trailing_zeros();
        let m = m ^ (1 << i);
        let (y, c) = chevy(m, x);
        let (mut z, d) = gamma(i, y);
        let mut r = c * d;
        if m >> (31 - i) & 1 != 0 {
            let (u, k) = chevy(m ^ (1 << (31 - i)), x);
            if r != 0 && k != 0 {
                assert_eq!(u, z)
            }
            if r == 0 {
                z = u
            }
            r += if m.count_ones() % 2 == 1 { -1 } else { 1 } * gram(i) * k;
        }
        (z, r)
    }
    fn verify_cliff() {
        for i in 0..32 {
            for j in 0..32 {
                for x in [0, 65535, 42565, 23970] {
                    let (y, a) = gamma(i, x);
                    let (z, b) = gamma(j, y);
                    let (u, c) = gamma(j, x);
                    let (v, d) = gamma(i, u);
                    if a * b * c * d != 0 {
                        assert_eq!(z, v)
                    }
                    if i + j == 31 {
                        assert_eq!(a * b + c * d, 2 * gram(i));
                        assert_eq!(if a * b == 0 { v } else { z }, x)
                    } else {
                        assert_eq!(a * b + c * d, 0)
                    }
                }
            }
        }
        for i in 0..32 {
            for j in 0..32 {
                for d in 0..5 {
                    let raise = |s: u32| {
                        if d < 4 && s >> d & 3 == 2 {
                            Some(s - (1 << d))
                        } else if d == 4 && s < 8 {
                            Some(s + 24)
                        } else {
                            None
                        }
                    };
                    let pair = |x: u32, y: u32| if x + y == 31 { gram(x) } else { 0 };
                    assert_eq!(
                        raise(i).map_or(0, |t| pair(t, j)) + raise(j).map_or(0, |t| pair(i, t)),
                        0
                    );
                }
            }
        }
    }
    fn step(v: &Col, d: u8, p: i64) -> Col {
        let mut z = Col::new();
        for (&m, &k) in v {
            for s in 0..32u8 {
                if m >> s & 1 == 0 {
                    continue;
                }
                let t = if d == 4 && s >= 16 {
                    s - 16
                } else if d < 4 && s >> d & 3 == 1 {
                    s + (1 << d)
                } else {
                    continue;
                };
                if m >> t & 1 != 0 {
                    continue;
                }
                let parity = (s.min(t) + 1..s.max(t))
                    .filter(|&j| m >> j & 1 == 1)
                    .count()
                    % 2;
                let r = z.entry(m ^ (1 << s) ^ (1 << t)).or_insert(0);
                *r = (*r + if parity == 1 { -k } else { k }).rem_euclid(p);
            }
        }
        z.retain(|_, r| *r != 0);
        z
    }
    pub fn run() {
        verify_cliff();
        let xs = highest();
        for p in [65537, 65521] {
            let mut piv = Map::<u64, Col>::new();
            let mut count = 0;
            let mut seed = 138 + p as u64;
            let h = high(6, [4, 4, 2, 2, 2], p);
            assert_eq!(h.len(), 2);
            'pass: for _ in 0..64 {
                let mut v = h.clone();
                for _ in 0..60 {
                    count += 1;
                    let mut rows = Map::<u64, Col>::new();
                    for (a, v) in v.iter().enumerate() {
                        for (&m, &k) in v {
                            for (b, &x) in xs.iter().enumerate() {
                                let (y, c) = chevy(m, x);
                                if c != 0 {
                                    let r = rows
                                        .entry(y)
                                        .or_default()
                                        .entry((a * 27 + b) as u64)
                                        .or_default();
                                    *r = (*r + c * k).rem_euclid(p);
                                }
                            }
                        }
                    }
                    for mut row in rows.into_values() {
                        row.retain(|_, r| *r != 0);
                        while let Some((&j, &r)) = row.last_key_value() {
                            if let Some(b) = piv.get(&j) {
                                add(&mut row, b, -r, p)
                            } else {
                                let c = inv(r, p);
                                for t in row.values_mut() {
                                    *t = *t * c % p
                                }
                                piv.insert(j, row);
                                break;
                            }
                        }
                    }
                    if piv.len() == 54 {
                        break 'pass;
                    }
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    let mut opts: Vec<_> = (0..5).collect();
                    let mut found = false;
                    while !opts.is_empty() {
                        let d = opts.swap_remove((seed >> 19) as usize % opts.len());
                        let q: Vec<_> = v.iter().map(|b| step(b, d, p)).collect();
                        if !q[0].is_empty() {
                            v = q;
                            found = true;
                            break;
                        }
                    }
                    if !found {
                        break;
                    }
                }
            }
            println!("p {p}: joint rank {}/54 via {count} lowering pairs; D5 symmetric symbol and Clifford signs checked",piv.len());
            assert_eq!(piv.len(), 54);
        }
    }
}
fn main() {
    alt::run()
}

// Exact exterior signs. Labels are five-bit spin masks. Among the theta
// letters used below, put pairs first and the common 16-letter core last.
use std::collections::BTreeMap;
type Form = BTreeMap<(u32, u32, u32), i64>;
fn sign(n: u32) -> i64 {
    if n % 2 == 0 {
        1
    } else {
        -1
    }
}
fn bit(i: u32) -> u32 {
    1 << i
}
fn pairs() -> Vec<u32> {
    (0u32..32).filter(|i| i.count_ones() == 2).collect()
}
fn eps(i: u32, j: u32) -> i64 {
    assert_eq!(i & j, 0);
    sign(
        (0..5)
            .filter(|&k| i & bit(k) != 0)
            .map(|k| (j & (bit(k) - 1)).count_ones())
            .sum(),
    )
}
fn change(f: &mut Form, a: u32, b: u32, theta: u32, x: i64) {
    let key = (a.min(b), a.max(b), theta);
    let y = f.get(&key).copied().unwrap_or(0) + x;
    if y == 0 {
        f.remove(&key);
    } else {
        f.insert(key, y);
    }
}
// Reduce z_ab z_cd on each four-element set by its one Plucker relation.
fn straight(mut f: Form) -> Form {
    for missing in 0..5 {
        let q = 31 ^ bit(missing);
        let p: Vec<_> = pairs()
            .into_iter()
            .filter(|&a| a & q == a && a < (a ^ q))
            .collect();
        assert_eq!(p.len(), 3);
        let u = p[0];
        let v = q ^ u;
        for ((a, b, m), x) in f.clone() {
            if (a, b) == (u, v) {
                for &z in &p {
                    change(&mut f, z, q ^ z, m, -x * eps(u, v) * eps(z, q ^ z));
                }
            }
        }
    }
    f
}
// p=parity vector, or its variation gamma=annihilation in mode 0.
// Pairing on spin masks is reversed exterior order times degree sign.
fn wedge(s: u32, axis: bool) -> Option<(u32, i64)> {
    let d = s.count_ones();
    let c = sign(d * (d + 1) / 2) * eps(s, 31 ^ s);
    if axis {
        Some((31 ^ s, -c * sign(5 - d)))
    } else if s & 1 == 0 {
        Some((30 ^ s, -c))
    } else {
        None
    }
}
fn witness(bad: bool) -> Vec<(u32, u32, i64)> {
    let mut v = vec![];
    for a in pairs() {
        if a & 1 != 0 {
            continue;
        }
        let i = a & a.wrapping_neg();
        let j = a ^ i;
        let m = bit(1 | i) | bit(1 | j);
        v.push((
            30 ^ a,
            m,
            eps(a, 30 ^ a) * if bad && a == 6 { -1 } else { 1 },
        ));
    }
    v
}
fn d0(v: &[(u32, u32, i64)]) -> Form {
    let mut f = Form::new();
    for &(z, m, x) in v {
        for a in pairs() {
            if m & bit(a) != 0 {
                change(
                    &mut f,
                    z,
                    a,
                    m ^ bit(a),
                    x * sign((m & (bit(a) - 1)).count_ones()),
                );
            }
        }
    }
    f
}
fn jet(v: &[(u32, u32, i64)], axis: bool, omit: bool) -> Form {
    let mut f = Form::new();
    for &(z, m, x) in v {
        for a in 0u32..32 {
            if a.count_ones() > 2 {
                continue;
            } // cubic weight sum 9, target max 8
            if let Some((b, y)) = wedge(a, axis) {
                if b.count_ones() >= 3 || m & bit(b) != 0 {
                    continue;
                }
                assert_eq!((a.count_ones(), b.count_ones()), (2, 2));
                assert_eq!(y, eps(a, b));
                if omit && a == 6 {
                    continue;
                }
                change(
                    &mut f,
                    z,
                    a,
                    m | bit(b),
                    x * y * sign((m & (bit(b) - 1)).count_ones()),
                );
            }
        }
    }
    f
}
fn proj(a: u32) -> u32 {
    match a {
        3 | 20 => 1,
        5 | 10 => 2,
        6 | 24 => 4,
        _ => 0,
    }
}
fn phi(a: u32, b: u32) -> i64 {
    i64::from(matches!((proj(a), proj(b)), (1, 2) | (2, 1) | (4, 4)))
}
fn read(f: &Form) -> i64 {
    let mut r = 0;
    for (&(a, b, m), &x) in f {
        let mut t = 0;
        let mut s = 1;
        for i in pairs() {
            if m & bit(i) != 0 {
                let j = proj(i);
                if j == 0 || j & t != 0 {
                    s = 0;
                    break;
                }
                s *= sign((t & !(j - 1)).count_ones());
                t |= j;
            }
        }
        if t == 7 {
            r += x * s * phi(a, b);
        }
    }
    r
}
fn dim(w: [i128; 5]) -> i128 {
    let rho = [8, 6, 4, 2, 0];
    let y: [i128; 5] = std::array::from_fn(|i| rho[i] + w[i]);
    let (mut a, mut b) = (1, 1);
    for i in 0..5 {
        for j in i + 1..5 {
            a *= y[i] * y[i] - y[j] * y[j];
            b *= rho[i] * rho[i] - rho[j] * rho[j];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn main() {
    let mut grades: Vec<_> = (0u32..32).map(|s| 2 * s.count_ones() as i32 - 5).collect();
    grades.sort_by(|a, b| b.cmp(a));
    let max = |n| grades[..n].iter().sum::<i32>();
    assert_eq!((max(16), max(18), max(19), max(20)), (30, 28, 27, 26));
    let k = witness(false);
    assert_eq!(k.len(), 6);
    let f = d0(&k);
    assert_eq!(f.len(), 12);
    assert!(straight(f).is_empty());
    assert!(jet(&k, true, false).is_empty());
    assert!(!straight(d0(&witness(true))).is_empty());
    println!("6 terms; 12 contractions vanish modulo Plucker; parity-axis wedge zero; wrong sign rejected");
    for j in 0..5 {
        let q = 31 ^ bit(j);
        let sum: i64 = pairs()
            .into_iter()
            .filter(|&a| a & q == a)
            .map(|a| eps(a, q ^ a) * phi(a, q ^ a))
            .sum();
        assert_eq!(sum, 0);
    }
    let jet0 = jet(&k, false, false);
    let ans = read(&jet0);
    assert_eq!(ans, 2);
    assert_eq!(read(&straight(jet0)), ans);
    assert_eq!(read(&jet(&k, false, true)), 1);
    let ps = pairs();
    let mut n = 0;
    let mut wt = 0;
    for z in pairs() {
        for h in 0u32..1024 {
            if h.count_ones() != 4 {
                continue;
            }
            let mut t = 0;
            let mut w = [3; 5]; // core +6, cubic x +1, four pairs -4, plus z contributions below
            for j in 0..5 {
                if z & bit(j) != 0 {
                    w[j as usize] += 2
                }
            }
            for (i, &a) in ps.iter().enumerate() {
                if h & bit(i as u32) != 0 {
                    t |= bit(a);
                    for j in 0..5 {
                        if a & bit(j) != 0 {
                            w[j as usize] += 2
                        }
                    }
                }
            }
            let c = d0(&[(z, t, 1)]);
            assert_eq!(read(&c), 0);
            n += 1;
            wt += usize::from(w == [7; 5]);
        }
    }
    assert_eq!((n, wt), (2100, 70));
    println!("5 Plucker tests; {n} possible correction columns ({wt} at target weight) annihilated; jet {ans}, omitted term 1");
    let dims = [[9, 7, 7, 7, 7], [11, 7, 7, 7, 5]].map(dim);
    assert_eq!(dims, [514800, 6209280]);
    println!("D5 possible Weyl dimensions {dims:?}");
}

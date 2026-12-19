// Read-only handoff: signed numerator and unsigned SU(2)^5 expansion.
// All D5 and B5 character coordinates doubled except degree and row totals.
use std::collections::BTreeMap;
type W = [i64; 5];
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn nums(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn choose(n: i64, k: i64) -> i64 {
    if n < k {
        return 0;
    }
    (1..=k).fold(1, |v, i| v * (n + 1 - i) / i)
}
fn main() {
    let saved = include_str!("ten_pairorient.log");
    let p = nums(saved.lines().next().unwrap().split_once(": ").unwrap().1);
    assert_eq!(p.len(), 8);
    let moment: Vec<i64> = (0..4u32)
        .map(|k| {
            p.iter()
                .enumerate()
                .map(|(i, a)| (-1i64).pow(i as u32) * (i as i64).pow(k) * a)
                .sum()
        })
        .collect();
    let m = &moment;
    let coeff = [
        m[0],
        6 * m[0] - 3 * m[1],
        11 * m[0] - 12 * m[1] + 3 * m[2],
        6 * m[0] - 11 * m[1] + 6 * m[2] - m[3],
    ];
    println!("moments {moment:?} cubic x6 {coeff:?}");
    let mut sizes = BTreeMap::new();
    let mut strings = 0;
    for line in include_str!("ten_pairboxes.log")
        .lines()
        .filter(|s| s.starts_with("q0 ["))
    {
        let a = nums(&line[3..]);
        assert_eq!(a.len(), 6);
        assert!(a[..5].windows(2).all(|v| v[0] <= v[1]));
        let mut perms = 1;
        for i in 0..5 {
            assert_eq!(a[i] % 2, 0);
            perms = perms * (i + 1) as i64 / a[..=i].iter().filter(|&&v| v == a[i]).count() as i64;
        }
        strings += perms;
        *sizes.entry(a[..5].iter().sum::<i64>() / 2).or_insert(0) += perms * a[5];
    }
    assert_eq!(strings, 282);
    assert_eq!(sizes.keys().next_back(), Some(&7));
    println!("F0 ordered {strings} S+harmonic labels by degree {sizes:?}");
    // Construct Lambda* eleven restricted to D, tensor 1+ten+Sym^2 ten.
    let mut ten = vec![];
    for j in 0..5 {
        for s in [-2, 2] {
            let mut a = [0; 5];
            a[j] = s;
            ten.push(a)
        }
    }
    let mut factor = ten.clone();
    factor.push([0; 5]);
    for i in 0..10 {
        for j in i..10 {
            factor.push(add(ten[i], ten[j]))
        }
    }
    assert_eq!(factor.len(), 66);
    let mut weights = BTreeMap::new();
    for s in 0..1024 {
        let mut x = [0; 5];
        for i in 0..10 {
            if s >> i & 1 == 1 {
                x = add(x, ten[i])
            }
        }
        for &y in &factor {
            *weights.entry(add(x, y)).or_insert(0i64) += 2;
        }
    }
    assert_eq!(weights.values().sum::<i64>(), 2048 * 66);
    let rho = [8, 6, 4, 2, 0];
    for sign in [1, -1] {
        let endpoint = [17, 1, 1, 1, sign]; // n=8, leading coordinate stays largest thereafter
        let mut out = BTreeMap::new();
        for (&w, &mut_c) in &weights {
            let mut c = mut_c;
            assert!(w.iter().all(|a| a.abs() <= 6));
            let t = add(add(endpoint, rho), w);
            let mut a = t.map(i64::abs);
            assert!(t[0] > *a[1..].iter().max().unwrap());
            for i in 0..5 {
                for j in 0..i {
                    if a[j] < a[i] {
                        c = -c
                    } else if a[j] == a[i] {
                        c = 0
                    }
                }
            }
            a.sort();
            a.reverse();
            if t.iter().product::<i64>() < 0 {
                a[4] *= -1
            }
            *out.entry(add(a, rho.map(|x| -x))).or_insert(0i64) += c;
        }
        out.retain(|_, v| *v != 0);
        assert!(out
            .iter()
            .all(|(a, n)| *n > 0 && a[1] <= 7 && (a[0] - 17).abs() <= 6));
        assert_eq!((out.len(), out.values().sum::<i64>()), (127, 4272));
        println!(
            "endpoint sign {sign} neighbors {} coeff sum {} max {} self {}",
            out.len(),
            out.values().sum::<i64>(),
            out.values().max().unwrap(),
            out[&endpoint]
        );
    }
    let evals: i64 = (4..=9)
        .map(|j| choose(10 + j, 10) - choose(10 + j - 8, 10))
        .sum();
    // Product of the 15 denominator pairings meeting the first two coordinates
    let r = [9i64, 7, 5, 3, 1];
    let mut den = r[0] * r[1];
    for i in 0..2 {
        for j in i + 1..5 {
            den *= if j == 1 {
                r[i] + r[j]
            } else {
                r[i] * r[i] - r[j] * r[j]
            };
        }
    }
    println!(
        "jet tests {evals} dimension factor {} B5 denominator times 2^15 {den}",
        evals * 6
    );
    let constant = 14 + 63 * 4272;
    println!("multiplicity bound divisor {constant}");
    for n in [8, 16, 32, 64, 128, 256, 1024] {
        let d = coeff.iter().fold(0, |x, a| x * n + a) / 6;
        assert_eq!(
            d,
            p.iter()
                .enumerate()
                .map(|(j, v)| v * (-1i64).pow(j as u32) * choose(n + 3 - j as i64, 3))
                .sum::<i64>()
        );
        println!(
            "n {n} abs {d} bad max at least {}",
            (d + constant - 1) / constant
        );
    }
}

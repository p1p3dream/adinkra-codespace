// Elementary character, direction and sign controls. All weights doubled.
use std::collections::{BTreeMap, BTreeSet};
type D = [i64; 5];
fn dim(d: D) -> i128 {
    let rho = [8, 6, 4, 2, 0];
    let y: D = std::array::from_fn(|i| d[i] + rho[i]);
    let (mut a, mut b) = (1i128, 1i128);
    for i in 0..5 {
        for j in i + 1..5 {
            a *= i128::from(y[i].pow(2) - y[j].pow(2));
            b *= i128::from(rho[i].pow(2) - rho[j].pow(2));
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn branch(x: D) -> Vec<D> {
    let mut ws = vec![];
    for a in (x[1]..=x[0]).step_by(2) {
        for b in (x[2]..=x[1]).step_by(2) {
            for c in (x[3]..=x[2]).step_by(2) {
                for d in (x[4]..=x[3]).step_by(2) {
                    for e in (-x[4]..=x[4]).step_by(2) {
                        ws.push([a, b, c, d, e])
                    }
                }
            }
        }
    }
    ws
}
fn bott(a: i64, b: i64) -> i64 {
    let y = [a + b + 8, a + b + 6, a + b + 4, a + b + 2, a - b];
    let mut n = 0;
    for i in 0..5 {
        for j in i + 1..5 {
            for x in [y[i] - y[j], y[i] + y[j]] {
                if x == 0 {
                    return -1;
                }
                if x < 0 {
                    n += 1
                }
            }
        }
    }
    n
}
fn main() {
    let mut all = BTreeSet::new();
    for (x, d) in [
        ([4, 4, 0, 0, 0], 1144),
        ([4, 4, 2, 2, 2], 17160),
        ([4, 4, 4, 4, 4], 28314),
    ] {
        let us = branch(x);
        let mut sum = 0;
        for &u in &us {
            assert!(all.insert(u));
            sum += dim(u)
        }
        assert_eq!(sum, d);
        println!(
            "{d}: {:?}",
            us.iter().map(|&u| (u, dim(u))).collect::<Vec<_>>()
        );
    }
    assert_eq!(all.len(), 14);
    assert_eq!(
        branch([8, 0, 0, 0, 0]),
        (0..=4).map(|a| [2 * a, 0, 0, 0, 0]).collect::<Vec<_>>()
    );
    // The D4 multiplicity of the trivial in exterior square of both half spins:
    // alternate the doubled rho shift against actual weights.
    let spin: Vec<[i32; 4]> = (0..16)
        .map(|m| std::array::from_fn(|i| 1 - 2 * ((m >> i) & 1)))
        .collect();
    let mut mult = BTreeMap::<[i32; 4], i32>::new();
    for i in 0..16 {
        for j in 0..i {
            *mult
                .entry(std::array::from_fn(|k| spin[i][k] + spin[j][k]))
                .or_default() += 1;
        }
    }
    let mut singlet = 0;
    let mut order = 0;
    for n in 0..256 {
        let p: [usize; 4] = std::array::from_fn(|i| (n >> (2 * i)) & 3usize);
        if p.into_iter().collect::<BTreeSet<_>>().len() != 4 {
            continue;
        }
        let mut sign = 1;
        for i in 0..4 {
            for j in 0..i {
                if p[i] < p[j] {
                    sign = -sign
                }
            }
        }
        for mask in 0u32..16 {
            if mask.count_ones() % 2 != 0 {
                continue;
            }
            let rho = [6, 4, 2, 0];
            let h = std::array::from_fn(|i| {
                rho[i] - (if mask >> i & 1 == 0 { 1 } else { -1 }) * rho[p[i]]
            });
            order += 1;
            singlet += sign * mult.get(&h).copied().unwrap_or(0);
        }
    }
    assert_eq!((order, singlet), (192, 0));
    println!(
        "boost 3: {} zero weights but {singlet} singlets; 192 Weyl terms",
        mult[&[0; 4]]
    );
    for b in 0..=2 {
        for a in -b - 7..0 {
            assert_eq!(bott(a, b), -1)
        }
        assert_eq!(bott(0, b), 0);
        assert_eq!(bott(-b - 8, b), 10);
        println!(
            "b={b}, negative singular twists {}..-1; next length 10",
            -b - 7
        );
    }
    assert_eq!(bott(-5, 3), 4);
    println!("b=3 mutation: twist -5 has length 4, not acyclic");
    // D5 dimensions in the D6 Cartan power split. B5 product by
    // sum-root factors (D6 Cartan) versus all D5 summands.
    for j in 0i64..=15 {
        let n: i128 = (0..=j).map(|b| dim([j, j, j, j, j - 2 * b])).sum();
        let (mut a, mut d) = (1i128, 1i128);
        for i in 0..6 {
            for k in 0..i {
                a *= i128::from(j + 10 - i - k);
                d *= i128::from(10 - i - k);
            }
        }
        assert_eq!(n * d, a);
    }
    println!("D6/D5 dimension sums agree through degree 15");
}

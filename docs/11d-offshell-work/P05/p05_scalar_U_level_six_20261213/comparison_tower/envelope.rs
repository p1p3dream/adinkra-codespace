// Solve the necessary reciprocity equation, retaining every torus weight.
#[allow(dead_code)]
mod input {
    include!("shift.rs");
    pub fn tables() -> (Char, Char) {
        (origin(), symbol::table())
    }
}
use std::collections::BTreeMap;
type W = [i32; 5];
type Char = BTreeMap<W, i32>;
const X: W = [1; 5];
fn h(w: W) -> i32 {
    w.iter().sum()
}
fn add(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn neg(a: W) -> W {
    a.map(|i| -i)
}
fn get(c: &Char, w: W) -> i32 {
    c.get(&w).copied().unwrap_or(0)
}
fn push(c: &mut Char, w: W, n: i32) {
    *c.entry(w).or_default() += n;
}
fn main() {
    let (n, w) = input::tables();
    let mut b = n.clone();
    for (&v, &m) in &w {
        push(&mut b, v, m);
    }
    let mut f = Char::new();
    push(&mut f, [0; 5], 1);
    for i in 0..6 {
        let a = std::array::from_fn(|j| if i == j { -1 } else { 1 });
        for (v, m) in f.clone() {
            push(&mut f, add(v, a), m);
        }
    }
    let mut count = 0;
    let mut good = 0;
    let mut kept = 0;
    for d in 0..=1 {
        for h12 in 0..=1 {
            for h9 in 0..=1 {
                for h8 in 0..=1 {
                    for h7 in 0..=2 {
                        for i6 in 0..=1 {
                            count += 1;
                            let mut rhs = Char::new();
                            for (&v, &m) in &b {
                                let take = match h(v) {
                                    -15 | -10 => d,
                                    -12 => h12,
                                    -9 => h9,
                                    -8 => h8,
                                    -7 => h7,
                                    -6 => i6,
                                    _ => 0,
                                };
                                assert!(take <= m);
                                for (a, p) in [(add(v, neg(X)), m - take), (v, -take)] {
                                    push(&mut rhs, neg(a), p);
                                    push(&mut rhs, a, -p);
                                }
                            }
                            // Divide positive tail from the top.
                            let mut j = Char::new();
                            for height in (11..=20).rev() {
                                let tail: Vec<_> = rhs
                                    .iter()
                                    .filter(|(a, p)| h(**a) == height && **p != 0)
                                    .map(|(&a, &m)| (a, m))
                                    .collect();
                                for (a, m) in tail {
                                    let v = add(a, [-4; 5]);
                                    push(&mut j, v, m);
                                    push(&mut j, neg(a), -m);
                                    for (&u, &l) in &f {
                                        push(&mut rhs, add(v, u), -l * m);
                                        push(&mut rhs, add(neg(a), u), l * m);
                                    }
                                }
                            }
                            assert!(rhs.iter().all(|(&v, &m)| m == 0 || h(v).abs() <= 10));
                            for (v, m) in &rhs {
                                if h(*v) == 10 {
                                    assert_eq!(get(&rhs, add([4; 5], neg(*v))), *m);
                                }
                            }
                            // Remaining RHS = Z(v)+Z(v+X), Z(v)=B(X-v)-B(v)
                            let mut ok = true;
                            for height in (3..=10).rev() {
                                let tail: Vec<_> = rhs
                                    .iter()
                                    .filter(|(a, p)| h(**a) == height && **p != 0)
                                    .map(|(&a, &m)| (a, m))
                                    .collect();
                                for (a, m) in tail {
                                    let opp = add(X, neg(a));
                                    if m > get(&b, opp) || m < -get(&b, a) {
                                        ok = false;
                                        break;
                                    }
                                    for (v, k) in [(a, m), (opp, -m)] {
                                        push(&mut rhs, v, -k);
                                        push(&mut rhs, add(v, neg(X)), -k);
                                    }
                                }
                                if !ok {
                                    break;
                                }
                            }
                            if !ok {
                                continue;
                            }
                            assert!(rhs.values().all(|&n| n == 0));
                            good += 1;
                            let mut summary = BTreeMap::new();
                            let mut expected = Char::new();
                            let mut with_dual = |q: W, t: i32| {
                                push(&mut expected, q, t);
                                push(&mut expected, add([-4; 5], neg(q)), -t);
                            };
                            with_dual([0; 5], 1 - d);
                            with_dual([-1; 5], -d);
                            let alpha = 1 - h8;
                            let beta = 1 + d - h7;
                            assert!((0..=1).contains(&beta));
                            for i in 0..5 {
                                let v = std::array::from_fn(|j| if i == j { 2 } else { 0 });
                                with_dual(add([-1; 5], neg(v)), alpha);
                                with_dual(add([-2; 5], v), beta);
                            }
                            j.retain(|_, m| *m != 0);
                            expected.retain(|_, m| *m != 0);
                            assert_eq!(j, expected);
                            if (alpha + beta) % 2 == 0 {
                                kept += 1;
                            }
                            for (v, m) in j {
                                if m != 0 {
                                    *summary.entry(h(v)).or_insert(0) += m;
                                }
                            }
                            println!(
                                "d={d}, other high choices {h12}{h9}{h8}{h7}{i6}, J={summary:?}"
                            );
                        }
                    }
                }
            }
        }
    }
    assert_eq!((count, good, kept), (96, 8, 4));
    println!("ray Euler parity retained {kept}");
    println!("tested {count}, survived {good}");
}

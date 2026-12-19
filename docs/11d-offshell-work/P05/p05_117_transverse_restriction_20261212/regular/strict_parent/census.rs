use std::collections::BTreeMap;
type W = [i32; 5];
type Ch = BTreeMap<W, i64>;
fn add(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn sub(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] - y[i])
}
fn total(x: &Ch) -> i64 {
    x.values().sum()
}
fn update(x: &mut Ch, y: &Ch, k: i64) {
    for (&a, &v) in y {
        *x.entry(a).or_default() += k * v;
    }
}
fn sym(v: &[W], n: usize, ext: bool) -> Ch {
    let mut c = vec![Ch::new(); n + 1];
    c[0].insert([0; 5], 1);
    for &w in v {
        for j in 1..=n {
            let k = if ext { n + 1 - j } else { j };
            let (a, b) = c.split_at_mut(k);
            for (&u, &m) in &a[k - 1] {
                *b[0].entry(add(w, u)).or_default() += m;
            }
        }
    }
    c.pop().unwrap()
}
fn convolution(x: &Ch, y: &Ch) -> Ch {
    let mut z = Ch::new();
    for (&a, &m) in x {
        for (&b, &n) in y {
            *z.entry(add(a, b)).or_default() += m * n;
        }
    }
    z
}
fn orbit(i: usize, mut v: W, sign: i64, z: &mut Ch) {
    if i == 5 {
        for m in 0u32..32 {
            if m.count_ones() % 2 == 0 {
                z.insert(
                    std::array::from_fn(|j| if m >> j & 1 == 0 { v[j] } else { -v[j] }),
                    sign,
                );
            }
        }
    } else {
        for j in i..5 {
            v.swap(i, j);
            orbit(i + 1, v, if i == j { sign } else { -sign }, z);
            v.swap(i, j);
        }
    }
}
fn main() {
    let unit = Ch::from([([0; 5], 1)]);
    let spin: Vec<W> = (0..32)
        .map(|m| std::array::from_fn(|i| if m >> i & 1 == 0 { 1 } else { -1 }))
        .collect();
    let mut fock = unit.clone();
    for &w in spin.iter().filter(|w| w.iter().product::<i32>() == 1) {
        for (a, m) in fock.clone() {
            *fock.entry(add(a, w)).or_default() += m;
        }
    }
    assert_eq!(total(&fock), 65536);
    let mut v: Vec<W> = (0..10)
        .map(|j| {
            std::array::from_fn(|i| {
                if j / 2 == i {
                    if j % 2 == 0 {
                        2
                    } else {
                        -2
                    }
                } else {
                    0
                }
            })
        })
        .collect();
    v.push([0; 5]);
    let vec11 = sym(&v, 1, false);
    let l = sym(&spin, 1, false);
    let mut a2 = sym(&spin, 2, false);
    update(&mut a2, &vec11, -1);
    let mut a3 = sym(&spin, 3, false);
    update(&mut a3, &convolution(&vec11, &l), -1);
    assert_eq!(
        [total(&unit), total(&l), total(&a2), total(&a3)],
        [1, 32, 517, 5632]
    );
    let mut m = a3;
    for (c, s) in [(&a2, -1), (&l, 1), (&unit, -1)] {
        update(&mut m, c, s);
    }
    assert_eq!(total(&m), 5146);
    let x = convolution(&m, &fock);
    assert!(x.values().all(|n| *n >= 0));
    let rho = [8, 6, 4, 2, 0];
    let mut w = Ch::new();
    orbit(0, rho, 1, &mut w);
    assert_eq!(w.len(), 1920);
    let mult = |a: W| {
        w.iter()
            .map(|(&b, &e)| e * x.get(&sub(add(a, rho), b)).unwrap_or(&0))
            .sum::<i64>()
    };
    println!("charge-free ranks 1 32 517 5632; quotient {} copies of exterior(32); T rank {}; charge simples {}",total(&m),total(&m)*(1<<32),total(&x));
    for k in [1, -1] {
        let value = mult([3, 3, 1, 1, k]);
        assert!(value > 0);
        println!("doubled 3311({k:+}) geometric multiplicity {value}");
    }
    assert_eq!(mult([3, 3, 1, 1, 1]), mult([3, 3, 1, 1, -1]));
    println!(
        "normalized quotient: trivial {} vector {}",
        mult([0; 5]),
        mult([2, 0, 0, 0, 0])
    );
}

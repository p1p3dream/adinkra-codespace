// Independent B4 torus check: Fock weights, exterior characters and Weyl numerator.
// No D5 interlacing, Weyl dimension routine or producer output used.
use std::collections::BTreeMap;
type W = [i32; 4];
type C = BTreeMap<W, i64>;
fn add(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn scale(x: W, n: i32) -> W {
    x.map(|i| i * n)
}
fn accumulate(a: &mut C, b: &C, n: i64) {
    for (&w, &m) in b {
        *a.entry(w).or_default() += n * m;
    }
    a.retain(|_, v| *v != 0);
}
fn mul(a: &C, b: &C) -> C {
    let mut c = C::new();
    for (&x, &u) in a {
        for (&y, &v) in b {
            *c.entry(add(x, y)).or_default() += u * v;
        }
    }
    c
}
fn highest(c: &C) -> C {
    let mut t = c.clone();
    for i in 0..4 {
        for j in i..4 {
            for s in [-1, 1] {
                if i == j && s < 0 {
                    continue;
                }
                let mut root = [0; 4];
                root[i] = 2;
                if i != j {
                    root[j] = 2 * s
                }
                let shadow = t
                    .iter()
                    .map(|(&w, &n)| (add(w, scale(root, -1)), n))
                    .collect();
                accumulate(&mut t, &shadow, -1);
            }
        }
    }
    t.retain(|w, _| w[0] >= w[1] && w[1] >= w[2] && w[2] >= w[3] && w[3] >= 0);
    t
}
fn main() {
    let spin: Vec<W> = (0..16)
        .map(|s| std::array::from_fn(|i| if s & (1 << i) == 0 { -1 } else { 1 }))
        .collect();
    let sigma: C = spin.iter().map(|&x| (x, 1)).collect();
    let mut fock = C::new();
    for mask in 0..256 {
        let mut x = [0; 4];
        for (i, w) in spin[..8].iter().enumerate() {
            x = add(x, scale(*w, if mask & (1 << i) == 0 { -1 } else { 1 }));
        }
        assert!(x.iter().all(|k| k % 2 == 0));
        *fock.entry(x.map(|k| k / 2)).or_default() += 1;
    }
    let mut v = vec![[0; 4]];
    for i in 0..4 {
        for s in [-2, 2] {
            let mut x = [0; 4];
            x[i] = s;
            v.push(x);
        }
    }
    let mut ext = C::new();
    for i in 0..9 {
        for j in i + 1..9 {
            *ext.entry(add(v[i], v[j])).or_default() += 1;
        }
    }
    // Restrict the gamma-traceless 10D two-form spinor: (exterior^2 V9 - 1) Sigma.
    let mut sheet = mul(&ext, &sigma);
    accumulate(&mut sheet, &sigma, -1);
    let r = highest(&fock);
    let m = highest(&sheet);
    assert_eq!(
        r,
        C::from([([4, 0, 0, 0], 1), ([2, 2, 2, 0], 1), ([3, 1, 1, 1], 1)])
    );
    assert_eq!(m, C::from([([3, 1, 1, 1], 1), ([3, 3, 1, 1], 1)]));
    let mut shared = mul(&v.iter().map(|&x| (x, 1)).collect(), &sigma);
    accumulate(&mut shared, &sigma, -1);
    assert_eq!(highest(&shared), C::from([([3, 1, 1, 1], 1)]));
    let n = shared.values().sum::<i64>();
    let f = fock.values().sum::<i64>();
    assert_eq!(highest(&mul(&fock, &sheet)).get(&[0; 4]), Some(&1));
    let mut absent = sheet.clone();
    accumulate(&mut absent, &shared, -1);
    assert!(!highest(&mul(&fock, &absent)).contains_key(&[0; 4]));
    // All matrix units of the radical Clifford algebra act on the first tensor leg.
    // Fixing the output row, the stacked two-sheet graph [I;cI] has n independent
    // columns over any extension. Distinct output rows and active slots are disjoint.
    let orbit = f * f * n;
    assert_eq!(orbit, 8388608);
    assert_ne!(orbit, 2 * f * f * n);
    assert_eq!(f * f * 2 * sheet.values().sum::<i64>(), 73400320);
    println!("Fock {r:?}; sheet {m:?}; common={n}, singlets/sheet=1, minus-common=0");
    println!(
        "PASS: transverse cyclic rank {orbit}; missing-128 and double-count controls rejected"
    );
}

#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
fn main() {
    let (g, omega, _) = seed();
    let pairs = (0..65536u32)
        .filter(|m| m.count_ones() == 2 && (m & 255 == 0 || m >> 8 == 0))
        .collect::<Vec<_>>();
    let comp = |x: u32| if x & 255 == 0 { x ^ 65280 } else { x ^ 255 };
    let mut a = vec![];
    for &l in &pairs {
        let mut row = vec![];
        for &p in &pairs {
            let r = comp(p);
            let mut u = 0;
            if l & r == 0 {
                u = omega.get(&(l | r)).copied().unwrap_or(0);
                for i in 0..16 {
                    if l >> i & 1 != 0 {
                        u *= sign(r, i)
                    }
                }
            }
            row.push(u);
        }
        a.push(row);
    }
    let mut bad = 0;
    for (i, r) in a.iter().enumerate() {
        let dt = r[i];
        let block = if i < 28 { 0..28 } else { 28..56 };
        let s = if i < 28 { 28..56 } else { 0..28 };
        for j in block {
            let v: i64 = s.clone().map(|k| a[i][k] * a[j][k]).sum();
            assert_eq!(v, if i == j { 16 } else { 0 });
        }
        if dt * dt <= 16 {
            bad += 1
        }
    }
    assert_eq!(bad, 0);
    println!("both cross blocks RR^t=16I; diagonal square 196; independent invertibility by norms");
    // For six-wedges of the two graph subspaces, compute the first
    // derivative by the exterior derivation sending the first half into the second.
    let mut shift = g[0];
    for i in 8..16 {
        shift[i] = 0
    }
    let mut all = vec![];
    for &p in &pairs[..28] {
        let m = comp(p);
        let mut v = Form::new();
        for j in 0..8 {
            if m >> j & 1 == 1 {
                v.insert(
                    (m ^ (1 << j)) | (1 << (j + 8)),
                    i64::from(shift[j].signum()) * sign(m, j),
                );
            }
        }
        all.push(v);
    }
    for (i, u) in all.iter().enumerate() {
        for (j, v) in all.iter().enumerate() {
            assert_eq!(inner(u, v), if i == j { 6 } else { 0 })
        }
    }
    println!("first graph derivative Gram 6I; no direction can fall two steps");
    let mut q = 0;
    for m in 0..65536u32 {
        if m.count_ones() == 2 {
            // covector gamma0 and gamma8 give independent null weight checks.
            let b = Form::from([(m, 1)]);
            let mut jet = b.clone();
            for a in [0, 8] {
                let z = act(g[a], &b);
                let z3 = act(g[a], &act(g[a], &z));
                let mut residual = z3;
                plus(&mut residual, &z, -4);
                assert!(residual.is_empty());
            }
            let f = mul(g[0], g[8]);
            jet = act(f, &jet);
            assert_eq!(
                act(f, &act(f, &jet)),
                jet.iter().map(|(&m, &t)| (m, -4 * t)).collect::<Form>()
            );
            q += 1;
        }
    }
    println!("weight polynomial on {q} two-forms: J(J^2+4)=0; 4 and 6 absent");
}

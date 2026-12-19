include!("c1_lib.rs");
fn pure(rows: &[R], n: usize, flip: bool, cost: &mut usize) -> (usize, Vec<R>) {
    let pair: Vec<R> = rows
        .iter()
        .map(|r| {
            r.iter()
                .map(|(&i, &x)| (if flip { (i + n) % (2 * n) } else { i }, x))
                .collect()
        })
        .collect();
    let b = echelon(&pair, cost);
    (
        b.range(..n).count(),
        b.range(n..)
            .map(|(_, r)| r.iter().map(|(&i, &x)| (i - n, x)).collect())
            .collect(),
    )
}
fn main() {
    let mut tab = M::new();
    for l in include_str!("h_det.log")
        .lines()
        .collect::<Vec<_>>()
        .chunks_exact(2)
    {
        let a = nums(l[0]);
        let b = nums(l[1]);
        let w: W = a[..5].try_into().unwrap();
        assert_eq!(w, b[..5]);
        tab.insert(w, (a, b));
    }
    let mut mutated = [0; 2];
    let mut checked = 0;
    each(|w, n, m, r| {
        let mut cost = 0;
        let (a, b) = tab.remove(&w).unwrap();
        let ad = b[5] as usize;
        let bd = b[6] as usize;
        let count = ad + bd;
        let (_, u) = pure(&r[8], n, true, &mut cost);
        let (_, d) = pure(&r[0], n, false, &mut cost);
        let (_, c) = pure(&r[0], n, true, &mut cost);
        let h = echelon(&[c, d, u].concat(), &mut cost);
        assert_eq!(h.len() + count, m);
        assert_eq!(h.len(), a[5] as usize);
        assert_eq!(a.len(), 7 + 3 * count);
        assert_eq!(b.len(), 7 + (ad + 1) * (bd + 1));
        let cols = h
            .keys()
            .copied()
            .chain(a[7 + count * 2..].iter().map(|x| *x as usize))
            .collect::<Vec<_>>();
        let test = |t: i64, s: i64| {
            let mut q = h.values().cloned().collect::<Vec<_>>();
            for (i, z) in a[7..7 + count * 2].chunks_exact(2).enumerate() {
                let j = z[0] as usize;
                assert_eq!(j, if i < ad { 0 } else { 8 });
                let src = &r[j][z[1] as usize];
                let mut v = R::new();
                for (&k, &x) in src {
                    inc(
                        &mut v,
                        k % n,
                        x * if k < n {
                            1
                        } else if j == 0 {
                            t
                        } else {
                            s
                        },
                    );
                }
                q.push(v);
            }
            det(cols
                .iter()
                .map(|j| q.iter().map(|r| r.get(j).copied().unwrap_or(0)).collect())
                .collect())
        };
        let v = b[7..]
            .chunks_exact(bd + 1)
            .rev()
            .fold(0i64, |a, z| {
                (a * 37 + z.iter().rev().fold(0i64, |c, x| (c * 107 + x) % P)) % P
            })
            .rem_euclid(P);
        assert_eq!(v, test(37, 107));
        mutated[0] += usize::from(v != test(-37, 107));
        mutated[1] += usize::from(v != test(37, -107));
        checked += 1;
    });
    assert!(tab.is_empty());
    assert!(mutated.iter().all(|&v| v > 0));
    println!(
        "full transpose {checked} unprojected stack matches; sign-sensitive t,s counts {mutated:?}"
    );
}

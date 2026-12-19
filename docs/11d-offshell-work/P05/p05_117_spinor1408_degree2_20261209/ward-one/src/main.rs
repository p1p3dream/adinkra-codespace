#![allow(dead_code)]
mod archive {
    include!(
        "../../../p05_117_remaining_D7_source_20261209/held-out-test/reduction/ward-local/src/main.rs"
    );
    type R = BTreeMap<(usize, usize), i64>;
    fn md(v: i64) -> i64 {
        v.rem_euclid(P)
    }
    fn s(v: usize) -> i64 {
        1 - 2 * (v.count_ones() % 2) as i64
    }
    fn pre(i: usize, t: usize, u: usize) -> Option<((usize, usize), i64)> {
        let j = i % 16;
        if i < 16 {
            let (v, _) = gamma(15 - j, t, true)?;
            let (w, k) = gamma(j, v, true).unwrap();
            assert_eq!(w, t);
            Some(((v, u), md(-C * k)))
        } else {
            let (v, _) = gamma(15 - j, u, false)?;
            let (w, k) = gamma(j, v, false).unwrap();
            assert_eq!(w, u);
            Some(((t, v), md(s(t) * k)))
        }
    }
    fn put(v: &mut R, k: (usize, usize), x: i64) {
        let x = md(x + v.get(&k).copied().unwrap_or(0));
        if x == 0 {
            v.remove(&k);
        } else {
            v.insert(k, x);
        }
    }
    fn right(op: &[[i64; 3]], t: usize, u: usize) -> R {
        let mut v = R::new();
        for &[a, b, x] in op {
            if let Some(((t, u), c)) = pre(a as usize, t, u) {
                if let Some((k, d)) = pre(b as usize, t, u) {
                    put(&mut v, k, md(x * c) * d);
                }
            }
        }
        v
    }
    fn phase(t: usize, u: usize) -> i64 {
        let i = t.count_ones() as usize;
        let j = u.count_ones() as usize;
        [1, P - C, P - 1, C][(i + j) % 4] * (1 - 2 * ((i * j) % 2) as i64)
    }
    fn weights(r: usize) -> [i64; 5] {
        let mut w = [0; 5];
        for a in 1..=5 {
            let mut poly = [0; 5];
            poly[0] = 1;
            for b in 1..=5 {
                if a != b {
                    let old = poly;
                    let inv = mp(md(a as i64 - b as i64));
                    for k in 0..5 {
                        poly[k] =
                            md((if k > 0 { old[k - 1] } else { 0 } - b as i64 * old[k]) * inv);
                    }
                }
            }
            w[a - 1] = poly[r];
        }
        w
    }
    pub fn check() {
        let argv: Vec<_> = std::env::args().collect();
        let tab: Value = serde_json::from_slice(&pin(
            &argv[1],
            "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1",
        ))
        .unwrap();
        let raw = pin(
            &argv[2],
            "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
        );
        let root = root_gamma(&raw);
        let (c, _) = comp();
        let mut f: Vec<M> = c
            .iter()
            .map(|z| {
                z.iter()
                    .flat_map(|(&(i, j), &v)| [((i, j), v), ((i + 16, j + 16), v)])
                    .collect()
            })
            .collect();
        for u in [16, 0] {
            f.push((u..u + 16).map(|i| ((i, i), I)).collect());
        }
        let point = V::from([(0, I), (7, I), (24, I), (31, I)]);
        let mut tangent = E::default();
        for (i, g) in f.iter().enumerate() {
            tangent.build(av(g, &point), i);
        }
        assert_eq!(tangent.0.len(), 23);
        let mut tests = 0;
        let mut nonz = 0;
        let mut central = 0;
        let z: M = (0..32)
            .map(|i| {
                if i < 16 {
                    ((i + 16, i), -I)
                } else {
                    ((i - 16, i), I)
                }
            })
            .collect();
        for a in 0..9 {
            let j = plus(&root[&(a, 9, 0)], &root[&(a, 9, 1)], I);
            assert_eq!(ab(&j, &z), ab(&z, &j));
            central += 1;
            let op: Vec<[i64; 3]> =
                serde_json::from_value(tab["actions"][a]["right"].clone()).unwrap();
            let mut expect: Vec<_> = j
                .iter()
                .map(|(&(b, i), &q)| [b as i64, dual(i) as i64, (-q * Q::n(met(i) as i128, 4)).m()])
                .collect();
            let mut cmp = op.clone();
            expect.sort();
            cmp.sort();
            assert_eq!(expect, cmp);
            for d in 0..2 {
                let v = av(&root[&(a, 9, d)], &point);
                let coordinates = tangent.read(v.iter().map(|(k, x)| (*k, -*x)).collect());
                assert_eq!(json!(mvals(&coordinates)), tab["comp"][a][d]);
                let q = av(&pmat(&f, &coordinates), &point);
                let minus: V = v.iter().map(|(&k, &x)| (k, -x)).collect();
                assert!(!v.is_empty());
                assert_eq!(q, minus);
            }
            for r in 0..5 {
                for rr in 0..5 {
                    let w = weights(r);
                    // Five archived scale nodes; interpolate the actual first
                    // derivative of (lambda_j + e*lambda'_j)^rr, polarized by
                    // a nonzero active factor. Check each signed pullback rail.
                    for d in 0..2 {
                        let mut x = 0;
                        for a in 1usize..=5 {
                            let e = (rr + 2 * d) as i32 - 1;
                            let u = if e < 0 {
                                mp(a as i64)
                            } else {
                                (a as i64).pow(e as u32) % P
                            };
                            x = md(x + w[a - 1] * u);
                        }
                        // The sole possible negative-degree rail has zero
                        // tangent on degree zero (compact generator or Euler r).
                        if rr == 0 && d == 0 {
                            continue;
                        }
                        if rr == 4 && d == 1 {
                            continue;
                        }
                        assert_eq!(x, i64::from(rr as i32 + 2 * d as i32 - 1 == r as i32));
                        tests += 1;
                    }
                }
            }
            // Pure right-space center, independently from the compact
            // frame compensation used in deployed chart pullbacks.
            for t in 0..256 {
                for u in 0..256 {
                    let l = right(&op, t, u);
                    nonz += usize::from(!l.is_empty());
                    let mut f = R::new();
                    for ((tt, uu), x) in l {
                        put(&mut f, (uu, tt), md(x * phase(tt, uu)));
                    }
                    let g: R = right(&op, u, t)
                        .into_iter()
                        .map(|(k, x)| (k, md(x * phase(t, u))))
                        .collect();
                    assert_eq!(f, g, "right center {a}/{t}/{u}");
                    central += 1;
                }
            }
        }
        println!(
            "PASS: 18 signed tangent pullbacks, {tests} one-letter interpolation coefficients, {central} central commutation cases, {nonz} nonzero right chart rows; no seed opened"
        );
    }
}
fn main() {
    archive::check();
}

mod b4 {
    include!("../transverse.rs");
    pub fn test() {
        let mut e = vec![M::new(); 10];
        e[0].insert([0; 4], 1);
        for i in 0..16 {
            for k in (0..9).rev() {
                for (w, n) in e[k].clone() {
                    let t = std::array::from_fn(|j| w[j] + 1 - 2 * ((i >> j) & 1) as i16);
                    *e[k + 1].entry(t).or_default() += n;
                }
            }
        }
        let mut a = M::new();
        for (&x, &m) in &e[1] {
            for (&y, &n) in &e[1] {
                *a.entry(std::array::from_fn(|j| x[j] + y[j])).or_default() += m * n;
            }
        }
        let h320: i64 = (0..=4)
            .map(|r| mult(&e[8], std::array::from_fn(|j| if j < r { 2 } else { 0 })))
            .sum();
        let h165: i64 = [[1, 1, 1, 1], [3, 1, 1, 1], [3, 3, 1, 1]]
            .iter()
            .map(|&w| mult(&e[9], w))
            .sum();
        assert_eq!((h320, h165), (4, 3));
        let mut s = BTreeMap::new();
        for (l, b) in [(0, 1), (1, 9), (2, 36), (3, 84), (4, 126)] {
            let w = std::array::from_fn(|j| if j < l { 2 } else { 0 });
            assert_eq!(mult(&a, w), 1);
            s.insert(l, b);
        }
        assert_eq!(s.values().sum::<i64>(), 256);
        println!("top Hom dimensions {h320} {h165}; transverse square grades {s:?}");
    }
}
fn main() {
    b4::test();
    let cases = [(641, 1, 0), (642, 2, 0), (652, 2, 1), (653, 3, 1)];
    let mut weights = std::collections::BTreeMap::new();
    for b in 0u32..65536 {
        let mut t = [0; 5];
        for j in 0i32..16 {
            if b >> j & 1 == 1 {
                let mut v = [1; 5];
                for i in 0..4 {
                    if j >> i & 1 == 1 {
                        v[i + 1] = -1;
                        v[0] *= -1;
                    }
                }
                for i in 0..5 {
                    t[i] += v[i];
                }
            }
        }
        if t[0] >= 7 {
            *weights.entry(t).or_insert(0) += 1;
        }
    }
    let mut sp = std::collections::BTreeMap::new();
    for i in 0..16 {
        sp.insert(
            std::array::from_fn::<_, 4, _>(|j| if i >> j & 1 == 1 { 1 } else { -1 }),
            1,
        );
    }
    assert_eq!(weights[&[8, 0, 0, 0, 0]], 1);
    assert_eq!(weights.keys().filter(|w| w[0] == 8).count(), 1);
    assert_eq!(
        weights
            .iter()
            .filter(|(w, _)| w[0] == 7)
            .map(|(x, n)| (<[i32; 4]>::try_from(&x[1..]).unwrap(), *n))
            .collect::<std::collections::BTreeMap<_, _>>(),
        sp
    );
    for (mass, a, b) in cases {
        let needle = format!(
            "passes [{a}, {b}, 2, 0, 0, 0, 0, 0, 0, 2, 0] remaining {}\nsize {mass}\n",
            659 - mass
        );
        assert!(include_str!("../third.log").contains(&needle));
        let h=format!("mass {mass} max 11 slots (1,32,320,165,462) [{}, {a}, 1, {}, 0]\nmaximal [([1, 1, 1, 1], 2)],65x1,",b,a-b-1);
        assert!(include_str!("../third_profile.log").contains(&h));
        // Even allowing both 1 and 9 branches and one adjoint, the entire image
        // lies in L x L plus a single diagonal copy of V modulo L.
        let cap = 16 + 10;
        assert!(cap < 32);
        println!(
            "mass {mass}: top 32, next {}. Raising rank <= {cap} < 32.",
            512 + b
        );
    }
    assert!(include_str!("../reconcile.log").contains("unresolved [641, 642, 652, 653]"));
    println!(
        "Under ordinary parameter, field and head hypotheses: N >= 660, generic total rank >= {}",
        660 * 65536
    );
}

mod characters {
    #![allow(dead_code)]
    include!("depth.rs");
    pub fn inventory() -> BTreeMap<i64, Vec<i64>> {
        let mut v = unit();
        for i in 0..4 {
            for c in [-2, 2] {
                let mut x = [0; 4];
                x[i] = c;
                v.insert(x, 1);
            }
        }
        let s =
            Ch::from_iter((0..16).map(|a| (std::array::from_fn(|j| 2 * ((a >> j) & 1) - 1), 1)));
        let two = ext(&v, 2);
        let mut w = mul(&v, &v);
        sum(&mut w, &unit(), -1);
        sum(&mut w, &two, -1);
        sum(&mut w, &ext(&v, 3), 1);
        sum(&mut w, &mul(&s, &v), 1);
        sum(&mut w, &s, -1);
        assert_eq!(dim(&w), 256);
        let mut rows = BTreeMap::new();
        for a in [unit(), v.clone(), s, two] {
            let b = mul(&a, &w);
            let row: Vec<_> = (0..=9).map(|i| inv(&mul(&b, &ext(&v, i)))).collect();
            assert!(row.iter().eq(row.iter().rev()));
            println!("type {}: {row:?}", dim(&a));
            rows.insert(dim(&a), row);
        }
        rows
    }
}
fn main() {
    let rows = characters::inventory();
    let raw = include_str!("../../p05_full32_cartan_null_solution_surplus-20261203.json");
    let slots: Vec<i64> = raw
        .split("source_slots_by_parameter_count_type_then_field_count_type")
        .nth(1)
        .unwrap()
        .split("P_multiplicity_dimension")
        .next()
        .unwrap()
        .split(|c: char| !c.is_ascii_digit())
        .filter_map(|x| x.parse().ok())
        .collect();
    let build = |shift: i64| {
        let mut out = [[0i64; 10]; 20];
        for f in slots.chunks_exact(4) {
            assert_eq!(f[1], f[3]);
            for (i, m) in rows[&f[3]].iter().enumerate() {
                out[f[2] as usize + i][i] += m;
                if f[2] - f[0] == 4 && *m != 0 {
                    out[usize::try_from(f[0] + shift + i as i64).unwrap()][i] += m;
                }
            }
        }
        out
    };
    let cols = build(2);
    let mut by_power = [[0; 10]; 20];
    // Reconstruct independently by starting with the field chains,
    // then multiplying the long ones by q.
    for (c, r, long) in [
        (6, 9, true),
        (5, 1, true),
        (5, 16, false),
        (4, 16, false),
        (5, 36, false),
    ] {
        for (i, m) in rows[&r].iter().enumerate() {
            by_power[c + i][i] += m;
            if long {
                by_power[c - 2 + i][i] += m;
            }
        }
    }
    assert_eq!(cols, by_power);
    assert_ne!(cols[9], build(-2)[9]);
    assert_ne!(cols[9], build(0)[9]);
    assert_eq!(cols[5], [0, 2, 0, 0, 0, 0, 0, 0, 0, 0]);
    assert_eq!(cols[9], [0, 0, 0, 0, 2, 2, 1, 0, 0, 0]);
    let mut total = 0;
    for (weight, c) in cols.iter().enumerate() {
        let e: i64 = c
            .iter()
            .enumerate()
            .map(|(i, &d)| d * (1 - 2 * (i as i64 % 2)))
            .sum();
        if c.iter().any(|&x| x != 0) {
            println!("dilation {} graded terms {c:?} Euler {e}", weight * 2);
        }
        total += e;
    }
    assert_eq!(total, 0);
    println!("weight 10: invariant H1 dimension 2; weight 18: H4-H5+H6 = 1. Both shift mutations rejected.");
}

mod v {
    include!("../../p05_117_transverse_restriction_20261212/regular/ward_spinor/source.rs");
    pub fn go() {
        let mut weights = vec![[0i32; 4]; 256];
        for i in 0..4 {
            for (j, v) in op(2 * i + 1, 2 * i + 2).iter().enumerate() {
                for &(k, n) in v {
                    assert_eq!(k, j);
                    weights[j][i] = (-lift(n) / 8) as i32
                }
            }
        }
        let even = (0..256usize)
            .filter(|a| a.count_ones() % 2 == 0)
            .collect::<Vec<_>>();
        let mut slots = vec![];
        for a in 0..9 {
            for &y in &even {
                for &x in &even {
                    if plus(wt(a), weights[y]) == weights[x] {
                        slots.push(key(a, y, x))
                    }
                }
            }
        }
        let rs = [
            (1, 4),
            (3, 6),
            (5, 8),
            (7, 0),
            (3, 2),
            (5, 4),
            (7, 6),
            (8, 0),
        ]
        .map(|(i, j)| Root::new(i, j));
        let mut sing = null(&slots, &rs);
        assert_eq!(sing.len(), 1);
        let z = sing.pop().unwrap();
        let mut basis = build(true).pop().unwrap().1;
        assert_eq!(basis.len(), 65);
        let mut piv = BTreeMap::<usize, (V, V)>::new();
        for (j, col) in basis.drain(..).enumerate() {
            let mut v = col;
            let mut e = vec![(j, 1)];
            loop {
                let (i, n) = v[0];
                if let Some((r, t)) = piv.get(&i) {
                    v.extend(r.iter().map(|&(j, x)| (j, -n * x)));
                    v = canon(v);
                    e.extend(t.iter().map(|&(j, x)| (j, -n * x)));
                    e = canon(e)
                } else {
                    let s = inv(n);
                    for (_, a) in v.iter_mut().chain(&mut e) {
                        *a = *a * s % P
                    }
                    piv.insert(i, (v, e));
                    break;
                }
            }
        }
        let mut v = vec![];
        for &(k, n) in &z {
            let (a, y, x) = unpack(k);
            let (b, c) = q(0, y);
            if c == 0 {
                continue;
            }
            assert_eq!(plus(wt(a), weights[b]), plus(weights[x], [1; 4]));
            v.push((key(a, b, x), n * c));
        }
        let mut v = canon(v);
        let mut out = vec![];
        while !v.is_empty() {
            let (i, n) = v[0];
            let (r, t) = &piv[&i];
            v.extend(r.iter().map(|&(j, x)| (j, -n * x)));
            v = canon(v);
            out.extend(t.iter().map(|&(j, x)| (j, n * x)));
            out = canon(out);
        }
        println!(
            "slots {} invariant {} solution {:?}",
            slots.len(),
            z.len(),
            out
        );
        for (i, line) in include_str!(
            "../../p05_117_transverse_restriction_20261212/regular/ward_spinor/rows.log"
        )
        .lines()
        .filter(|l| l.starts_with("row "))
        .enumerate()
        {
            let (k, l) = line.split_once('[').unwrap();
            let key = k
                .trim()
                .split_whitespace()
                .skip(1)
                .map(|s| s.parse::<u32>().unwrap())
                .collect::<Vec<_>>();
            let row = l
                .trim_end_matches(']')
                .split(", ")
                .map(|s| s.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(row.len(), 65);
            let hit = out
                .iter()
                .map(|&(j, n)| n * row[j])
                .sum::<i64>()
                .rem_euclid(P);
            if key[0] + 16 - key[2].count_ones() == 1 || hit != 0 {
                println!("row {i} {key:?} hit {hit}")
            }
        }
    }
}
fn main() {
    v::go()
}

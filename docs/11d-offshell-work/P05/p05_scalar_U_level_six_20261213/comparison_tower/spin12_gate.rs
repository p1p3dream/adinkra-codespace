use std::collections::BTreeMap as B;
type W = [i32; 6];
type Ch = B<W, i64>;
fn test(f: &Ch) -> bool {
    for (&w, &n) in f {
        for j in 0..5 {
            let mut u = w;
            u.swap(j, j + 1);
            if f.get(&u) != Some(&n) {
                return false;
            }
        }
        let mut u = w;
        u[4] *= -1;
        u[5] *= -1;
        if f.get(&u) != Some(&n) {
            return false;
        }
    }
    true
}
fn main() {
    for parity in 0..2 {
        let spin = (0..32u32)
            .filter(|x| x.count_ones() % 2 == parity)
            .map(|m| std::array::from_fn::<_, 5, _>(|i| 1 - 2 * ((m >> i) & 1) as i32))
            .collect::<Vec<_>>();
        let mut f = Ch::new();
        let mut sums = [0i64; 17];
        for m in 0..65536u32 {
            let mut w = [0; 6];
            let degree = m.count_ones() as usize;
            w[5] = degree as i32 - 8;
            for i in 0..16 {
                if m >> i & 1 == 1 {
                    for j in 0..5 {
                        w[j] += spin[i][j];
                    }
                }
            }
            sums[degree] += 1;
            *f.entry(w).or_default() += 1;
        }
        assert!(test(&f));
        let mut alt = Ch::from([([0; 6], 1)]);
        for v in spin {
            let mut next = Ch::new();
            for (w, n) in alt {
                for sign in [-1, 1] {
                    let u = std::array::from_fn(|j| w[j] + sign * if j < 5 { v[j] } else { 1 });
                    *next.entry(u).or_default() += n;
                }
            }
            alt = next;
        }
        for (&w, &n) in &f {
            assert_eq!(alt.remove(&w.map(|x| 2 * x)), Some(n));
        }
        assert!(alt.is_empty());
        let mut shifted = Ch::new();
        let mut with_vector = Ch::new();
        for (&w, &n) in &f {
            let mut u = w;
            u[5] += 1;
            shifted.insert(u, n);
            for j in 0..5 {
                for s in [-2, 2] {
                    let mut u = w;
                    u[j] += s;
                    *with_vector.entry(u).or_default() += n;
                }
            }
        }
        assert!(!test(&shifted));
        assert!(!test(&with_vector));
        println!("chirality {parity}, {} weights, {sums:?}, centered product and D6 generators pass; shifted center and vector product rejected",f.len());
    }
    // D6 rectangles restricting wholly into the two available B5 types.
    let mut ok = vec![];
    for mask in 0..64 {
        let v: W = std::array::from_fn(|i| 1 + 2 * ((mask >> i) & 1));
        if v.windows(2).any(|p| p[0] < p[1]) {
            continue;
        }
        if [v[..5].to_vec(), v[1..].to_vec()]
            .iter()
            .all(|w| w == &[3, 3, 1, 1, 1] || w == &[3; 5])
        {
            ok.push(v);
        }
    }
    assert_eq!(ok, [[3; 6]]);
    println!("only absolute D6 head {ok:?}");
    let mut left = vec![];
    for l in include_str!("ten_more_audit.log").lines() {
        let d = l.split_whitespace().nth(1).unwrap().parse::<i32>().unwrap();
        let v = l
            .split("=> [")
            .nth(1)
            .unwrap()
            .trim_end_matches(']')
            .split(", ")
            .map(|s| s.parse::<i32>().unwrap())
            .collect::<Vec<_>>();
        if v[1] <= v[2] && v[4].max(v[5]) >= 2 {
            left.push(d);
        }
    }
    assert_eq!(left, [330]);
    println!(
        "vector and repeated-head screen through D=330: {left:?} floor {}",
        330 * 65536
    );
}

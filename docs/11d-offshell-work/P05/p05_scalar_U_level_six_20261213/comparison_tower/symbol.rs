// Origin first-symbol test, row construction from gamma bilinears.
#[allow(dead_code)]
mod gamma {
    include!("pure.rs");
    pub fn row(i: usize, j: Option<usize>) -> Spin {
        let mut x = [0; 32];
        x[0] = 1;
        let v = match j {
            None => act(i, x),
            Some(j) => {
                let a = act(i, act(j, x));
                let b = act(j, act(i, x));
                std::array::from_fn(|k| a[k] - b[k])
            }
        };
        std::array::from_fn(|k| {
            let mut t = [0; 32];
            t[k] = 1;
            pairing(t, v)
        })
    }
}
type Row = [i128; 352];
fn set(r: &mut Row, i: usize, s: i128, v: [i128; 32]) {
    for j in 0..32 {
        r[32 * i + j] += s * v[j];
    }
}
fn rank(rows: &[Row]) -> usize {
    let mut piv = std::collections::BTreeMap::<usize, Row>::new();
    for &v in rows {
        let mut r = v;
        while let Some(i) = r.iter().position(|&k| k != 0) {
            if let Some(b) = piv.get(&i) {
                let p = r[i];
                for j in i..352 {
                    r[j] = r[j] * b[i] - p * b[j];
                }
            } else {
                piv.insert(i, r);
                break;
            }
        }
    }
    piv.len()
}
pub fn table() -> std::collections::BTreeMap<[i32; 5], i32> {
    let mut h = std::collections::BTreeMap::new();
    let mut rows = std::collections::BTreeMap::<_, Vec<Row>>::new();
    let vec = |i: usize| -> [i32; 5] {
        std::array::from_fn(|j| {
            if i == j {
                2
            } else if i == j + 5 {
                -2
            } else {
                0
            }
        })
    };
    let sum = |x: [i32; 5], y: [i32; 5]| -> [i32; 5] { std::array::from_fn(|j| x[j] + y[j]) };
    let spin = |m: usize| -> [i32; 5] { std::array::from_fn(|j| 1 - 2 * ((m >> j) & 1) as i32) };
    let mut metric = vec![];
    let mut form = vec![];
    for i in 0..11 {
        for m in 0..32 {
            *h.entry(sum(vec(i), spin(m))).or_insert(0) += 1;
        }
        for j in 0..=i {
            let mut r = [0; 352];
            set(&mut r, i, 1, gamma::row(j, None));
            set(&mut r, j, 1, gamma::row(i, None));
            metric.push(r);
            rows.entry(sum(vec(i), vec(j))).or_default().push(r);
            if i == j {
                continue;
            }
            for k in 0..j {
                let mut r = [0; 352];
                set(&mut r, i, 1, gamma::row(j, Some(k)));
                set(&mut r, j, 1, gamma::row(k, Some(i)));
                set(&mut r, k, 1, gamma::row(i, Some(j)));
                form.push(r);
                rows.entry(sum(sum(vec(i), vec(j)), vec(k)))
                    .or_default()
                    .push(r);
            }
        }
    }
    assert_eq!((metric.len(), form.len()), (66, 165));
    let a = rank(&metric);
    let b = rank(&form);
    form.extend(metric);
    let joint = rank(&form);
    assert_eq!((a, b, joint), (51, 100, 121));
    println!(
        "metric {a}, form {b}, joint {joint}; ordinary charge H {}, extra >= {}",
        583 - 2 * joint,
        690 - (583 - 2 * joint)
    );
    for (w, block) in rows {
        for row in &block {
            for (j, &n) in row.iter().enumerate() {
                if n != 0 {
                    assert_eq!(w, sum(sum(vec(j / 32), spin(j % 32)), [1; 5]));
                }
            }
        }
        let r = rank(&block) as i32;
        *h.entry(w).or_default() += block.len() as i32 - r;
        *h.entry(sum(w, [-1; 5])).or_default() -= r;
    }
    assert_eq!(h.values().sum::<i32>(), 341);
    assert!(h.values().all(|&n| n >= 0));
    h.retain(|_, n| *n > 0);
    h
}
fn main() {
    table();
}

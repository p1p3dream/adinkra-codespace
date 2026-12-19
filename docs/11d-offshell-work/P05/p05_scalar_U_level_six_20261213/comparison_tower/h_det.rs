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
    let mut cd = M::new();
    let mut v = M::new();
    let mut cap = M::new();
    for i in 0..4 {
        for s in std::fs::read_to_string(format!("cd-all-{i}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("type "))
        {
            let a = nums(s);
            let w: W = a[..5].try_into().unwrap();
            assert!(cd.insert(w, (a[5] as usize, a[6] as usize)).is_none());
        }
        for s in std::fs::read_to_string(format!("h-v{i}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("slot "))
        {
            let a = nums(s);
            let w: W = a[..5].try_into().unwrap();
            assert!(v.insert(w, a[6] as usize).is_none());
        }
    }
    for s in include_str!("c1_prices.log")
        .lines()
        .filter(|l| l.starts_with("bound "))
    {
        let a = nums(s);
        let w: W = a[..5].try_into().unwrap();
        cap.insert(w, a[6] as usize);
    }
    each(|w, n, m, r| {
        let mut cost = 0;
        let (cr, d) = pure(&r[0], n, false, &mut cost);
        let (dr, c) = pure(&r[0], n, true, &mut cost);
        let (vr, u) = pure(&r[8], n, true, &mut cost);
        assert_eq!(cd.remove(&w), Some((cr, dr)));
        assert_eq!(v.remove(&w).unwrap_or(cap[&w]), vr);
        let fixed = [c, d, u].concat();
        let piv = echelon(&fixed, &mut cost);
        let mut b = M::new();
        let mut rows = vec![];
        let mut ids = vec![];
        let mut a = 0;
        for (j, x) in [(0, 814), (8, 1324)] {
            for (i, r0) in r[j].iter().enumerate() {
                let row = project(r0, &piv, n, &mut cost);
                let s = single(std::slice::from_ref(&row), n, Some(x))
                    .pop()
                    .unwrap();
                let old = b.len();
                push(&mut b, s, &mut cost);
                if b.len() > old {
                    rows.push(row);
                    ids.push((j, i));
                }
            }
            if j == 0 {
                a = b.len();
            }
        }
        let k = b.len();
        assert_eq!(m, piv.len() + k);
        let cols: Vec<_> = b.keys().copied().collect();
        let h = k - a;
        let eval = |t: i64, s: i64| {
            det(rows
                .iter()
                .enumerate()
                .map(|(i, r)| {
                    cols.iter()
                        .map(|&j| {
                            let val = r.get(&j).copied().unwrap_or(0);
                            let x = r.get(&(j + n)).copied().unwrap_or(0);
                            (val + x * if i < a { t } else { s }) % P
                        })
                        .collect()
                })
                .collect())
        };
        let mut grid: Vec<_> = (0..=a)
            .map(|i| inter((0..=h).map(|j| eval(i as i64, j as i64)).collect()))
            .collect();
        for j in 0..=h {
            let v = inter(grid.iter().map(|x| x[j]).collect());
            for i in 0..=a {
                grid[i][j] = v[i];
            }
        }
        for (t, s) in [(814, 1324), (345, 730), (-99, 411)] {
            let v = grid
                .iter()
                .rev()
                .fold(0i64, |f, r| {
                    (f * t + r.iter().rev().fold(0i64, |f, x| (f * s + x) % P)) % P
                })
                .rem_euclid(P);
            if t == 814 {
                assert_ne!(v, 0);
            }
            assert_eq!(v, eval(t, s));
        }
        println!(
            "minor {w:?} fixed {} cost {cost} rows {ids:?} cols {cols:?}",
            piv.len()
        );
        println!("table {w:?} {a} {h} {:?}", grid.concat());
    });
    assert!(cd.is_empty() && v.is_empty());
}
fn inter(mut v: Vec<i64>) -> Vec<i64> {
    let n = v.len();
    for j in 1..n {
        let f = power(j as i64, P - 2);
        for i in (j..n).rev() {
            v[i] = (v[i] - v[i - 1]) * f % P;
        }
    }
    for j in (0..n - 1).rev() {
        for i in j..n - 1 {
            v[i] = (v[i] - v[i + 1] * j as i64) % P;
        }
    }
    for x in &mut v {
        *x = x.rem_euclid(P);
    }
    v
}

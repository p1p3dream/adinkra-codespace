include!("h_factors.rs");
fn shift(a: &Poly) -> Poly {
    let mut c = vec![0; a.len()];
    for &x in a.iter().rev() {
        for i in (1..a.len()).rev() {
            c[i] = (c[i - 1] + 9973 * c[i]) % P;
        }
        c[0] = (x + 9973 * c[0]) % P;
    }
    c
}
fn unit(a: Poly) -> Poly {
    gcd(a, vec![])
}
fn sq(a: &Poly) -> Poly {
    let der = (1..a.len()).map(|i| i as i64 * a[i] % P).collect();
    let q = gcd(a.clone(), der);
    unit(div(a.clone(), &q).0)
}
fn projectors() -> M<(usize, usize), Poly> {
    let mut r = M::new();
    for i in 0..4 {
        for l in std::fs::read_to_string(format!("h-res{i}.log"))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("res "))
        {
            let a = nums(l);
            let x = a[0] as usize;
            let y = a[1] as usize;
            assert!(a.len() > 3 && a.len() <= a[2] as usize + 4);
            let q = unit(a[3..].to_vec());
            assert!(r.insert((x, y), q.clone()).is_none());
            assert!(r.insert((y, x), q).is_none());
        }
    }
    assert_eq!(r.len(), 18614);
    r
}
fn common(f: &Poly, g: &Poly) -> Poly {
    if f.len() <= 1 || g.len() <= 1 {
        return vec![1];
    }
    if g.len() > f.len() {
        gcd(g.clone(), f.clone())
    } else {
        gcd(f.clone(), g.clone())
    }
}
fn main() {
    let shard = std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
    let a = data();
    let (_, rows) = prices();
    let w = a.keys().copied().collect::<Vec<_>>();
    let r = projectors();
    let b = a.values().collect::<Vec<_>>();
    for i in 0..166 {
        if b[i].2.len() < 2 || i % 4 != shard {
            continue;
        }
        let mut pol = vec![vec![]; 166];
        for j in 0..166 {
            if i == j {
                continue;
            }
            if b[j].0.len() > 1 {
                pol[j].push(shift(&b[j].0));
            }
            if b[j].1.len() > 1 {
                pol[j].push(r[&(i, j + 166)].clone());
            }
            if b[j].2.len() > 1 {
                pol[j].push(r[&(i, j)].clone());
            }
            if b[j].4 > 0 {
                pol[j].push(shift(tr(&b[i].2).last().unwrap()));
            }
        }
        let (c, h, js) = rows
            .iter()
            .filter(|(h, row)| {
                ![[0; 5], [1; 5], [2, 2, 0, 0, 0]].contains(h) && row.get(&w[i]).unwrap_or(&0) < &0
            })
            .map(|(h, row)| {
                let j = (0..166)
                    .filter(|&j| row.get(&w[j]).unwrap_or(&0) > &0)
                    .collect::<Vec<_>>();
                let cost = j
                    .iter()
                    .flat_map(|&j| &pol[j])
                    .map(|p| p.len() - 1)
                    .sum::<usize>();
                (cost, h, j)
            })
            .min()
            .unwrap();
        println!("base {i} {h:?} cost {c} partners {js:?}");
        let mut seeds = S::new();
        for &j in &js {
            for p in &pol[j] {
                if p.len() > 1 {
                    seeds.insert(sq(p));
                }
            }
        }
        for (l, s) in seeds.into_iter().enumerate() {
            let mut table = vec![];
            for (k, ps) in pol.iter().enumerate() {
                for f in ps {
                    let q = common(&s, f);
                    if q.len() > 1 {
                        table.push((k, q));
                    }
                }
            }
            let mut prod = vec![1];
            for p in split(table.iter().map(|(_, f)| f)) {
                let mut x = S::from([i]);
                for (k, f) in &table {
                    if div(f.clone(), &p).1.is_empty() {
                        x.insert(*k);
                    }
                }
                assert!(js.iter().any(|j| x.contains(j)));
                let mut v = vec![0; prod.len() + p.len() - 1];
                for (i, &a) in prod.iter().enumerate() {
                    for (j, &b) in p.iter().enumerate() {
                        v[i + j] = (v[i + j] + a * b) % P;
                    }
                }
                prod = v;
                println!("piece {i} {l} {x:?} {p:?}");
            }
            assert_eq!(prod, s);
        }
    }
}

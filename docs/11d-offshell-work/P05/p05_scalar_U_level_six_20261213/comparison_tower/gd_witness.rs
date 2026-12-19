include!("gd_source.rs");
type Terms = Map<(usize, usize, usize), V>;
fn rev(v: &V) -> V {
    let mut d = V::new();
    for (&x, &n) in v {
        let m = x >> 8;
        let mut t = 0;
        let mut a = n;
        for i in 0..16 {
            if m >> i & 1 == 1 {
                let j = 15 - i;
                t |= 1 << j;
                a *= s(i & 10) * s((!t) & ((1 << j) - 1))
            }
        }
        inc(&mut d, x & 255 | ((65535 ^ t) << 8), a)
    }
    d
}
fn fetch(dest: &str, k: usize, w: W) -> Vec<V> {
    let path = format!("{dest}/k{k}-{}{}{}{}.txt", w[0], w[1], w[2], w[3]);
    let file = std::path::Path::new(&path);
    let z: Vec<V> = if file.exists() {
        std::fs::read_to_string(file)
            .unwrap()
            .lines()
            .map(|l| {
                l.split_whitespace()
                    .map(|s| {
                        let (i, v) = s.split_once(':').unwrap();
                        (i.parse().unwrap(), v.parse().unwrap())
                    })
                    .collect()
            })
            .collect()
    } else if k > 8 {
        fetch(dest, 16 - k, w).iter().map(rev).collect()
    } else {
        panic!("absent highest certificate");
    };
    let idx = if w[0] == 1 {
        1
    } else if w[1] == 1 {
        2
    } else {
        3
    };
    let info = std::fs::read_to_string("gd_multiplicities.log").unwrap();
    let mult: usize = info
        .lines()
        .nth(k.min(16 - k))
        .unwrap()
        .split_whitespace()
        .nth(idx + 1)
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(mult, z.len());
    let mut basis = Frame::default();
    for (i, v) in z.iter().enumerate() {
        assert!(basis.push(v.clone(), i));
        for &x in v.keys() {
            assert_eq!(fwt(x), w);
            assert_eq!((x >> 8).count_ones() as usize, k)
        }
        for j in 0..4 {
            assert!(apply(v, |x| act(x, j)).is_empty())
        }
    }
    z
}
// Extract coefficients of the finite root subgroup, without repeated Lie differentiation.
fn det5(a: &Source) -> Terms {
    let mut index = Map::<[u8; 3], V>::new();
    for (h, p) in a.pairs.iter().enumerate() {
        for (&[x, y], &n) in p {
            for z in 0..32u8 {
                let mut w = [x, y, z];
                w.sort();
                inc(index.entry(w).or_default(), 32 * h + z as usize, n as i64)
            }
        }
    }
    let mut all = Terms::new();
    for l in std::fs::read_to_string("row4224_1.tsv").unwrap().lines() {
        let u: Vec<i64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        for set in 0..32usize {
            let r = set.count_ones() as usize;
            let mut k: [u8; 5] = std::array::from_fn(|i| u[i] as u8);
            if (0..5).any(|i| {
                set >> i & 1 != 0
                    && (k[i] & 24 != 24 || (i > 1 && k[i] == k[i - 1] && set >> (i - 1) & 1 == 0))
            }) {
                continue;
            }
            let mut n = u[5];
            for i in 0..5 {
                if set >> i & 1 == 1 {
                    k[i] ^= 24;
                    if i > 0 {
                        let added = (1..=i)
                            .filter(|&j| set >> j & 1 == 1 && k[j] == k[i])
                            .count() as i64;
                        let old = (1..5).filter(|&j| u[j] == k[i] as i64).count() as i64;
                        n = n * (old + added) / added;
                    }
                }
            }
            k[1..].sort();
            for j in 1..5 {
                if j > 1 && k[j] == k[j - 1] {
                    continue;
                }
                let mut v = k[1..].to_vec();
                v.remove(j - 1);
                if let Some(t) = index.get(&[v[0], v[1], v[2]]) {
                    ax(
                        all.entry((r, k[0] as usize, k[j] as usize)).or_default(),
                        t,
                        n,
                    )
                }
            }
        }
    }
    all.retain(|_, a| !a.is_empty());
    for v in all.values_mut() {
        *v = a.frame.coords(std::mem::take(v))
    }
    all
}
fn dual(a: &Source, d: &Terms, h: usize, v: &V) -> V {
    let mut z = V::new();
    let mut cache = Map::<Vec<usize>, V>::from([(vec![], v.clone())]);
    for (&(r, i, j), row) in d {
        for (&l, &f) in row {
            let (b, p) = &a.words[l];
            if h != *b {
                continue;
            }
            for g in 1..=p.len() {
                if !cache.contains_key(&p[..g]) {
                    let x = apply(&cache[&p[..g - 1]], |m| act(m, p[g - 1]));
                    cache.insert(p[..g].to_vec(), x);
                }
            }
            for (&m, &n) in &cache[p] {
                let q = f * n % P;
                if i >= 16 && i + j == 47 {
                    inc(&mut z, (r << 24) | m, q * 2 * s(i & 10))
                }
                if let Some((t, y)) = c(m, i) {
                    if let Some((u, x)) = c(t, j) {
                        inc(&mut z, (r << 24) | u, -x * y * q)
                    }
                }
            }
        }
    }
    z
}
fn cols(l: &str) -> V {
    l.split_whitespace()
        .skip(3)
        .map(|s| {
            let (i, z) = s.split_once(':').unwrap();
            (i.parse().unwrap(), z.parse().unwrap())
        })
        .collect()
}
fn rank(u: &[V], j: usize) -> (usize, i64) {
    let mut a = Map::<usize, Vec<(usize, i64)>>::new();
    for (i, x) in u.iter().enumerate() {
        for (&p, &n) in x {
            let r = p >> 24;
            let h = p & 0xffffff;
            assert!(r <= 3);
            assert_eq!(r + (h >> 8).count_ones() as usize, j - 1);
            assert_eq!(fwt(h), [-3, -3, -3, -3 + 2 * r as i8]);
            a.entry(p).or_default().push((i, n))
        }
    }
    let mut pv = Map::<usize, Vec<i64>>::new();
    let mut det = 1;
    for row in a.into_values().rev() {
        let mut v = vec![0; u.len()];
        for (i, n) in row {
            v[i] = n
        }
        for i in (0..u.len()).rev() {
            let b = v[i];
            if b == 0 {
                continue;
            }
            if let Some(y) = pv.get(&i) {
                for l in 0..=i {
                    v[l] = (v[l] - b * y[l]) % P
                }
            } else {
                det = det * b % P;
                let w = inv(b);
                for x in &mut v {
                    *x = *x * w % P
                }
                pv.insert(i, v);
                break;
            }
        }
    }
    (pv.len(), det.rem_euclid(P))
}
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    let a = source();
    let d = det5(&a);
    assert_eq!(d.len(), 298);
    let mut sum = 0;
    let mut loaded = 0;
    for j in 3..19 {
        let mut u = vec![];
        if j == 5 {
            for h in [15, 13, 14, 11, 12, 7] {
                let (r, w) = a.tops[h];
                for v in fetch(&dir, 5 - r, w) {
                    u.push(dual(&a, &d, h, &v))
                }
            }
            assert_eq!(u.len(), 33);
        } else {
            let names = match j {
                7 | 13 | 15 | 17 => vec!["count"],
                9 => vec!["count", "more"],
                11 => vec!["more"],
                _ => vec!["even"],
            };
            for b in names {
                for l in std::fs::read_to_string(format!("{dir}/{b}{j}.cols"))
                    .unwrap()
                    .lines()
                {
                    assert_eq!(
                        l.split_whitespace()
                            .next()
                            .unwrap()
                            .parse::<usize>()
                            .unwrap(),
                        u.len()
                    );
                    u.push(cols(l));
                    loaded += 1
                }
            }
        }
        let (m, n) = rank(&u, j);
        assert!(n != 0);
        sum += m;
        println!("count {j} cols {} rank {m} pivot product {n}", u.len());
        if j == 5 {
            let mut v = u.clone();
            for col in &mut v {
                col.retain(|p, _| p >> 24 != 0)
            }
            assert!(rank(&v, j).0 < m);
            let mut e = u.clone();
            let val = e.iter_mut().find(|x| !x.is_empty()).unwrap();
            inc(val, 0, 1);
            assert!(val.contains_key(&0));
        }
    }
    assert_eq!(loaded, 938);
    assert_eq!(sum, 445);
    println!("total {sum} archived columns {loaded}");
}

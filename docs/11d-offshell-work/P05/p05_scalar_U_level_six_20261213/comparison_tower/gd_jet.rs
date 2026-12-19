include!("gd_source.rs");
type Terms = Map<(usize, usize, usize), V>;
fn detectors(a: &Source) -> Terms {
    let mut ix = Map::<[u8; 3], Vec<(usize, i64)>>::new();
    for (b, t) in a.pairs.iter().enumerate() {
        for (&[p, q], &n) in t {
            for i in 0..32u8 {
                let mut w = [i, p, q];
                w.sort();
                ix.entry(w)
                    .or_default()
                    .push((b * 32 + i as usize, n as i64))
            }
        }
    }
    let mut rows = Map::<[u8; 5], i128>::new();
    for l in std::fs::read_to_string("row4224_1.tsv").unwrap().lines() {
        let z: Vec<i128> = l.split_whitespace().map(|v| v.parse().unwrap()).collect();
        rows.insert(std::array::from_fn(|i| z[i] as u8), z[5]);
    }
    let mut terms = Terms::new();
    for r in 0..=3 {
        let mut raw = Terms::new();
        let mut next = Map::new();
        for (&v, &b) in &rows {
            for j in 0..5 {
                if j >= 2 && v[j] == v[j - 1] {
                    continue;
                }
                if j > 0 {
                    let mut z = v[1..].to_vec();
                    z.remove(j - 1);
                    if let Some(list) = ix.get(&[z[0], z[1], z[2]]) {
                        let d = raw.entry((r, v[0] as usize, v[j] as usize)).or_default();
                        for &(i, t) in list {
                            inc(d, i, t * b as i64)
                        }
                    }
                }
                if v[j] & 24 == 24 {
                    let mut k = v;
                    k[j] ^= 24;
                    let n = if j == 0 {
                        1
                    } else {
                        k[1..].iter().filter(|&&i| i == k[j]).count()
                    };
                    k[1..].sort();
                    put(&mut next, k, n as i128 * b)
                }
            }
        }
        for (key, v) in raw {
            let w = a.frame.coords(v);
            let (b, i, j) = key;
            for &h in w.keys() {
                assert_eq!(
                    a.tops[a.words[h].0].0 + (i < 16) as usize + (j < 16) as usize,
                    b + 1
                )
            }
            if !w.is_empty() {
                terms.insert(key, w);
            }
        }
        rows = next;
    }
    assert!(rows.is_empty());
    terms
}
type Col = Map<(usize, usize), i128>;
fn image(a: &Source, d: &Terms, h: usize, v: &V) -> V {
    let mut cache = Map::<Vec<usize>, V>::from([(vec![], v.clone())]);
    let mut out = V::new();
    for (&(r, i, j), ts) in d {
        for (&l, &f) in ts {
            let (g, p) = &a.words[l];
            if *g != h {
                continue;
            }
            for k in 1..=p.len() {
                if !cache.contains_key(&p[..k]) {
                    let b = apply(&cache[&p[..k - 1]], |x| act(x, p[k - 1]));
                    cache.insert(p[..k].to_vec(), b);
                }
            }
            for (&x, &n) in &cache[p] {
                if let Some((u, b)) = c(x, j) {
                    if let Some((y, z)) = c(u, i) {
                        inc(&mut out, (r << 24) | y, n * f % P * b * z)
                    }
                }
            }
        }
    }
    out
}
fn slots(k: usize, w: W) -> Vec<usize> {
    let mut v = vec![];
    let mut z = (1usize << k) - 1;
    while z < 65536 {
        for i in 0..256 {
            let a = 256 * z + i;
            if fwt(a) == w {
                v.push(a)
            }
        }
        if z == 0 {
            break;
        }
        let u = z & z.wrapping_neg();
        let b = z + u;
        z = b + (((b ^ z) / u) >> 2)
    }
    v
}
fn main() {
    let a = source();
    let d = detectors(&a);
    println!("detectors {}", d.len());
    let args: Vec<_> = std::env::args().collect();
    let count: usize = args[1].parse().unwrap();
    let dest = &args[2];
    let mut b = Frame::default();
    let mut id = 0;
    let mut requests = Map::new();
    for (h, &(r, w)) in a.tops.iter().enumerate() {
        if r <= count {
            let k = count - r;
            if k <= 16 {
                requests.entry((k, w)).or_insert(vec![]).push(h)
            }
        }
    }
    let mut list: Vec<_> = requests
        .into_iter()
        .map(|((k, w), hs)| (slots(k, w), k, w, hs))
        .collect();
    list.sort_by_key(|t| t.0.len());
    for (cols, k, w, hs) in list {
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
        } else {
            println!("start k{k} {w:?} raw {}", cols.len());
            let (z, cost) = null(&cols, act);
            let mut s = String::new();
            use std::fmt::Write;
            for v in &z {
                for (i, n) in v {
                    write!(s, "{i}:{n} ").unwrap()
                }
                s.push('\n')
            }
            std::fs::write(file, s).unwrap();
            println!("cost {cost}");
            z
        };
        for h in hs {
            for v in &z {
                let r = image(&a, &d, h, v);
                assert!(r
                    .keys()
                    .all(|i| ((i & 0xffffff) >> 8).count_ones() as usize + (i >> 24) == count - 1));
                b.push(r, id);
                id += 1;
            }
        }
        println!(
            "k{k} {w:?} mult {} columns {id} rank {}",
            z.len(),
            b.0.len()
        );
        if b.0.len() == args[3].parse::<usize>().unwrap() {
            break;
        }
    }
}

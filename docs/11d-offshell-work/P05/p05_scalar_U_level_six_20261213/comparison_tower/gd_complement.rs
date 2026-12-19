include!("gd_source.rs");
include!("gd_sparse.rs");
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
        let cols = slots(k, w);
        println!("start k{k} {w:?} raw {}", cols.len());
        let (z, cost) = sparse(&cols);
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
fn main() {
    let a = source();
    let d = detectors(&a);
    let args: Vec<_> = std::env::args().collect();
    let count: usize = args[1].parse().unwrap();
    let dest = &args[2];
    let bound = [0,0,0,2,6,12,22,32,42,52,56,56,52,42,32,22,12,6,2,0][count];
    let mut b = Frame::default();
    let mut id = 0;
    if count == 9 {
        let data = std::fs::read_to_string(format!("{dest}/count9.cols")).unwrap();
        for row in data.lines() {
            let mut it = row.split_whitespace();
            assert_eq!(it.next().unwrap().parse::<usize>().unwrap(), id);
            let v = it
                .skip(2)
                .map(|s| {
                    let (i, n) = s.split_once(':').unwrap();
                    (i.parse().unwrap(), n.parse().unwrap())
                })
                .collect();
            b.push(v, id);
            id += 1
        }
        assert_eq!((id, b.0.len()), (35, 29));
        println!("prefix {id} rank {}", b.0.len());
    }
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
        .map(|((k, w), hs)| (k.min(16 - k), w, k, hs))
        .collect();
    list.sort_by_key(|(q, w, _, _)| (*q as i32 * 3 - (w[0] + w[1]) as i32, *q, *w));
    use std::io::Write;
    let mut stream = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(format!("{dest}/even{count}.cols"))
        .unwrap();
    for (_, w, k, hs) in list {
        if count == 9 && (k == 6 || (k == 7 && w == [3, 3, 1, 1])) {
            continue;
        }
        let z = fetch(dest, k, w);
        for h in hs {
            for (j, v) in z.iter().enumerate() {
                let r = image(&a, &d, h, v);
                assert!(r
                    .keys()
                    .all(|i| ((i & 0xffffff) >> 8).count_ones() as usize + (i >> 24) == count - 1));
                write!(stream, "{id} {h} {j}").unwrap();
                for (i, v) in &r {
                    write!(stream, " {i}:{v}").unwrap()
                }
                writeln!(stream).unwrap();
                b.push(r, id);
                id += 1;
            }
        }
        println!(
            "k{k} {w:?} mult {} columns {id} rank {}",
            z.len(),
            b.0.len()
        );
        assert!(b.0.len() <= bound);
        if b.0.len() == bound {
            break;
        }
    }
    println!("count {count} achieved {} target {bound}", b.0.len());
}

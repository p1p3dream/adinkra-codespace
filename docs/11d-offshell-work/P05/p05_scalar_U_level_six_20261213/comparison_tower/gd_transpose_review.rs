// Reconstruct only the minor rows. Never form a detector column from a saved output.
mod review {
    include!("gd_witness.rs");
    fn back(y: usize, i: usize) -> Option<(usize, i64)> {
        let bit = if i < 16 {
            8 + i
        } else if i < 24 {
            i - 16
        } else {
            31 - i
        };
        let x = y ^ (1 << bit);
        c(x, i).map(|(z, n)| {
            assert_eq!(y, z);
            (x, n)
        })
    }
    // Pull one scalar functional through one lowering step in the word tree.
    fn past(z: &mut V, y: usize, j: usize, f: i64) {
        for i in 0..16 {
            if let Some((l, b)) = letter(i, j) {
                let m = 1 << (8 + i);
                let n = 1 << (8 + l);
                if y & n != 0 && y & m == 0 {
                    let v = y ^ n;
                    inc(z, v ^ m, b * f * s(v & (n - 1)) * s(v & (m - 1)))
                }
                if let Some((v, q)) = back(y, i + 16) {
                    if let Some((x, t)) = back(v, 31 - l) {
                        let sgn = -letter(i + 16, j).unwrap().1 * s(l & 10);
                        inc(z, x, (sgn * q * t * f % P) * 536870912)
                    }
                }
            }
        }
    }
    fn insert(base: &mut Map<usize, Vec<i64>>, mut v: Vec<i64>) -> bool {
        for j in 0..v.len() {
            let e = v[j];
            if e == 0 {
                continue;
            }
            if let Some(u) = base.get(&j) {
                for k in j..v.len() {
                    v[k] = (v[k] - e * u[k]) % P;
                }
            } else {
                let r = inv(e);
                for a in &mut v {
                    *a = *a * r % P;
                }
                base.insert(j, v);
                return true;
            }
        }
        false
    }
    pub fn audit() {
        let dir = std::env::args().nth(1).unwrap();
        let a = source();
        let d = det5(&a);
        assert_eq!(d.len(), 298);
        let mut index = Map::new();
        let parent = a
            .words
            .iter()
            .enumerate()
            .map(|(i, (h, p))| {
                let mut key = p.clone();
                let edge = key.pop().map(|j| (index[&(*h, key)], j));
                assert!(index.insert((*h, p.clone()), i).is_none());
                edge
            })
            .collect::<Vec<Option<(usize, usize)>>>();
        let mut total = 0;
        let mut checks = 0;
        let mut seen = 0;
        for count in 3..=18usize {
            let mut labels = vec![];
            let mut outputs = vec![];
            let mut banks = Map::new();
            if count == 5 {
                for h in [15, 13, 14, 11, 12, 7] {
                    let (r, w) = a.tops[h];
                    let bank = fetch(&dir, count - r, w);
                    for (j, v) in bank.iter().enumerate() {
                        labels.push((h, j));
                        outputs.push(dual(&a, &d, h, v));
                    }
                    banks.insert(h, bank);
                }
            } else {
                let files = match count {
                    7 | 13 | 15 | 17 => vec!["count"],
                    9 => vec!["count", "more"],
                    11 => vec!["more"],
                    _ => vec!["even"],
                };
                for stem in files {
                    for line in std::fs::read_to_string(format!("{dir}/{stem}{count}.cols"))
                        .unwrap()
                        .lines()
                    {
                        let mut parts =
                            line.split_whitespace().map(|s| s.parse::<usize>().unwrap());
                        assert_eq!(parts.next(), Some(labels.len()));
                        let h = parts.next().unwrap();
                        let j = parts.next().unwrap();
                        let (r, w) = a.tops[h];
                        let bank = banks.entry(h).or_insert_with(|| fetch(&dir, count - r, w));
                        assert!(j < bank.len() && !labels.contains(&(h, j)));
                        labels.push((h, j));
                        outputs.push(cols(line));
                    }
                }
                seen += outputs.len();
            }
            let mut rows = Map::<usize, Vec<i64>>::new();
            for (i, v) in outputs.iter().enumerate() {
                for (&k, &q) in v {
                    rows.entry(k).or_insert_with(|| vec![0; labels.len()])[i] = q
                }
            }
            let mut base = Map::new();
            let mut rebuilt = Map::new();
            for (p, saved) in rows {
                if !insert(&mut base, saved.clone()) {
                    continue;
                }
                let r = p >> 24;
                let y = p & 0xffffff;
                assert!(r <= 3 && r + (y >> 8).count_ones() as usize == count - 1);
                assert_eq!(fwt(y), [-3, -3, -3, -3 + 2 * r as i8]);
                let mut stack = vec![V::new(); a.words.len()];
                let mut out = vec![0; labels.len()];
                for (&(k, i, j), b) in &d {
                    if k != r {
                        continue;
                    }
                    if let Some((u, t)) = back(y, i) {
                        if let Some((x, q)) = back(u, j) {
                            for (&l, &n) in b {
                                if banks.contains_key(&a.words[l].0) {
                                    inc(&mut stack[l], x, t * q * n)
                                }
                            }
                        }
                    }
                }
                for l in (0..a.words.len()).rev() {
                    let row = std::mem::take(&mut stack[l]);
                    if row.is_empty() {
                        continue;
                    }
                    if let Some((b, j)) = parent[l] {
                        assert!(b < l);
                        for (x, n) in row {
                            past(&mut stack[b], x, j, n)
                        }
                    } else {
                        let h = a.words[l].0;
                        for (i, &(u, j)) in labels.iter().enumerate() {
                            if h != u {
                                continue;
                            }
                            let bank = &banks[&h][j];
                            for (&x, &n) in &row {
                                if let Some(t) = bank.get(&x) {
                                    out[i] = (out[i] + t * n) % P;
                                }
                            }
                        }
                    }
                }
                for (i, &e) in out.iter().enumerate() {
                    let fac = if count == 5 { 1 } else { [1, 1, 2, 6][r] };
                    assert_eq!(
                        (e * fac - saved[i]) % P,
                        0,
                        "count {count} row {p} label {:?}",
                        labels[i]
                    );
                    checks += 1
                }
                assert!(insert(&mut rebuilt, out));
            }
            let want = [2, 6, 12, 22, 32, 42, 52, 56, 56, 51, 41, 31, 22, 12, 6, 2][count - 3];
            assert_eq!(rebuilt.len(), want);
            println!("count {count} cols {} verified rows {want}", labels.len());
            total += want;
        }
        assert_eq!((total, seen), (445, 938));
        println!(
            "total {total} columns checked {} entries {checks}",
            seen + 33
        );
    }
}
fn main() {
    review::audit()
}

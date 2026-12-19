mod ward {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_vacuum_transport_20261209/src/main.rs");
    use serde_json::Value;
    use std::process::Command;
    const SEED: &str = "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
    const TABS: &str = "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1";
    fn pow(mut x: i64, mut n: i64) -> i64 {
        let mut y = 1;
        while n != 0 {
            if n & 1 != 0 {
                y = f(y * x);
            }
            x = f(x * x);
            n >>= 1;
        }
        y
    }
    fn low(m: u16, i: usize) -> u32 {
        (m & ((1u16 << i) - 1)).count_ones()
    }
    fn hg(i: usize) -> i64 {
        H[i.min(15 - i)]
    }
    // Right annihilation at the least occupied bit, solved directly for a normalized vacuum state.
    fn embed(t0: u8, upar: u32) -> Vec<i64> {
        let mut out = vec![0; 65536];
        out[0] = 1;
        for m in 1..=u16::MAX {
            let i = m.trailing_zeros() as usize;
            let p = 15 - i;
            let n = m ^ (1 << i);
            let w = t0 ^ fold(m);
            let before = t0 ^ fold(n);
            let two = if n & (1 << p) != 0 {
                -out[(n ^ (1 << p)) as usize] * sg(low(n, p) + low(n, i)) * hg(p)
            } else {
                0
            };
            let one = if let Some((v, c)) = gamma(p, before) {
                assert_eq!(v, w);
                out[n as usize] * C * c * sg(w.count_ones() + upar + low(n, i)) * hg(p)
            } else {
                0
            };
            out[m as usize] = f(one + two);
        }
        out
    }
    // Coefficient of the theta-zero projected leaf from the ordered annihilator equations.
    fn readout(t: u8, upar: u32) -> Vec<i64> {
        let mut z = vec![0; 65536];
        z[0] = 61153;
        assert_eq!(f(65536 * z[0]), 1);
        for m in 1..=u16::MAX {
            let j = m.trailing_zeros() as usize;
            let k = 15 - j;
            let n = m ^ (1 << j);
            let w = t ^ fold(m);
            let p = sg(w.count_ones() + upar);
            let h = hg(j);
            let other = if n & (1 << k) != 0 {
                p * h * sg(low(n, k)) * z[(n ^ (1 << k)) as usize]
            } else {
                0
            };
            let g = gamma(j, w).map(|(_, c)| c).unwrap_or(0);
            z[m as usize] = f(-(other + C * g * z[n as usize]) * p * sg(low(n, j)));
        }
        z
    }
    type Phys = Map<(u8, u16), i64>;
    fn ins(a: &mut Phys, k: (u8, u16), x: i64) {
        let n = f(a.get(&k).copied().unwrap_or(0) + x);
        if n == 0 {
            a.remove(&k);
        } else {
            a.insert(k, n);
        }
    }
    fn native_creator(x: &Phys, j: usize, upar: u32) -> Phys {
        let p = 15 - j;
        let mut z = Map::new();
        for (&(w, m), &x) in x {
            let s = sg(w.count_ones() + upar);
            if m & (1 << j) == 0 {
                ins(&mut z, (w, m ^ (1 << j)), x * s * sg(low(m, j)));
            }
            if m & (1 << p) != 0 {
                ins(&mut z, (w, m ^ (1 << p)), x * s * sg(low(m, p)) * hg(j));
            }
            if let Some((v, g)) = gamma(j, w) {
                ins(&mut z, (v, m), x * C * g);
            }
        }
        z
    }
    fn ctrl() -> usize {
        let mut checks = 0;
        let mut ex = Exterior::default();
        for (t, up) in [(0u8, 0u32), (75, 1)] {
            let zz = embed(t, up);
            assert_eq!(zz[65535], f(sg(t.count_ones())));
            let p: Phys = zz
                .iter()
                .enumerate()
                .filter(|(_, v)| **v != 0)
                .map(|(m, &x)| ((t ^ fold(m as u16), m as u16), x))
                .collect();
            for word in [
                1u16,
                0x8001 | 2,
                0x8001 | 0x4002 | 4,
                0x8001 | 0x4002 | 0x2004 | 8,
            ] {
                let mut live = p.clone();
                for j in (0..16).rev() {
                    if (word >> j) & 1 != 0 {
                        live = native_creator(&live, j, up);
                    }
                }
                for (m, &v) in zz.iter().enumerate() {
                    let w = t ^ fold(m as u16);
                    let k = (w ^ fold(word), m as u16);
                    assert_eq!(
                        live.remove(&k).unwrap_or(0),
                        f(v * ex.charge(word, w)),
                        "word {word} m {m}"
                    );
                    checks += 1;
                }
                assert!(live.is_empty());
            }
        }
        checks
    }
    struct Scan<'a> {
        b: &'a [u8],
        i: usize,
    }
    impl Scan<'_> {
        fn ch(&self) -> u8 {
            self.b[self.i]
        }
        fn eat(&mut self, c: u8) {
            assert_eq!(self.ch(), c);
            self.i += 1;
        }
        fn int(&mut self) -> i64 {
            let mut sg = 1;
            if self.ch() == b'-' {
                sg = -1;
                self.i += 1;
            }
            assert!(self.ch().is_ascii_digit());
            let mut x = 0;
            while self.ch().is_ascii_digit() {
                x = f(10 * x + i64::from(self.ch() - b'0'));
                self.i += 1;
            }
            f(sg * x)
        }
    }
    struct Seed {
        a: Map<(u8, u8, u8), Vec<(u16, i64)>>,
        dp: Map<(u8, u32), Vec<i64>>,
        cache: Map<Key, i64>,
        visits: usize,
    }
    impl Seed {
        fn read(p: &str) -> Self {
            let data = exact(p, SEED);
            drop(data);
            let q = Command::new("gzip").args(["-dc", p]).output().unwrap();
            assert!(q.status.success());
            let b = &q.stdout;
            let needle = b"\"entries\":[";
            let mut s = Scan {
                b,
                i: b.windows(needle.len()).position(|w| w == needle).unwrap() + needle.len(),
            };
            let mut n = 0;
            let mut a = Map::<_, Vec<_>>::new();
            while s.ch() == b'[' {
                s.eat(b'[');
                let o = s.int();
                s.eat(b',');
                let r = s.int();
                s.eat(b',');
                let u = s.int();
                s.eat(b',');
                s.eat(b'[');
                let mut m = 0u16;
                while s.ch() != b']' {
                    let i = s.int();
                    assert!(i < 16 && m & (1 << i) == 0);
                    m |= 1 << i;
                    if s.ch() != b',' {
                        break;
                    }
                    s.eat(b',');
                }
                s.eat(b']');
                s.eat(b',');
                let x = s.int();
                s.eat(b',');
                let y = s.int();
                s.eat(b']');
                assert_ne!(y, 0);
                assert_eq!(f(2 * o), f(r + 11 - i64::from(m.count_ones())));
                assert!((0..=4).contains(&r) && (0..256).contains(&u));
                a.entry((r as u8, u as u8, fold(m)))
                    .or_default()
                    .push((m, f(x * pow(y, P - 2))));
                n += 1;
                if s.ch() != b',' {
                    break;
                }
                s.eat(b',');
            }
            s.eat(b']');
            assert_eq!(n, 216712);
            Self {
                a,
                dp: Map::new(),
                cache: Map::new(),
                visits: 0,
            }
        }
        fn val(&mut self, k: Key) -> i64 {
            if let Some(&x) = self.cache.get(&k) {
                return x;
            }
            let [r, t, u, w] = k;
            let mut z = 0;
            if let Some(v) = self.a.get(&(r, u, t ^ w)) {
                let a = self
                    .dp
                    .entry((t, u.count_ones() % 2))
                    .or_insert_with(|| readout(t, u.count_ones() % 2));
                for &(m, x) in v {
                    z = f(z + a[m as usize] * x);
                    self.visits += 1;
                }
            }
            self.cache.insert(k, z);
            z
        }
    }
    fn rows(p: &Value, allowed: [u16; 2]) -> Vec<[u16; 4]> {
        let v: Vec<[u16; 4]> = serde_json::from_value(p["rows"].clone()).unwrap();
        let mut s = BTreeSet::new();
        assert!(!v.is_empty());
        for &[r, t, u, m] in &v {
            assert!(
                allowed.contains(&(r + 16 - m.count_ones() as u16))
                    && r <= 4
                    && t < 256
                    && u < 256
                    && s.insert([r, t, u, m])
            );
        }
        v
    }
    pub fn go() {
        let a: Vec<_> = env::args().collect();
        let odd = ctrl();
        if a.get(1).is_some_and(|x| x == "--self-test") {
            println!(
                "{}",
                json!({"odd_creator_literal_cell_checks":odd,"seed_reads":0})
            );
            return;
        }
        assert_eq!(
            (13..=15).contains(&a.len()),
            true,
            "TABLES TRANSPORT TRANSPORT_SHA SEED PRODUCER PRODUCER_SHA SOURCE_EXPORT POSITIONS POSITIONS_SHA REPRESENTATION PROFILE PROFILE_SHA"
        );
        let table: Tables = serde_json::from_slice(&exact(&a[1], TABS)).unwrap();
        let tr = exact(&a[2], &a[3]);
        let prod = exact(&a[5], &a[6]);
        let p: Value = serde_json::from_slice(&prod).unwrap();
        let points = rows(&p, if a.len() >= 14 { assert_eq!(a[13], "boost"); [0, 2] } else { [1, 3] });
        let pos = exact(&a[8], &a[9]);
        assert_eq!(p["sites_sha"], a[9].as_str());
        assert_eq!(p["transport_sha"], a[3].as_str());
        assert_eq!(p["prime"], P);
        assert_eq!(p["seed"], SEED);
        assert_eq!(p["tables"], TABS);
        let admitted: Vec<[u16; 4]> = std::str::from_utf8(&pos)
            .unwrap()
            .lines()
            .map(|l| {
                l.split_ascii_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap()
            })
            .collect();
        assert_eq!(points, admitted);
        assert!(!points.is_empty() && points.len() <= 480);

        let names: Vec<String> = serde_json::from_value(p["columns"].clone()).unwrap();
        let target = a[10].as_str();
        let profile = exact(&a[11], &a[12]);
        let pr: Value = serde_json::from_slice(&profile).unwrap();
        assert_eq!(pr["schema"], "p05-91-181-audit-profile-v1");
        let recognized: Vec<(usize, usize)> = serde_json::from_value(pr[target].clone()).unwrap();
        let from_id = |id: &str| {
            id.strip_prefix('j')
                .unwrap()
                .split('-')
                .next()
                .unwrap()
                .parse::<usize>()
                .unwrap()
        };
        let grade = from_id(&names[0]);
        let n = recognized.iter().find(|&(g, _)| *g == grade).unwrap().1;
        assert_eq!(names.len(), n);
        assert!(names.iter().all(|x| from_id(x) == grade));

        assert!(names.windows(2).all(|w| w[0] < w[1]));
        let archived: Vec<Vec<i64>> = serde_json::from_value(p["matrix"].clone()).unwrap();
        assert_eq!(archived.len(), points.len());
        assert!(archived.iter().all(|v| v.len() == names.len()));
        let mut st = std::str::from_utf8(&tr).unwrap().lines();
        assert_eq!(
            st.next().unwrap(),
            "map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521"
        );
        let mut groups = Map::<String, Vec<Entry>>::new();
        let mut sig = Map::new();
        let mut uniq = BTreeSet::new();
        for l in st {
            let (id, rest) = l.split_once('\t').unwrap();
            let [e, m, w, d, x] = rest
                .split('\t')
                .map(|y| y.parse::<i64>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            assert!(
                [-1, 1].contains(&e)
                    && (0..256).contains(&w)
                    && (-1..9).contains(&d)
                    && (1..P).contains(&x)
            );
            let m = u16::try_from(m).unwrap();
            let deg = m.count_ones();
            assert_eq!(deg as usize, grade);
            let geo = id.split('-').nth(1).unwrap();
            assert_eq!(
                e,
                match geo {
                    "g0" => 1,
                    "g1" => -1,
                    _ => panic!("geometry id"),
                }
            );
            assert!(uniq.insert((id, e, m, w, d)));
            assert_eq!(*sig.entry(id).or_insert((e, deg)), (e, deg));
            groups.entry(id.to_string()).or_default().push(Entry {
                rail: usize::from(e > 0),
                mask: m,
                w: w as u8,
                a: d,
                coeff: x,
            });
        }
        if a.len() == 15 {
            let (path, sha) = a[14].rsplit_once(":").unwrap();
            let doc: Value = serde_json::from_slice(&exact(path, sha)).unwrap();
            let ids: BTreeSet<_> = doc["maps"].as_array().unwrap().iter().map(|m| {
                let id = m["map_id"].as_str().unwrap();
                if m["terms"] == 0 { assert!(groups.insert(id.to_string(), vec![]).is_none()); }
                else { assert!(groups.contains_key(id)); }
                id.to_string()
            }).collect();
            assert!(ids.iter().eq(names.iter()));
        }
        assert!(groups.keys().eq(names.iter()));
        let output = std::path::Path::new(&a[7]);
        fs::create_dir(output).unwrap();
        let mut seed = Seed::read(&a[4]);
        let mut exterior = Exterior::default();
        let mut emb = Map::new();
        let mut cv = Map::new();
        let mut proof = vec![];
        let mut mat = vec![];
        for (ri, &[r, t, u, m]) in points.iter().enumerate() {
            let (r, t, u) = (r as u8, t as u8, u as u8);
            let mut line = vec![];
            let mut derivative_cache = HashMap::<(i64, u8, u8), Row>::new();
            for (ci, id) in names.iter().enumerate() {
                let mut signed = Row::new();
                let mut supported = 0;
                let mut atoms = Map::<(usize, u8, u8, i64), i64>::new();
                for z in &groups[id] {
                    let tp = t ^ fold(z.mask);
                    let c = *cv
                        .entry((z.mask, tp))
                        .or_insert_with(|| exterior.charge(z.mask, tp));
                    if c == 0 {
                        continue;
                    }
                    let t0 = tp ^ fold(m);
                    let v = emb
                        .entry((t0, u.count_ones() % 2))
                        .or_insert_with(|| embed(t0, u.count_ones() % 2))[m as usize];
                    if v == 0 {
                        continue;
                    }
                    supported += 1;
                    let h = f(f(f(z.coeff * c) * v) * HALF);
                    let key = (z.rail, t0, z.w, z.a);
                    let entry = atoms.entry(key).or_default();
                    *entry = f(*entry + h);
                }
                for ((rail, t0, w, d), h) in atoms {
                    if h == 0 {
                        continue;
                    }
                    let eps = 2 * rail as i64 - 1;
                    for (&k, &b) in derivative_cache
                        .entry((d, t0, w))
                        .or_insert_with(|| table.derivative(d, [r, t0, u, w]))
                        .iter()
                    {
                        let x = f(h * b);
                        let (j, phase) = table.center(k);
                        add(&mut signed, k, x);
                        add(&mut signed, j, f(eps * C * phase) * x);
                    }
                }
                let y = signed.iter().fold(0, |v, (&k, &w)| f(v + w * seed.val(k)));
                assert_eq!(y, archived[ri][ci], "producer mismatch at {ri} {id}");
                let mut bytes = vec![];
                for (k, x) in signed {
                    bytes.extend(k);
                    bytes.extend((x as u16).to_le_bytes());
                }
                let fname = format!("{ri:03}-{ci:02}.bin");
                fs::write(output.join(&fname), &bytes).unwrap();
                proof.push(json!({"row":ri,"col":ci,"name":id,"path":fname,"weight_sha":hash(&bytes),"weights":bytes.len()/6,"supported_transport_terms":supported,"signed":y}));
                line.push(y);
            }
            mat.push(line);
        }
        let q = json!({"schema":"p05-91-181-independent-signed-numeric-v1","representation":target,"profile_sha":hash(&profile),"producer_sha":hash(&prod),"positions_sha":hash(&pos),"transport_sha":hash(&tr),"seed_sha":SEED,"tables_sha":TABS,"rows":points,"columns":names,"matrix":mat,"stencils":proof,"odd_creator_literal_cell_checks":odd,"leaf_cache":seed.cache.len(),"seed_term_visits":seed.visits});
        let b = serde_json::to_vec(&q).unwrap();
        let tmp = output.join("receipt.json.tmp");
        fs::write(&tmp, &b).unwrap();
        fs::rename(&tmp, output.join("receipt.json")).unwrap();
        println!("{}", hash(&b));
    }
}
fn main() {
    ward::go();
}

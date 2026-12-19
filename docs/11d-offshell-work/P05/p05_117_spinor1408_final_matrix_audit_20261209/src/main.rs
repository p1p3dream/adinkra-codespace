use num_bigint::BigInt;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as M, BTreeSet as S},
    env, fs,
    path::Path,
};
const P: i64 = 65521;
type Point = [u8; 3];
fn h(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn read(p: &Path) -> (Value, String) {
    let x = fs::read(p).unwrap();
    (serde_json::from_slice(&x).unwrap(), h(&x))
}
fn md(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn pow(mut x: i64, mut n: i64) -> i64 {
    let mut y = 1;
    while n != 0 {
        if n & 1 != 0 {
            y = md(y * x);
        }
        x = md(x * x);
        n >>= 1;
    }
    y
}
fn nn(x: &Value) -> i64 {
    x.as_i64().unwrap()
}
fn bareiss(a: &[Vec<i64>]) -> (BigInt, usize) {
    let n = a.len();
    assert!(n > 0 && a.iter().all(|r| r.len() == n));
    let mut a: Vec<Vec<BigInt>> = a
        .iter()
        .map(|r| r.iter().map(|&x| BigInt::from(x)).collect())
        .collect();
    let z = BigInt::from(0);
    let mut prev = BigInt::from(1);
    let mut sign = 1;
    let mut exact = 0;
    for k in 0..n - 1 {
        let i = (k..n)
            .filter(|&i| a[i][k] != z)
            .min_by_key(|&i| a[i][k].bits())
            .expect("zero Bareiss rank");
        if i != k {
            a.swap(i, k);
            sign = -sign;
        }
        let pivot = a[k][k].clone();
        for i in k + 1..n {
            for j in k + 1..n {
                let x = &pivot * &a[i][j] - &a[i][k] * &a[k][j];
                assert_eq!(&x % &prev, z, "nonexact Bareiss");
                a[i][j] = x / &prev;
                exact += 1;
            }
            a[i][k] = z.clone();
        }
        prev = pivot;
    }
    (a[n - 1][n - 1].clone() * sign, exact)
}
// Pivot in reverse column order and scan available rows from the bottom.
fn rank(a: &[Vec<i64>]) -> (Vec<usize>, Vec<usize>, i64) {
    let (nr, nc) = (a.len(), a[0].len());
    let mut q = a.to_vec();
    let mut r: Vec<_> = (0..nr).collect();
    let mut cs = vec![];
    let mut at = 0;
    for j in (0..nc).rev() {
        let Some(i) = (at..nr).rev().find(|&i| q[i][j] != 0) else {
            continue;
        };
        r.swap(at, i);
        q.swap(at, i);
        let iv = pow(q[at][j], P - 2);
        for i in at + 1..nr {
            let x = md(iv * q[i][j]);
            for k in 0..=j {
                q[i][k] = md(q[i][k] - x * q[at][k]);
            }
        }
        cs.push(j);
        at += 1;
        if at == nr {
            break;
        }
    }
    let mut rs = r[..at].to_vec();
    rs.sort_unstable();
    cs.sort_unstable();
    let x: Vec<Vec<_>> = rs
        .iter()
        .map(|&r| cs.iter().map(|&c| a[r][c]).collect())
        .collect();
    // Separate straightforward modular determinant on fixed selected minor.
    let mut b = x;
    let mut det = 1;
    for k in 0..b.len() {
        let i = (k..b.len()).find(|&i| b[i][k] != 0).unwrap();
        if i != k {
            b.swap(i, k);
            det = md(-det);
        }
        let v = b[k][k];
        det = md(det * v);
        let inv = pow(v, P - 2);
        for i in k + 1..b.len() {
            let f = md(inv * b[i][k]);
            for j in k..b.len() {
                b[i][j] = md(b[i][j] - f * b[k][j]);
            }
        }
    }
    (rs, cs, det)
}
fn kernel(a: &[Vec<i64>]) -> (Vec<usize>, Vec<Vec<i64>>) {
    let mut b = a.to_vec();
    let (m, n) = (b.len(), b[0].len());
    let mut piv = vec![];
    for j in 0..n {
        let k = piv.len();
        let Some(i) = (k..m).find(|&i| b[i][j] != 0) else {
            continue;
        };
        b.swap(i, k);
        let f = pow(b[k][j], P - 2);
        for x in &mut b[k] {
            *x = md(*x * f);
        }
        for i in 0..m {
            if i != k {
                let f = b[i][j];
                for z in j..n {
                    b[i][z] = md(b[i][z] - f * b[k][z]);
                }
            }
        }
        piv.push(j);
    }
    let free: Vec<_> = (0..n).filter(|i| !piv.contains(i)).collect();
    let k: Vec<_> = free
        .iter()
        .map(|&f| {
            let mut v = vec![0; n];
            v[f] = 1;
            for (i, &j) in piv.iter().enumerate() {
                v[j] = md(-b[i][f]);
            }
            for row in a {
                assert_eq!(md(row.iter().zip(&v).map(|(x, y)| x * y).sum()), 0);
            }
            v
        })
        .collect();
    (free, k)
}
fn main() {
    let args: Vec<_> = env::args().collect();
    let dir = Path::new(&args[1]);
    let binding = fs::read_to_string(&args[2]).unwrap();
    let mut cols = vec!["vac:straight".into(), "vac:center".into()];
    let mut table = M::<Point, M<String, i64>>::new();
    let mut outer = vec![];
    let mut infos = vec![];
    let mut orders = M::<usize, Vec<Point>>::new();
    let mut different = S::new();
    let mut batches = S::new();
    let mut gradeinfo = M::new();
    let mut repeated = 0;
    for l in binding.lines().filter(|s| !s.is_empty()) {
        let s: Vec<_> = l.split_whitespace().collect();
        assert_eq!(s.len(), 4);
        let (a, ah) = read(&dir.join(s[1]));
        assert_eq!(ah, s[2]);
        assert!(different.insert(ah.clone()));
        assert_eq!(nn(&a["prime"]), P);
        assert_eq!(
            a["seed"],
            "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
        );
        assert_eq!(a["columns"], json!(["straight vacuum", "c center vacuum"]));
        let (leaf, lh) = read(&dir.join(s[3]));
        assert_eq!(a["source_manifest_sha"], lh);
        assert_eq!(nn(&leaf["seed_reads"]), 0);
        let transport = leaf["transport_sha"].as_str().unwrap();
        assert_eq!(transport.len(), 64);
        let bp = s[1].replace("-audit.json", "-batch.json");
        let (b, bh) = read(&dir.join(&bp));
        assert_eq!(a["production_sha"], bh);
        assert!(batches.insert(bh.clone()));
        let sites: Vec<Point> = serde_json::from_value(a["source_rows"].clone()).unwrap();
        assert!([18, 24].contains(&sites.len()));
        assert_eq!(sites.iter().copied().collect::<S<_>>().len(), sites.len());
        match orders.insert(sites.len(), sites.clone()) {
            Some(t) => assert_eq!(t, sites),
            None => outer.extend(sites.iter().copied()),
        }
        let ids: Vec<String> = serde_json::from_value(a["appended_columns"].clone()).unwrap();
        assert_eq!(ids.iter().collect::<S<_>>().len(), ids.len());
        assert_eq!(b["template"], transport);
        assert_eq!(b["seed"], a["seed"]);
        assert_eq!(b["prime"], a["prime"]);
        let batch_ids: Vec<_> = b["new_map_reductions"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| r["id"].as_str().unwrap())
            .collect();
        assert_eq!(
            batch_ids,
            ids.iter().map(|s| s.as_str()).collect::<Vec<_>>()
        );
        let exp = match s[0] {
            "j2" => 8,
            "j4" => 13,
            "j6" => 12,
            "j8" => 5,
            _ => panic!(),
        };
        assert_eq!(ids.len(), exp);
        let mut sources = M::<Point, Vec<String>>::new();
        for r in leaf["results"].as_array().unwrap() {
            let p: Point = serde_json::from_value(r["r_t_u"].clone()).unwrap();
            sources
                .entry(p)
                .or_default()
                .push(r["map_id"].as_str().unwrap().to_owned());
        }
        assert_eq!(sources.len(), sites.len());
        for p in &sites {
            let mut q = sources[p].clone();
            q.sort_unstable();
            let mut v = ids.clone();
            v.sort_unstable();
            assert_eq!(q, v);
        }
        let names: Vec<_> = ids
            .iter()
            .map(|x| format!("{}:{transport}:{x}", s[0]))
            .collect();
        if let Some(z) = gradeinfo.insert(s[0].to_owned(), names.clone()) {
            assert_eq!(z, names);
        }
        if !cols.contains(&names[0]) {
            cols.extend(names.iter().cloned());
        }
        let amt: Vec<Vec<i64>> = serde_json::from_value(a["matrix"].clone()).unwrap();
        assert_eq!(amt.len(), sites.len());
        assert_eq!(b["sites"].as_array().unwrap().len(), sites.len());
        for (i, p) in sites.iter().enumerate() {
            let batch = &b["sites"][i];
            assert_eq!(batch["site"], json!(p));
            let mut row: Vec<i64> = serde_json::from_value(batch["old_two"].clone()).unwrap();
            assert_eq!(row.len(), 2);
            let more: Vec<i64> = serde_json::from_value(batch["new"].clone()).unwrap();
            assert_eq!(more.len(), ids.len());
            row.extend(more);
            assert_eq!(row, amt[i]);
            let t = table.entry(*p).or_default();
            for (name, v) in cols[..2].iter().chain(&names).zip(row) {
                assert!((0..P).contains(&v));
                if let Some(prior) = t.insert(name.clone(), v) {
                    assert_eq!(prior, v);
                    repeated += 1;
                }
            }
        }
        let rr: Vec<usize> = serde_json::from_value(a["selected_rows"].clone()).unwrap();
        let cc: Vec<usize> = serde_json::from_value(a["selected_columns"].clone()).unwrap();
        let minor: Vec<Vec<i64>> = rr
            .iter()
            .map(|&i| cc.iter().map(|&j| amt[i][j]).collect())
            .collect();
        assert_eq!(a["minor"], json!(minor));
        let (d, _) = bareiss(&minor);
        let residue = md((&d % P).to_string().parse().unwrap());
        assert_eq!(residue, nn(&a["determinant"]));
        assert_ne!(residue, 0);
        infos.push(json!({"audit":s[1],"audit_sha":ah,"batch":bp,"batch_sha":bh,"source_manifest":s[3],"source_sha":lh,"transport_sha":transport,"individual_minor":residue,"rows":sites.len(),"maps":ids}));
    }
    assert_eq!(outer.len(), 42);
    assert_eq!(outer.iter().copied().collect::<S<_>>().len(), 42);
    assert_eq!(infos.len(), if gradeinfo.len() == 4 { 8 } else { 6 });
    let a: Vec<Vec<i64>> = outer
        .iter()
        .map(|x| cols.iter().map(|c| table[x][c]).collect())
        .collect();
    let (rr, cc, moddet) = rank(&a);
    let minor: Vec<Vec<i64>> = rr
        .iter()
        .map(|&i| cc.iter().map(|&j| a[i][j]).collect())
        .collect();
    let (d, divs) = bareiss(&minor);
    let residue = md((&d % P).to_string().parse().unwrap());
    assert_eq!(residue, moddet);
    assert_ne!(residue, 0);
    let da = d.to_string();
    let (free, kernel) = kernel(&a);
    assert_eq!(free.len() + rr.len(), cols.len());
    let prior = if let Some(path) = args.get(3) {
        let (v, sha) = read(Path::new(path));
        assert_eq!(v["columns"], json!(cols));
        assert_eq!(v["common_sites"], json!(outer));
        let vr: Vec<usize> = serde_json::from_value(v["selected_rows"].clone()).unwrap();
        let vc: Vec<usize> = serde_json::from_value(v["selected_columns"].clone()).unwrap();
        assert_eq!(vr.len(), rr.len());
        assert_eq!(vc.len(), rr.len());
        let vm: Vec<Vec<i64>> = vr
            .iter()
            .map(|&i| vc.iter().map(|&j| a[i][j]).collect())
            .collect();
        assert_eq!(v["minor"], json!(vm));
        let (dd, checks) = bareiss(&vm);
        let x = md((&dd % P).to_string().parse().unwrap());
        assert_eq!(x, nn(&v["determinant"]));
        json!({"sha":sha,"integer_det":dd.to_string(),"residue":x,"exact_divisions":checks})
    } else {
        Value::Null
    };
    println!(
        "{}",
        json!({"schema":"p05-1408-independent-final-arithmetic-v1","prime":P,"binding_sha":h(binding.as_bytes()),"panels":infos,"repeated_vacuum_cell_checks":repeated,"rows":outer,"columns":cols,"matrix":a,"matrix_sha_compact_json":h(serde_json::to_string(&a).unwrap().as_bytes()),"canonical_kernel_free_column_indices":free,"canonical_kernel_free_column_ids":free.iter().map(|&i|&cols[i]).collect::<Vec<_>>(),"canonical_kernel":kernel,"kernel_row_checks":kernel.len()*a.len(),"published_minor_crosscheck":prior,"rank":rr.len(),"selected_rows":rr,"selected_columns":cc,"minor":minor,"bareiss_exact_divisions":divs,"integer_residue_representative_determinant":da,"determinant_mod_65521":residue,"scope":"integer determinant of chosen residue representatives, not a reconstructed physical rational determinant"})
    );
}

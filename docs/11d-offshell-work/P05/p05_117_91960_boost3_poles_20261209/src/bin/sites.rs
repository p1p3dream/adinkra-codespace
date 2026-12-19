#[path = "../../../p05_117_spinor1408_vacuum_transport_20261209/src/vacuum_factor.rs"]
mod vf;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};
type W = [i64; 4];
const P: i64 = 65521;
fn read(path: &str, pin: &str) -> Vec<u8> {
    let b = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), pin);
    b
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 8, "TABLES LITERAL_ROOT_CONTROLS KNOWN_TOP_SITES KNOWN_PARTIAL_SITES");
    let t: Value = serde_json::from_slice(&read(
        &a[1],
        "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1",
    ))
    .unwrap();
    let c = read(
        &a[2],
        "10f9d7ea72b31517f6dfdcb566b59ec0f99879360dd77a91624ac8ba00342ef2",
    );
    let old = read(
        &a[3],
        "eeea0ecea9c7fc890b35d4281bdb6428438be06dc39ebcb6b720c7b34779353e",
    );
    let partial = read(&a[4],"4067efea5efc3efd037389c01ffa4ec429e0c55566a4b64c0e6bf24781ac64ae");
    let reserve=read(&a[5],"298dfd0d6e3487e38b8e804454631ef6bf490dbc36ae575e95fee47deea29aee");
    let extra=read(&a[6],"f79fcf249212018c361328fb98099a16787daa90627e009da5c81624b3925d45");
    let boost4=read(&a[7],"2ea4acbcbc220972f8838ef8b8a63b704a4f9ee980ee66df8087f3b9d120d692");
    let already: BTreeSet<(usize,u8,u8,u16)> = old.split(|b| *b==b'\n').chain(partial.split(|b| *b==b'\n')).chain(reserve.split(|b| *b==b'\n')).chain(extra.split(|b| *b==b'\n')).chain(boost4.split(|b| *b==b'\n')).filter(|l|!l.is_empty()).map(|l|{
        let v:Vec<_>=std::str::from_utf8(l).unwrap().split_whitespace().collect();
        (v[0].parse().unwrap(),v[1].parse().unwrap(),v[2].parse().unwrap(),v[3].parse().unwrap())
    }).collect();
    assert_eq!(already.len(),162);
    let w: Vec<BTreeSet<W>> = serde_json::from_value(t["weights"].clone()).unwrap();
    let gate: Vec<Vec<Vec<i64>>> = serde_json::from_value(t["gate"].clone()).unwrap();
    let mut theta = [[0; 16]; 4];
    for l in std::str::from_utf8(&c).unwrap().lines() {
        let [a, b, ord, i, j, x, d]: [i64; 7] = l
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        if a > 0 && a < 9 && a % 2 == 1 && b == a + 1 && i < 16 {
            assert_eq!(i, j);
            assert_eq!(ord, 0);
            assert!([1, 2].contains(&d));
            theta[(a as usize - 1) / 2][i as usize] =
                (x * if d == 1 { 1 } else { (P + 1) / 2 }).rem_euclid(P);
        }
    }
    assert!(
        theta
            .iter()
            .all(|r| r.iter().sum::<i64>() % P == 0 && r.iter().all(|x| *x != 0))
    );
    let bas = |t: usize, u: usize| -> W {
        std::array::from_fn(|i| ((if i==0{4}else{0}) - gate[1][i][t] - gate[2][i][u]).rem_euclid(P))
    };
    let old = std::str::from_utf8(&old).unwrap();
    for line in old.lines() {
        let [r, t, u, m]: [usize; 4] = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert_eq!(m, 65535);
        assert!(w[r].contains(&std::array::from_fn(|i|(gate[0][i][0]-gate[1][i][t]-gate[2][i][u]).rem_euclid(P))));
        assert_eq!((t.count_ones() + u.count_ones()) % 2, 0);
    }
    let mut bywt = BTreeMap::<(u32, W), Vec<(u8, u8)>>::new();
    for ti in 0usize..256 {
        for ui in 0usize..256 {
            bywt.entry(((ti.count_ones() + ui.count_ones()) % 2, bas(ti, ui)))
                .or_default()
                .push((ti as u8, ui as u8));
        }
    }
    let mut check = vf::VacuumFactor::default();
    let mut out = vec![];
    for (r, d) in [(0usize,1u32),(1,1)] {
        let mut choices = vec![];
        let mut n = 0usize;
        for mask in 0..=u16::MAX {
            if r as u32 + 16 - mask.count_ones() != d {
                continue;
            }
            let filt: W = std::array::from_fn(|i| {
                (0..16)
                    .filter(|&b| mask >> b & 1 == 1)
                    .map(|b| theta[i][b])
                    .sum::<i64>()
                    % P
            });
            for wi in &w[r] {
                let q: W = std::array::from_fn(|i| (wi[i] + filt[i]).rem_euclid(P));
                if let Some(rows) = bywt.get(&(mask.count_ones() % 2, q)) {
                    n += rows.len();
                    for &(t, u) in rows {
                        if already.contains(&(r,t,u,mask)){continue;}
                        let p = (u.count_ones() % 2) as u8;
                        let λ = check.eval(t, p, mask);
                        choices.push((mask,t,u,λ));
                    }
                }
            }
        }
        assert!(choices.len() >= 8, "empty gate r={r} d={d}");
        choices.sort_unstable();
        let mut seeds = vec![];
        for j in 0..4 {
            let (m, t, u, λ) = choices[(4 * j + 3) * choices.len() / 16];
            let wt = std::array::from_fn::<_, 4, _>(|i| {
                (bas(t as usize, u as usize)[i]
                    - (0..16)
                        .filter(|&b| m >> b & 1 == 1)
                        .map(|b| theta[i][b])
                        .sum::<i64>())
                .rem_euclid(P)
            });
            assert!(w[r].contains(&wt));
            println!("{r}\t{t}\t{u}\t{m}");
            seeds.push(json!({"row":[r,t as usize,u as usize,m as usize],"d":d,"fold":vf::fold(m),"vacuum_ratio_word_empty":λ,"lambda_weight_mod_prime":wt}));
        }
        out.push(json!({"r":r,"d":d,"admitted":n,"weight_compatible_candidates":choices.len(),"selected":seeds}));
    }
    eprintln!(
        "{}",
        json!({"excluded_previous_coordinates":162,"bins":out,"physical_reads":0,"scope":"bounded genuine source-coordinate palette; no residual rank prediction"})
    );
}

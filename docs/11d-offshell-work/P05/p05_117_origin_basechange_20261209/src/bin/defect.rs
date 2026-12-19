// Hilbert numerators in the original bottom grading over the 11-variable ambient ring.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fs;
fn input(f: &str, h: &str) -> Value {
    let b = fs::read(f).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    serde_json::from_slice(&b).unwrap()
}
fn sign(i: usize) -> i64 {
    if i % 2 == 0 {
        1
    } else {
        -1
    }
}
fn main() {
    let a = input(
        "../p05_117_vertex_exact_thresholds_20261209/layers.json",
        "9899b961fc8e13fc7bc6c3531d803e333408189d1fcc6988d409ebc48ef18cea",
    );
    let c = input(
        "../p05_117_origin_derived_20261209/tor-spectrum.json",
        "d87bc69207a74054e8d840ad172320b316f725c1a4689a4597eb58d761531d48",
    );
    let b = [1i64, 11, 55, 165, 330, 462, 462, 330, 165, 55, 11, 1];
    let mut out = vec![];
    let mut wtotal = [0i64; 12];
    let mut dtotal = wtotal;
    let mut soc = 0;
    for (j, t) in c["towers"].as_array().unwrap().iter().enumerate() {
        let n = a["first_present"][j].as_u64().unwrap() as usize;
        let h: Vec<i64> = (0..n)
            .map(|k| a["loewy_layers"][k]["towers"][j].as_i64().unwrap())
            .collect();
        let ct: Vec<i64> = t["tor"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x["dimension"].as_i64().unwrap())
            .collect();
        let mut wd = [0i64; 17];
        let mut dnum = wd;
        for (i, &x) in h.iter().enumerate() {
            for (k, &v) in b.iter().enumerate() {
                dnum[i + k] += x * v * sign(k);
            }
        }
        wd.copy_from_slice(&dnum);
        for (i, &x) in ct.iter().enumerate() {
            wd[n + i] += x * sign(i);
        }
        assert!(wd[12..].iter().all(|&x| x == 0));
        let w: Vec<_> = (0..12).map(|i| wd[i] * sign(i)).collect();
        assert!(w.iter().all(|&x| x >= 0));
        assert_eq!(w[11], 0);
        let mut d = [0i64; 12];
        let mut back = [0i64; 17];
        for i in 0..12 {
            d[i] = w[i];
            back[i] += w[i] * sign(i);
            if i > 0 && i - 1 < ct.len() {
                d[i] += ct[i - 1];
                back[i - 1 + n] += ct[i - 1] * sign(i);
            }
            wtotal[i] += w[i];
            dtotal[i] += d[i];
        }
        assert_eq!(back, dnum);
        assert_eq!(d[11], h[n - 1]);
        soc += d[11];
        out.push(json!({"tower":t["tower"],"tail_start":n,"betti_W_linear_strand":w,"betti_defect_linear_strand":w,"betti_defect_second_strand_homological_1_to_11":ct,"second_strand_internal_degree_minus_i":n-1,"defect_total":d}));
    }
    assert_eq!(wtotal[0], 2882);
    assert_eq!(dtotal[11], soc);
    assert_eq!(soc, 28798 + 157696 + 58344);
    println!("{}",serde_json::to_string_pretty(&json!({"ring":"ambient regular ring of 11 momentum coordinates at the origin","scope":"derived residue of the section modules W and W/C, NOT the raw selected gauge spectrum","requires":"each bottom-graded W tower has linear ambient resolution; see companion Tor-inclusion proof","W_betti":wtotal,"defect_betti":dtotal,"defect_socle_dimension":soc,"towers":out})).unwrap());
}

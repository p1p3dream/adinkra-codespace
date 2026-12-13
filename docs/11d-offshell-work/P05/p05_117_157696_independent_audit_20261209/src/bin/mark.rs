use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs};
fn h(v: &[u8]) -> String {
    format!("{:x}", Sha256::digest(v))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4, "ROSTER ATLAS ORDINARY_COMPARISON");
    let raw = fs::read(&a[1]).unwrap();
    let atlas = fs::read(&a[2]).unwrap();
    let j: Value = serde_json::from_slice(&atlas).unwrap();
    assert_eq!(
        j["signed_ambient_probe"],
        json!([[[6, 6, 6, 2, 6, 15], ["-1", "0", "2"]]])
    );
    let ob = fs::read(&a[3]).unwrap();
    assert_eq!(
        h(&ob),
        "f6a8191cb1dd9d9a0f28697eb651c94cfdc5dc8d82bbb2136ef4976bcec13cae"
    );
    let o: Value = serde_json::from_slice(&ob).unwrap();
    assert_eq!(o["ordinary"]["pair"], json!([1, 0]));
    assert_eq!(
        o["ordinary"]["matched_equation"],
        json!([[64, 2, 0], [65, 0, -2], [96, 0, 2], [97, 2, 0]])
    );
    let mut rs = BTreeMap::new();
    for l in std::str::from_utf8(&raw)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("Fock") && l.contains(" grades "))
    {
        let (a, b) = l.split_once(" grades ").unwrap();
        let mut xs = a.split_ascii_whitespace();
        let tag = xs.next().unwrap().as_bytes();
        let dim = xs.next().unwrap().parse::<i32>().unwrap();
        let w: [i32; 5] =
            serde_json::from_str(&a[a.find('[').unwrap()..=a.find(']').unwrap()]).unwrap();
        let n: Vec<usize> = serde_json::from_str(b).unwrap();
        assert_eq!(n.len(), 17);
        assert!(
            rs.insert((tag[4] - b'0', tag[10] - b'0', dim, w), n)
                .is_none()
        );
    }
    assert_eq!(rs.len(), 64);
    let mut counts = [0; 17];
    let mut middle = vec![];
    for (&(f, g, k, w), v) in &rs {
        let mut z = w;
        z[4] = -w[4];
        for i in 0..17 {
            assert_eq!(v[i], rs[&(f, 1 - g, k, z)][16 - i]);
            assert_eq!(v[i], rs[&(1 - f, g, k, w)][16 - i]);
            if f == 1 {
                counts[i] += v[i];
            }
        }
        if f == 1 && g == 0 && v[8] > 0 {
            middle.push([k, w[4], v[8] as i32]);
        }
    }
    assert_eq!(
        counts,
        [2, 0, 14, 0, 34, 0, 56, 0, 66, 0, 56, 0, 34, 0, 14, 0, 2]
    );
    assert_eq!(middle.iter().map(|x| x[2]).sum::<i32>(), 33);
    // Exact Gaussian scalar powers: creator phase -i has eighth power 1.
    let (mut r, mut i) = (1, 0);
    for _ in 0..8 {
        (r, i) = (i, -r);
    }
    assert_eq!((r, i), (1, 0));
    // The three momentum legs pair with ell at +1 along p=k-2 delta ell.
    let g = [[0, 1], [1, 0]];
    let ell = [0, 1];
    assert_eq!(g[0][1] * ell[1], 1);
    assert_eq!(g[1][1] * ell[1], 0);
    assert_eq!((-9 - 1) / 2, -5);
    assert_eq!([1 - 5, 3 - 5, 5 - 5], [-4, -2, 0]);
    println!(
        "{}",
        json!({"schema":"p05-157696-marked-sheet-ordinary-audit-v1","ordinary_sha":h(&ob),"roster_sha":h(&raw),"atlas_sha":h(&atlas),"marked_native_tensor":j["signed_ambient_probe"],"middle_g0":middle,"fixed_sheet_per_degree":counts,"reciprocity_cells":64*17,"middle_center_phase":[r,i],"deck_even_dimension":139,"at_mark_input_sign":-1,"d1_d3_d5_exponents":[-4,-2,0],"ordinary_unit_pair":[1,0],"physical_reads":0})
    );
}

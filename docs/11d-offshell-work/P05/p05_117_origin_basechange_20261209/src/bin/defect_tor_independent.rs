use serde_json::{Value, json};
use sha2::{Digest, Sha256};
fn dim(mu: [i128; 4], n: usize) -> i128 {
    // Count by product over the 25 positive roots rather than a stored Hilbert numerator.
    let w = [mu[0] + 2 * n as i128, mu[0], mu[1], mu[2], mu[3]];
    let rho = [9, 7, 5, 3, 1];
    let x: [i128; 5] = std::array::from_fn(|i| w[i] + rho[i]);
    let factor = |a: [i128; 5]| {
        (0..5)
            .flat_map(|i| {
                std::iter::once(a[i])
                    .chain((i + 1..5).flat_map(move |j| [a[i] - a[j], a[i] + a[j]]))
            })
            .product::<i128>()
    };
    let (u, v) = (factor(x), factor(rho));
    assert_eq!(u % v, 0);
    u / v
}
fn choose(n: usize, j: usize) -> i128 {
    if j > n {
        return 0;
    }
    let mut x = 1;
    for i in 0..j {
        x = x * (n - i) as i128 / (i + 1) as i128;
    }
    x
}
fn sign(i: usize) -> i128 {
    if i % 2 == 0 { 1 } else { -1 }
}
fn numerator(h: impl Fn(usize) -> i128, k: usize) -> i128 {
    (0..=k.min(11))
        .map(|j| sign(j) * choose(11, j) * h(k - j))
        .sum()
}
fn values(v: &Value) -> Vec<i128> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| i128::from(x.as_i64().unwrap()))
        .collect()
}
fn main() {
    let path = std::env::args().nth(1).unwrap();
    let data = std::fs::read(path).unwrap();
    let sha = format!("{:x}", Sha256::digest(&data));
    assert_eq!(
        sha,
        "e404adfa972d360712f22fb3f86e0a254ad22feac21d423d6b02251aff8aeb87"
    );
    let v: Value = serde_json::from_slice(&data).unwrap();
    assert_eq!(
        v["ring"],
        "ambient regular ring of 11 momentum coordinates at the origin"
    );
    let mut sum_w = [0; 12];
    let mut sum_d = [0; 12];
    let mut socle = 0;
    let mut rows = vec![];
    for (label, mu, t) in [
        ("44", [4, 0, 0, 0], 3usize),
        ("128", [3, 1, 1, 1], 4),
        ("84", [2, 2, 2, 0], 4),
    ] {
        let old = v["towers"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["tower"] == label)
            .unwrap();
        assert_eq!(old["tail_start"], t);
        let h = |n| dim(mu, n);
        let d = |n| if n < t { h(n) } else { 0 };
        let c_shifted = |n| h(t + n);
        let bw = (0..12)
            .map(|i| sign(i) * numerator(h, i))
            .collect::<Vec<_>>();
        let bc = (0..12)
            .map(|i| sign(i) * numerator(c_shifted, i))
            .collect::<Vec<_>>();
        assert_eq!(bw, values(&old["betti_W_linear_strand"]));
        assert_eq!(bw, values(&old["betti_defect_linear_strand"]));
        assert_eq!(
            bc[0..11],
            values(&old["betti_defect_second_strand_homological_1_to_11"])
        );
        assert_eq!(bc[11], 0);
        assert_eq!(bw[11], 0);
        // Degree is <=9 for both Weyl Hilbert polynomials; the 11th discrete difference
        // is identically zero once the window avoids the negative grading cut-off.
        for n in 11..=19 {
            assert_eq!(numerator(h, n), 0);
            assert_eq!(numerator(c_shifted, n), 0);
        }
        // Independent defect polynomial check, directly from the finite truncation.
        for n in 0..=t + 10 {
            let pred = (if n < 12 { sign(n) * bw[n] } else { 0 })
                + (if n >= t && n < t + 11 {
                    sign(n - t + 1) * bc[n - t]
                } else {
                    0
                });
            assert_eq!(numerator(d, n), pred);
        }
        let mut bd = vec![bw[0]];
        for i in 1..12 {
            bd.push(bw[i] + bc[i - 1]);
        }
        assert_eq!(bd, values(&old["defect_total"]));
        let top = h(t - 1);
        assert_eq!(bd[11], top);
        socle += top;
        for i in 0..12 {
            sum_w[i] += bw[i];
            sum_d[i] += bd[i];
        }
        rows.push(json!({"tower":label,"W_first_12_dims":(0..12).map(h).collect::<Vec<_>>(),"ambient_W":bw,"ambient_defect":bd,"tail_start":t,"socle_dimension":top,"socle_internal_degree":t-1,"top_Koszul_internal_degree":t+10}));
    }
    assert_eq!(sum_w.as_slice(), values(&v["W_betti"]));
    assert_eq!(sum_d.as_slice(), values(&v["defect_betti"]));
    assert_eq!(socle, v["defect_socle_dimension"].as_i64().unwrap() as i128);
    println!(
        "{}",
        json!({"schema":"p05-defect-ambient-tor-Weyl-crosscheck-v1","verified_sha":sha,"ring":"S ambient, not R reduced quadric","towers":rows,"W_betti":sum_w,"defect_betti":sum_d,"socle_dimension":socle,"physical_reads":0})
    );
}

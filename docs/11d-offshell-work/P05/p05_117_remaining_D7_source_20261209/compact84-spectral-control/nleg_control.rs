use std::{env, fs};
const P: i64 = 65521;
const C: i64 = 41224;
fn md(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn s(b: u32) -> i64 {
    if b % 2 == 0 {
        1
    } else {
        -1
    }
}
fn parse(p: &str) -> Vec<Vec<i64>> {
    fs::read_to_string(p)
        .unwrap()
        .lines()
        .map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect())
        .collect()
}
fn main() {
    let a: Vec<String> = env::args().collect();
    let rows = parse(&a[1]);
    assert_eq!(rows.len(), 5052);
    let center = parse(&a[2]);
    let mut c = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for row in center {
        let [i, j, y, h]: [i64; 4] = row.try_into().unwrap();
        assert_eq!(j, c[i as usize].len() as i64);
        c[i as usize].push((y, h))
    }
    let mut queries = String::new();
    let mut weights = vec![];
    for v in rows {
        let [r, j, t, u, w, k]: [i64; 6] = v.try_into().unwrap();
        let (jj, hj) = c[0][j as usize];
        let (tt, ht) = c[1][u as usize];
        let (uu, hu) = c[2][t as usize];
        let (ww, hw) = c[3][w as usize];
        let nt = t.count_ones();
        let nu = u.count_ones();
        let mut h = s(r as u32 + nt * nu);
        for _ in 0..nt + nu {
            h = md(-C * h)
        }
        for v in [hj, ht, hu, hw] {
            h = md(h * v)
        }
        queries.push_str(&format!(
            "{r} {j} {t} {u} {w}\n{} {jj} {tt} {uu} {ww}\n{r} {jj} {tt} {uu} {ww}\n",
            4 - r
        ));
        weights.extend([k, md(k * h), md(k * h)]);
    }
    if a.len() == 4 {
        fs::write(&a[3], queries).unwrap();
        return;
    }
    assert_eq!(queries, fs::read_to_string(&a[3]).unwrap());
    let responses = parse(&a[4]);
    assert_eq!(responses.len(), 15156);
    let mut z = [0; 3];
    for (i, (resp, l)) in responses.iter().zip(queries.lines()).enumerate() {
        let req: Vec<i64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        assert_eq!(resp[..5], req);
        z[i % 3] = md(z[i % 3] + weights[i] * resp[5]);
    }
    assert_eq!([z[0], z[1]], [42952, 55239]);
    let physical = md((z[0] - md(C * z[1])) * 32761);
    assert_eq!(physical, 59146);
    println!("{{\"queries\":15156,\"frozen_coefficients\":5052,\"straight\":{},\"center\":{},\"wrong_grade_control\":{},\"projected\":{physical}}}",z[0],z[1],z[2]);
}

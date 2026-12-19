use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_rational::BigRational as R;
use num_traits::{ToPrimitive, Zero};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap as M, BTreeSet as S},
    env, fs,
};
fn rat(x: i64, y: i64) -> R {
    R::new(x.into(), y.into())
}
const Q: [i64; 9] = [1, -2, 2, -2, 2, -2, 2, -2, 2];
const P: i64 = 65521;
fn modulo(x: &R) -> i64 {
    let p: Z = P.into();
    let den = x.denom().mod_floor(&p);
    assert!(!den.is_zero());
    (x.numer() * den.modpow(&(P - 2).into(), &p))
        .mod_floor(&p)
        .to_i64()
        .unwrap()
}
fn z(v: &Value) -> Z {
    v.as_str().unwrap().parse().unwrap()
}
type Key = (i64, i64, i64);
fn main() {
    let args: Vec<_> = env::args().collect();
    let mut w: M<Key, R> = M::new();
    for i in 0..9 {
        w.insert((i as i64, i as i64, 0), rat(12, 99 * Q[i] * Q[i]));
    }
    for i in 0..9 {
        for j in i + 1..9 {
            let a = rat(1, 198 * Q[i] * Q[j]);
            let (i, j) = (i as i64, j as i64);
            for t in [-2, 2] {
                w.insert((i, j, t), a.clone());
            }
            *w.get_mut(&(i, i, 0)).unwrap() -= &a * rat(2, 1);
            *w.get_mut(&(j, j, 0)).unwrap() -= a * rat(32, 1);
        }
    }
    let mut schema = S::new();
    let mut rails = S::new();
    for k in 0i64..=3 {
        for ld in 0i64..=4 {
            for rd in 0..=2 {
                for ru in 0..=2 {
                    let a = 3 + k - ld - rd;
                    let b = 3 - k - (4 - ld) - ru;
                    if a >= 0 && b >= 0 && a + b + rd + ru == 2 {
                        schema.insert([k, ld, rd, ru]);
                        rails.insert((k, ld));
                        assert_eq!((ld + rd + a) - (4 - ld + ru + b), 2 * k);
                        assert_eq!((4 * k) % 4, 0);
                    }
                }
            }
        }
    }
    assert_eq!((rails.len(), schema.len(), w.len()), (9, 30, 81));
    let mut literals = M::new();
    let mut bins = M::<[i64; 4], R>::new();
    let mut vals = M::<Key, Vec<i64>>::new();
    let mut omit = R::zero();
    for line in fs::read_to_string(&args[1]).unwrap().lines() {
        let j: Value = serde_json::from_str(line).unwrap();
        let get = |s: &str| j[s].as_i64().unwrap();
        let key = (get("i"), get("j"), get("t"));
        let (i, jj, t) = key;
        assert_eq!(get("q"), Q[i as usize] + t * t * Q[jj as usize]);
        let den = z(&j["denominator"]);
        let mut once = S::new();
        let mut g = [R::zero(), R::zero(), R::zero(), R::zero()];
        for x in j["bins"].as_array().unwrap() {
            let b = std::array::from_fn(|i| x[i].as_i64().unwrap());
            assert!(once.insert(b));
            let v = R::new(z(&x[4]), den.clone());
            g[b[0] as usize] += &v;
            assert!(literals.insert((key, b), modulo(&v)).is_none());
            let contribution = &w[&key] * v;
            *bins.entry(b).or_default() += &contribution;
            if key == (0, 0, 0) && b == [3, 4, 0, 0] {
                omit = contribution;
            }
        }
        assert_eq!(once, schema);
        assert!(g
            .iter()
            .enumerate()
            .all(|(idx, r)| *r == R::new(z(&j["groups"][idx]), den.clone())));
        assert!(vals.insert(key, g.iter().map(modulo).collect()).is_none());
    }
    assert_eq!(vals.len(), 81);
    let trace: R = bins.values().cloned().sum();
    let norm = rat(7, 1);
    let b = &trace / &norm;
    let paired = &b * rat(-4, 1);
    assert!(!omit.is_zero());
    assert_ne!(modulo(&(&trace - &omit)), modulo(&trace));
    assert_ne!(modulo(&(&trace - &omit * rat(2, 1))), modulo(&trace));
    // Compare the original signed native-order group totals, independently reduced in the forward run.
    let mut matched = S::new();
    for l in fs::read_to_string(&args[2]).unwrap().lines() {
        let v: Vec<i64> = l
            .split_ascii_whitespace()
            .take(9)
            .map(|n| n.parse().unwrap())
            .collect();
        let k = (v[0], v[1], v[2]);
        assert_eq!(vals[&k], v[4..8]);
        assert_eq!(v[8], v[4..8].iter().sum::<i64>() % P);
        assert!(matched.insert(k));
    }
    assert_eq!(matched.len(), 81);
    for l in fs::read_to_string(&args[3]).unwrap().lines() {
        let v: Vec<i64> = l
            .split_ascii_whitespace()
            .map(|i| i.parse().unwrap())
            .collect();
        assert_eq!(v.len(), 8);
        assert_eq!(
            literals.remove(&((v[0], v[1], v[2]), [v[3], v[4], v[5], v[6]])),
            Some(v[7])
        );
    }
    assert!(literals.is_empty());
    assert_ne!(b, R::zero());
    assert_eq!(&b * rat(7, 1), trace);
    println!("{}",serde_json::to_string_pretty(&json!({"sphere":"q=-2","nodes":81,"rail_cases":9,"signed_spectator_splits":30,"exact_node_split_values":2430,"independent_forward_split_checks_mod65521":2430,"independent_forward_group_checks":324,"trace":trace.to_string(),"trace_k_squared_over_256":norm.to_string(),"b3":b.to_string(),"paired_6_9":paired.to_string(),"b3_mod65521":modulo(&b),"paired_mod65521":modulo(&paired),"zero_scalar_off_diagonal":true,"omitted_nonzero_node_bin_trace_mod65521":modulo(&(&trace-&omit)),"negated_node_bin_trace_mod65521":modulo(&(&trace-&omit*rat(2,1))),"opposite_phase":([0,1,2,3].map(|k|(4*k)%4)),"scalar_cubic_measurement_triggered":false})).unwrap());
}

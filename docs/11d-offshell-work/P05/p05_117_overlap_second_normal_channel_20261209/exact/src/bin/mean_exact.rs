use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::Zero;
use serde_json::{json, Value};
use std::{collections::BTreeMap as Map, env, fs};
fn z(x: i64) -> Z {
    Z::from(x)
}
fn q(x: i64) -> Q {
    Q::from_integer(z(x))
}
fn modp(x: &Q) -> i64 {
    let p = z(65521);
    let a: i64 = x.numer().mod_floor(&p).try_into().unwrap();
    let d: i64 = x.denom().mod_floor(&p).try_into().unwrap();
    assert_ne!(d, 0);
    a * (1..65521).find(|i| d * i % 65521 == 1).unwrap() % 65521
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 5);
    let mut legacy = Map::new();
    for f in &args[3..] {
        for l in fs::read_to_string(f).unwrap().lines() {
            let id: usize = l
                .split_whitespace()
                .next()
                .unwrap()
                .strip_prefix("node=")
                .unwrap()
                .parse()
                .unwrap();
            let v: Vec<i64> = l
                .split("sum=[")
                .nth(1)
                .unwrap()
                .split(']')
                .next()
                .unwrap()
                .split(", ")
                .map(|x| x.parse().unwrap())
                .collect();
            assert!(legacy.insert(id, v).is_none());
        }
    }
    let h = [1, -2, 2, -2, 2, -2, 2, -2, 2];
    let mut nodes = Map::new();
    let mut seen = 0;
    let mut aligned = None;
    for f in &args[1..3] {
        for l in fs::read_to_string(f).unwrap().lines() {
            let v: Value = serde_json::from_str(l).unwrap();
            let i = v["i"].as_u64().unwrap() as usize;
            let j = v["j"].as_u64().unwrap() as usize;
            let t = v["t"].as_i64().unwrap();
            let id = v["node"].as_u64().unwrap() as usize;
            assert_eq!(v["q"].as_i64().unwrap(), h[i] + t * t * h[j]);
            let den = v["denominator"].as_str().unwrap().parse::<Z>().unwrap();
            let vv: Vec<_> = v["groups"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| Q::new(x.as_str().unwrap().parse().unwrap(), den.clone()))
                .collect();
            assert_eq!(legacy[&id], vv.iter().map(modp).collect::<Vec<_>>());
            if id == 17 {
                aligned = Some(vv.clone());
            }
            assert!(nodes.insert((i, j, t), vv).is_none());
            seen += 1;
        }
    }
    assert_eq!(seen, 81);
    assert_eq!(legacy.len(), 81);
    let ans: Vec<Q> = (0..3)
        .map(|a| {
            let mut x = Q::zero();
            for i in 0..9 {
                let u = &nodes[&(i, i, 0)][a];
                x += q(3) * u / q(h[i] * h[i]);
                for j in i + 1..9 {
                    let v = &nodes[&(j, j, 0)][a];
                    let mix = (&nodes[&(i, j, 1)][a] + &nodes[&(i, j, -1)][a]) / q(2) - u - v;
                    x += mix / q(h[i] * h[j]);
                }
            }
            q(4) * x / q(99)
        })
        .collect();
    let s = ans.iter().cloned().fold(Q::zero(), |a, b| a + b);
    let recip = q(2) * &s + q(81);
    assert_eq!(
        ans.iter().map(modp).collect::<Vec<_>>(),
        [4995, 4044, 23768]
    );
    assert_eq!(modp(&recip), 174);
    assert_ne!(recip, Q::zero());
    let aligned = aligned.unwrap();
    let third = Q::new(
        "6029100403978644921148729500723467".parse().unwrap(),
        "10887484583894858846402459977728".parse().unwrap(),
    );
    assert_eq!(aligned[2], third);
    println!("{}",serde_json::to_string_pretty(&json!({"schema":"p05-second-scalar-exact","nodes":seen,"all_243_order_residues_match_archived":true,"aligned_groups":aligned.iter().map(ToString::to_string).collect::<Vec<_>>(),"aligned_mod":aligned.iter().map(modp).collect::<Vec<_>>(),"average_groups":ans.iter().map(ToString::to_string).collect::<Vec<_>>(),"average":s.to_string(),"reciprocal_second_scalar":recip.to_string(),"reciprocal_mod65521":modp(&recip)})).unwrap());
}

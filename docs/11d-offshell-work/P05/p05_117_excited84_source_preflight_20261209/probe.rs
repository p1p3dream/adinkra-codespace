use std::collections::BTreeMap as Map;
type V = Map<usize, i64>;
type X<const N: usize> = Map<[usize; N], i64>;
type T<const N: usize> = Map<(usize, [usize; N]), i64>;
const D: [usize; 11] = [0, 6, 7, 8, 9, 10, 1, 2, 3, 4, 5];
const E: [usize; 9] = [0, 2, 3, 4, 5, 7, 8, 9, 10];
fn g(a: usize, b: usize) -> i64 {
    i64::from(D[a] == b)
}
fn add<K: Ord + Copy>(m: &mut Map<K, i64>, k: K, c: i64) {
    let q = c + m.get(&k).copied().unwrap_or(0);
    if q == 0 {
        m.remove(&k);
    } else {
        m.insert(k, q);
    }
}
fn mix<K: Ord + Copy>(m: &mut Map<K, i64>, a: &Map<K, i64>, c: i64) {
    for (&k, &q) in a {
        add(m, k, c * q);
    }
}
fn prepend<const N: usize, const M: usize>(v: &V, x: &X<N>) -> X<M> {
    assert_eq!(N + 1, M);
    let mut z = X::new();
    for (&i, &c) in v {
        for (&k, &q) in x {
            if k.contains(&i) {
                continue;
            }
            let d = k.iter().filter(|&&j| j < i).count();
            let mut w = [0; M];
            w[0] = i;
            w[1..].copy_from_slice(&k);
            w.sort_unstable();
            add(&mut z, w, if d % 2 == 0 { c * q } else { -c * q });
        }
    }
    z
}
fn contr<const N: usize, const M: usize>(v: &V, x: &X<N>) -> X<M> {
    assert_eq!(N, M + 1);
    let mut z = X::new();
    for (&i, &c) in v {
        for (&k, &q) in x {
            for j in 0..N {
                if g(i, k[j]) == 0 {
                    continue;
                }
                let mut w = [0; M];
                w[..j].copy_from_slice(&k[..j]);
                w[j..].copy_from_slice(&k[j + 1..]);
                add(&mut z, w, if j % 2 == 0 { c * q } else { -c * q });
            }
        }
    }
    z
}
fn tensor<const N: usize>(v: &V, x: &X<N>) -> T<N> {
    v.iter()
        .flat_map(|(&a, &c)| x.iter().map(move |(&k, &q)| ((a, k), c * q)))
        .collect()
}
fn wedge<const N: usize, const M: usize>(x: &T<N>) -> X<M> {
    let mut z = X::new();
    for (&(a, k), &q) in x {
        mix(&mut z, &prepend(&V::from([(a, 1)]), &X::from([(k, q)])), 1);
    }
    z
}
fn trace<const N: usize, const M: usize>(x: &T<N>) -> X<M> {
    let mut z = X::new();
    for (&(a, k), &q) in x {
        mix(&mut z, &contr(&V::from([(a, 1)]), &X::from([(k, q)])), 1);
    }
    z
}
fn p_leg(x: &T<3>, p: &V) -> T<4> {
    let mut z = T::new();
    for (&(v, k), &q) in x {
        for (j, r) in prepend::<3, 4>(p, &X::from([(k, q)])) {
            add(&mut z, (v, j), r);
        }
    }
    z
}
fn main() {
    let ell = V::from([(6, 1)]);
    let k = V::from([(1, 1)]);
    let p = V::from([(1, 1), (6, -2)]);
    let n = V::from([(1, 1), (6, 2)]);
    let u = X::from([([2, 3, 4], 1)]);
    let v = tensor(&ell, &prepend::<3, 4>(&ell, &u));
    assert!(wedge::<4, 5>(&v).is_empty() && trace::<4, 3>(&v).is_empty());
    let mut d = X::<3>::new();
    for (&(a, b), &c) in &v {
        mix(&mut d, &contr(&k, &X::from([(b, c * g(1, a))])), 1);
    }
    assert_eq!(d, u);
    // G = 4 times the W coevaluation, represented by a sum of pairs.
    let mut coe = Vec::new();
    for a in E {
        coe.push((V::from([(a, 1)]), V::from([(D[a], 4)])));
    }
    coe.push((n.clone(), n.clone()));
    let mut ah = T::new();
    for &(ref a, ref b) in &coe {
        mix(&mut ah, &tensor(a, &prepend::<3, 4>(b, &u)), 1);
    }
    assert_eq!(trace::<4, 3>(&ah), X::from([([2, 3, 4], 28)]));
    let nu = prepend::<3, 4>(&n, &u);
    let mut b_alt = T::new();
    for &(ref a, ref b) in &coe {
        mix(&mut b_alt, &tensor(a, &contr::<4, 3>(b, &nu)), 1);
    }
    assert_eq!(
        wedge::<3, 4>(&b_alt),
        nu.iter().map(|(&k, &c)| (k, 16 * c)).collect()
    );
    // Work at scale 448. The coevaluation arrays ah and b_alt above already
    // include diagonal inverse metric denominators by their scale four.
    let mut br1728 = T::new();
    mix(&mut br1728, &tensor(&n, &nu), 28);
    mix(&mut br1728, &ah, -4);
    let mut br120 = T::new();
    mix(&mut br120, &tensor(&p, &prepend::<3, 4>(&p, &u)), 28);
    mix(&mut br120, &ah, 4);
    // Use 1792 throughout: the B_alt coefficient is -7/4 at scale 448.
    let mut b945 = T::new();
    mix(&mut b945, &tensor(&n, &u), -112);
    mix(&mut b945, &b_alt, 7);
    let mut b210 = T::new();
    mix(&mut b210, &p_leg(&b_alt, &p), -7);
    mix(&mut b210, &tensor(&p, &nu), -112);
    let b945 = p_leg(&b945, &p);
    let mut r1728 = T::new();
    mix(&mut r1728, &br1728, 4);
    let mut r120 = T::new();
    mix(&mut r120, &br120, 4);
    let mut sum = T::new();
    for t in [&r1728, &b945, &b210, &r120] {
        assert!(!t.is_empty());
        assert!(wedge::<4, 5>(t).is_empty());
        assert!(trace::<4, 3>(t).is_empty());
        mix(&mut sum, t, 1);
    }
    assert_eq!(sum, v.iter().map(|(&k, &q)| (k, 1792 * q)).collect());
    println!("PASS exact marked probe wedge/trace, detector [2,3,4]:+1, four signed projections sum to 1792 times v*.");
    for (d, t) in [(1728, r1728), (945, b945), (210, b210), (120, r120)] {
        println!("{d}/1792 {t:?}");
    }
}

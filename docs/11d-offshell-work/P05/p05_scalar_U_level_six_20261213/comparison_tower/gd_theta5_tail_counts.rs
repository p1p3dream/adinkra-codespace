// Independent recount of the D-only tail of the joint theta-5 scalar lift.
//
// For a B5 irrep V(lambda) and W = Lambda^t S, the multiplicity of the harmonic
// type Sym^k_0 V (doubled highest weight (2k,0,0,0,0)) in V(lambda) x W is the
// Klimyk sum over weights w of W of sign(w') where w' reflects lambda+w+rho into
// the dominant chamber and must equal (2k,0,0,0,0)+rho. Written from scratch:
// it shares no code with gd_strands.rs, which it is meant to cross-check.
//
// Order r, correction theta t = 5+2r, type k (k = r mod 2, k <= min(r,11)):
//   Cartan strand d[l] = mult in B_l x Lambda^(t+3-l)  (B_l = V(l*omega5))
//   kerG on B3 = d3 - (d3 - d2 + d1 - d0) when the strand is exact (t >= 17)
//   I3 columns   = mult in V(1408) x Lambda^t, with 1408 doubled weight (3,3,1,1,1)
//   D rows       = mult in B3 x Lambda^(t-2)
// Exactness for t >= 17: Cartan Koszul homology at theta i is Tor_i, zero for i > 16.

use std::collections::HashMap;

const MODES: usize = 5;
const RHO: [i32; MODES] = [9, 7, 5, 3, 1];
type W = [i32; MODES];

fn mask_weight(mask: usize) -> W {
    let mut w = [0i32; MODES];
    for i in 0..MODES {
        w[i] = if mask & (1 << i) != 0 { 1 } else { -1 };
    }
    w
}

// exterior powers of S as weight multisets, indexed by degree 0..=32
fn exterior_powers() -> Vec<HashMap<W, i64>> {
    let mut tab: Vec<HashMap<W, i64>> = vec![HashMap::new(); 33];
    tab[0].insert([0; MODES], 1);
    for mask in 0..32usize {
        let mw = mask_weight(mask);
        for deg in (1..=32).rev() {
            let prev: Vec<(W, i64)> = tab[deg - 1].iter().map(|(k, v)| (*k, *v)).collect();
            for (w, n) in prev {
                let mut nw = w;
                for i in 0..MODES {
                    nw[i] += mw[i];
                }
                *tab[deg].entry(nw).or_insert(0) += n;
            }
        }
    }
    tab
}

// Reflect v into the dominant chamber of B5 (signed permutations); return (sorted, sign)
// or None if v lies on a wall.
fn reflect(v: W) -> Option<(W, i64)> {
    let mut sign = 1i64;
    let mut a = [0i32; MODES];
    for i in 0..MODES {
        if v[i] == 0 {
            return None;
        }
        if v[i] < 0 {
            sign = -sign;
        }
        a[i] = v[i].abs();
    }
    // bubble sort descending, counting swaps
    for i in 0..MODES {
        for j in 0..MODES - 1 - i {
            if a[j] < a[j + 1] {
                a.swap(j, j + 1);
                sign = -sign;
            } else if a[j] == a[j + 1] {
                return None;
            }
        }
    }
    for i in 1..MODES {
        if a[i] == a[i - 1] {
            return None;
        }
    }
    Some((a, sign))
}

// multiplicities of Sym^k_0 V, k = 0..=12, in V(lambda) x Lambda^t S
fn harmonic_mults(lambda: W, ext: &HashMap<W, i64>) -> [i64; 13] {
    let mut out = [0i64; 13];
    for (w, n) in ext {
        let mut v = [0i32; MODES];
        for i in 0..MODES {
            v[i] = lambda[i] + w[i] + RHO[i];
        }
        if let Some((d, s)) = reflect(v) {
            if d[1..] == RHO[1..] && d[0] >= RHO[0] {
                let a = d[0] - RHO[0];
                assert_eq!(a % 2, 0);
                let k = (a / 2) as usize;
                if k < 13 {
                    out[k] += s * n;
                }
            }
        }
    }
    for x in out.iter() {
        assert!(*x >= 0, "negative multiplicity");
    }
    out
}

fn main() {
    let ext = exterior_powers();
    let b = |l: i32| -> W { [l; MODES] };
    let i3: W = [3, 3, 1, 1, 1];
    // controls against the archived gd_strands/gd_late lines
    let control_d = harmonic_mults(b(3), &ext[21])[6];
    let control_i = harmonic_mults(i3, &ext[21]);
    println!("control: B3 x L21 k6 = {control_d} (gd_strands order 8 k6 d3 = 2); I3 x L21 = {:?} (gd_late theta 21 = [1,4,11,18,18,11,4,1,0,...])", control_i);
    // Hypothesis test: if the D image is exactly the Cartan cycles in the D target,
    // the deficit equals rank(d_B0) out of B3 x Lambda^(t-2), which by exactness
    // (theta > 16) is the alternating sum of the strand to its right.
    println!("target-strand ranks (order k: D rows, rank of d_B0 out of the D target, cycles):");
    for &(r, k) in &[(8usize, 0usize), (8, 6), (9, 7), (10, 4), (12, 4)] {
        let t = 5 + 2 * r;
        let tt = t - 2; // theta of the D target
        let total = tt + 3;
        let mut e = [0i64; 8];
        for l in 0..8usize {
            let deg = total as i64 - l as i64;
            if (0..=32).contains(&deg) {
                e[l] = harmonic_mults(b(l as i32), &ext[deg as usize])[k];
            }
        }
        let rank_out = e[4] - e[5] + e[6] - e[7];
        println!("  ({r},k{k}) target theta {tt}: strand {:?}, D rows {}, rank out {}, cycles {}", e, e[3], rank_out, e[3] - rank_out);
    }
    println!("order k t | d[0..7] | Braw kerG I3 free | D | deficit");
    for r in 3usize..=13 {
        let t = 5 + 2 * r;
        let mut k = r % 2;
        while k <= r.min(11) {
            let mut d = [0i64; 8];
            for l in 0..8usize {
                let deg = t as i64 + 3 - l as i64;
                if (0..=32).contains(&deg) {
                    d[l] = harmonic_mults(b(l as i32), &ext[deg as usize])[k];
                }
            }
            let braw = d[3] - d[2] + d[1] - d[0];
            let exact = t >= 17;
            let ker_g = if exact { d[3] - braw } else { -1 };
            let i3c = if t <= 32 { harmonic_mults(i3, &ext[t])[k] } else { 0 };
            let drows = if t >= 2 { harmonic_mults(b(3), &ext[t - 2])[k] } else { 0 };
            if d.iter().all(|x| *x == 0) && i3c == 0 && drows == 0 {
                k += 2;
                continue;
            }
            let free = if exact { ker_g + i3c } else { -1 };
            let deficit = if exact { (drows - free).max(0) } else { -1 };
            println!(
                "r{r} k{k} t{t} | {:?} | {braw} {} {i3c} {} | {drows} | {}",
                d,
                if exact { ker_g.to_string() } else { "n/a".into() },
                if exact { free.to_string() } else { "n/a".into() },
                if exact { deficit.to_string() } else { "n/a".into() }
            );
            k += 2;
        }
    }
}

#[path = "../vacuum_factor.rs"]
mod vf;
mod literal {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_vacuum_20261209/src/bin/shortcut.rs");
    pub fn check() {
        let mut cache = crate::vf::VacuumFactor::default();
        let mut factor_checks = 0;
        let mut signed_creation_checks = 0;
        let words = [3, 129, 257, 63, 0x0503, 0x8113, 255, 0x5761, 0xa5a5];
        for (t, u) in [(22, 0), (24, 1)] {
            let mut v = vec![0i64; L];
            v[0] = 1;
            let mut vac = projection(v, t, u);
            let s = inv(vac[0]);
            for x in &mut vac {
                *x = md(*x * s);
            }
            for (m, &x) in vac.iter().enumerate() {
                assert_eq!(cache.eval((t ^ fold(m)) as u8, u as u8, m as u16), x);
                factor_checks += 1;
            }
            for word in words {
                let mut ch = t;
                let mut direct = vac.clone();
                for j in (0..16).rev() {
                    if word >> j & 1 != 0 {
                        direct = op(&direct, ch, j, false, u);
                        ch ^= 1 << j.min(15 - j);
                    }
                }
                for m in [
                    0u16, 3, 65535, 65534, 65533, 65407, 65279, 65022, 65520, 65516, 32703, 49023,
                    65512, 65528,
                ] {
                    let m = m as usize;
                    let w = ch ^ fold(m);
                    let pre = w ^ fold(word);
                    let v = cache.eval(pre as u8, u as u8, m as u16);
                    let z = entry(word, pre).map_or(0, |(s, h)| {
                        assert_eq!(w, s);
                        md(h * v)
                    });
                    assert_eq!(direct[m], z, "{word} {m} {t} {u}");
                    signed_creation_checks += 1;
                }
            }
        }
        println!(
            "{}",
            serde_json::json!({"factor_checks_against_literal_P0":factor_checks,"ordered_creator_checks":signed_creation_checks,"seed_reads":0})
        );
    }
}
fn main() {
    literal::check();
}

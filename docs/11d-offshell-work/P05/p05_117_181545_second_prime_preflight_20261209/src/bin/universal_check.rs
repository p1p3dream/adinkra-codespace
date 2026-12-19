#[path = "vacuum65537.inc"]
mod vacuum;
use serde_json::Value;
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let x: Value = serde_json::from_slice(&std::fs::read(&a[1]).unwrap()).unwrap();
    let mut f = vacuum::VacuumFactor::default();
    for v in x["rows"].as_array().unwrap() {
        let t = v[0].as_u64().unwrap() as u8;
        for d in v[1].as_array().unwrap() {
            let pre = d[0].as_u64().unwrap() as u8;
            let p = (t.count_ones() % 2) as u8;
            let r = f.eval(pre, p, 65535);
            if r != 0 {
                println!(
                    "nonzero before selected seed: t={t}, pre={pre}, external_w={}, coefficient={}, vacuum_factor_at_full_mask={r}",
                    192 ^ t ^ pre,
                    d[1]
                );
                return;
            }
        }
    }
    panic!("all sectors vanish");
}

#[allow(dead_code)]
mod c {
    include!("../symbols.rs");
    pub fn run() {
        let ext = exterior();
        let rho = [9, 7, 5, 3, 1];
        for r in 0..=16 {
            let mut ls = vec![];
            for i in (r % 2..=r).step_by(2) {
                let d = r + i;
                let mut target = rho;
                target[0] += (r - i) as i16;
                let m = alt(rho, 0, 1, &ext[d.min(32 - d)], target);
                if m != 0 {
                    ls.push((i, m));
                }
            }
            println!("rad {r} : {ls:?}");
        }
    }
}
fn main() {
    c::run()
}

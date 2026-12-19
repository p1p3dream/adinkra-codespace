mod t {
    include!("ten_sparse.rs");
    pub fn out() {
        let a = data();
        let m = NAMES.map(|w| a.rows[&w]);
        let h: Vec<_> = a.rows.iter().filter(|(w, _)| w[1] == 0).collect();
        for l in include_str!("ten_four_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
        {
            let v = nums(l);
            let id = &v[..4];
            println!("ids {id:?}");
            for y in v[4..].chunks(4) {
                let read = |c: &Row| -> i64 { (0..4).map(|j| y[j] * c[id[j] as usize]).sum() };
                let axes: Vec<_> = h
                    .iter()
                    .flat_map(|(w, r)| std::iter::repeat(w[0] / 2).take(read(r) as usize))
                    .collect();
                println!(
                    "{y:?} {:?} axis {axes:?} tr {}",
                    m.map(|x| read(&x)),
                    read(&a.cost)
                );
            }
        }
    }
}
fn main() {
    t::out();
}

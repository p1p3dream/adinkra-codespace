include!("c1_layer.rs");
fn main(){let (_,p)=prices();for(w,r)in &p{let m=r.get(&[2,2,2,0,0]).unwrap_or(&0)+r.get(&[2,2,0,0,0]).unwrap_or(&0);if m>0{println!("{w:?} {m}");}}}

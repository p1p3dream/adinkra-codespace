use std::{fs,fmt::Write};
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn mode(i:usize)->usize{i.min(15-i)}
fn sg(i:usize)->i64{h(mode(i))}
fn g(i:usize,u:u8)->Option<(u8,i64)>{
 let k=mode(i);let b=1<<k; if (u&b!=0)!=(i<8){return None}
 Some((u^b,s((u&(b-1)).count_ones())*if i<8{-2*h(k)}else{1}))
}
// Signed decomposition (S_i + d D_i)/(2*h0), in actual active labels.
fn spec(kind:usize,i:usize)->(usize,i64,i64){if kind==0{(i,1,1)}else{(15-i,-1,sg(i))}}
fn act(kind:usize,i:usize,mask:usize)->Option<(usize,i64)>{
 let t=1<<i;if (mask&t!=0)!=(kind==0){return None;}
 Some((mask^t,s((mask&(t-1)).count_ones())))
}
type V=[i64;16];
fn raw(v:V,kind:usize,i:usize)->V{let mut z=[0;16];for (m,a) in v.into_iter().enumerate(){if let Some((k,c))=act(kind,i,m){z[k]+=a*c;}}z}
fn osc(v:V,label:usize,isleft:bool,hs:[i64;2])->V{
 let i=label;let mut z=raw(v,0,i);let p=raw(v,1,i^1);
 for j in 0..16{z[j]+=p[j]*hs[i/2]*if isleft{1}else{-1};}z
}
fn embed(b:u8,u:u8,hs:[i64;2])->V{
 let mut v=[0;16];v[0]=1;v[3]=hs[0];v[12]=hs[1];v[15]=hs[0]*hs[1];
 for i in (0..2).rev(){if u>>i&1!=0{v=osc(v,2*i+1,false,hs);}}
 for i in (0..2).rev(){if b>>i&1!=0{v=osc(v,2*i,true,hs);}}v
}
fn dot(a:V,b:V)->i64{(0..16).map(|k|a[k]*b[k]).sum()}
fn ctl(){
 // Two genuine pairs 0,1 from archive; native g bits and h match.
 let hs=[h(0),h(1)];let nat=[0,15,1,14];let mut count=0;
 for b in 0..4{for u in 0..4{for bb in 0..4{for ww in 0..4{
 let v=embed(b,u,hs);let w=embed(bb,ww,hs);
 assert_eq!(dot(v,w),if (b,u)==(bb,ww){dot(w,w)}else{0});
 }}}}
 for i in 0..4{for j in 0..4{for k in 0..2{for l in 0..2{for u in 0..4{for w in 0..4{
 let(mut sum,mut skip)=(0,0);
 for b in 0..4{let base=embed(b,u,hs);let out=embed(b,w,hs);let n=dot(out,out);
 assert_eq!(64%n,0);
 sum+=dot(out,raw(raw(base,l,j),k,i))*(64/n);
 skip+=dot(out,raw(base,k,i))*(64/n)*s(b.count_ones()+u.count_ones());}
 let (p,e,c)=spec(k,nat[i]);let(q,f,d)=spec(l,nat[j]);
 let triv=i64::from(p+q==15&&u==w)*sg(p);
 let twice=g(q,u).and_then(|(v,x)|g(p,v).map(|(z,y)|i64::from(z==w)*x*y)).unwrap_or(0);
 assert_eq!(sum,64*(triv+e*f*twice)/(c*d));
 let once=g(p,u).map(|(z,x)|i64::from(z==w)*x).unwrap_or(0);
 assert_eq!(skip,128*e*s(u.count_ones())*once/c);
 count+=1;
 }}}}}}
 println!("PASS {count} direct raw two-pair inverse-Fock checks (two-active and active then radical-parity mixed)");
}
fn main(){
 ctl();
 let raw=fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&raw[..8],b"SQPGATE1");
 let dst=std::env::args().nth(2).unwrap();
 let ga=|v:usize,i:usize,j:usize|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([raw[p],raw[p+1]]) as i64};
 let mut gts=String::from("label\tu\tout\tcoefficient\n");
 for i in 0..16{for u in 0..=255{if let Some((v,c))=g(i,u){writeln!(gts,"{i}\t{u}\t{v}\t{c}").unwrap();}}}
 fs::write(format!("{dst}/right-g.tsv"),gts).unwrap();
 let mut axial=String::from("slot\tradical_i\tactive_j\tAij\tAji\n");let mut count=0;
 for v in [0,2,3,4,5,7,8,9,10]{for i in 0..16{for j in 0..16{
   assert_eq!(ga(v,i,j),-ga(v,16+i,16+j));assert_eq!(ga(v,i,16+j),0);assert_eq!(ga(v,16+i,j),0);
   let x=ga(v,i,j);let y=ga(v,j,i);if x!=0||y!=0{writeln!(axial,"{v}\t{i}\t{j}\t{x}\t{y}").unwrap();count+=1;}
 }}}
 fs::write(format!("{dst}/axis.tsv"),axial).unwrap();
 let mut ops=String::from("kind\ti\tmapped_label\tDsign\th0\n");
 for k in 0..2{for i in 0..16{let(p,e,c)=spec(k,i);writeln!(ops,"{k}\t{i}\t{p}\t{e}\t{c}").unwrap();}}
 fs::write(format!("{dst}/raw-operator.tsv"),ops).unwrap();
 println!("9 raw axes, {count} oriented sparse rail records; factorized signed right g and raw operator tables sealed");
}

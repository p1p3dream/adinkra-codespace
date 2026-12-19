type S=Map<usize,QC>;
type Ops=Vec<Vec<S>>;
const ONE:QC=QC(I,O);
const ZERO:QC=QC(O,O);
const IZ:QC=QC(O,I);
fn ni(x:QC)->QC{QC(-x.0,-x.1)}
fn invert(x:QC)->QC{let n=x.0*x.0+x.1*x.1;QC(x.0/n,-x.1/n)}
fn ops(p:&str)->Ops{
 let data=fs::read(p).unwrap();assert_eq!(h(&data),"10f9d7ea72b31517f6dfdcb566b59ec0f99879360dd77a91624ac8ba00342ef2");
 let mut mats=Map::new();for l in std::str::from_utf8(&data).unwrap().lines(){
 let [a,b,t,i,j,n,d]:[i128;7]=l.split_ascii_whitespace().map(|x|x.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap();
 assert!((0..=1).contains(&t));assert!(mats.insert((a as usize,b as usize,i as usize,j as usize),QC(Q::n(n,d),O)).is_none());
 }
 let mut out=vec![];
 for up in [true,false]{for r in 0..5{
 let (i,j)=root(r,up);let mut full=Map::new();
 for (a,x) in corner(i){for(b,y)in corner(j){if a==b{continue}let(op1,op2,s)=if a<b{(a,b,-I)}else{(b,a,I)};
 for m in 0..32{for n in 0..32{if let Some(&c)=mats.get(&(op1,op2,m,n)){pc(&mut full,(m,n),x*y*c*QC(s,O));}}}
 }}
 let mut cols=vec![];
 for j in 0..16{let mut z=Map::new();for i in 0..16{
 let g=|i,j|full.get(&(i,j)).copied().unwrap_or(ZERO);
 let x=g(i,j)+IZ*g(i,j+16);assert_eq!(g(i+16,j)+IZ*g(i+16,j+16),IZ*x);pc(&mut z,i,x);
 }cols.push(z);}
 out.push(cols);
 }}out
}
fn ap(op:&[S],x:&S)->S{let mut z=Map::new();for (&i,&c) in x{for(&j,&a)in &op[i]{pc(&mut z,j,c*a);}}z}
fn single(o:&Ops,chi:u32)->Option<Map<usize,S>>{
 let ids:Vec<_>=(0..32usize).filter(|s|s.count_ones()%2==chi).collect();
 let tops:Vec<_>=ids.iter().copied().filter(|&s|(0..5).all(|r|{let(e,f)=root(r,true);ss(s,e,f).is_none()})).collect();assert_eq!(tops.len(),1);
 let native:Vec<_>=(0..16usize).filter(|&s|(0..5).all(|r|o[r][s].is_empty())).collect();assert_eq!(native.len(),1);
 let mut got=Map::from([(tops[0],Map::from([(native[0],ONE)]))]);let mut todo=std::collections::VecDeque::from([tops[0]]);
 while let Some(s)=todo.pop_front(){for r in 0..5{
 let(e,f)=root(r,false);let y=ap(&o[5+r],&got[&s]);
 if let Some((j,c))=ss(s,e,f){
 let want:S=y.into_iter().map(|(i,x)|(i,x*QC(I/c,O))).collect();
 if want.is_empty(){return None;}
 if let Some(v)=got.get(&j){if *v!=want{return None}}else{got.insert(j,want);todo.push_back(j);}
 }else if !y.is_empty(){return None;}
 }}
 if got.len()!=16{return None}
 for &s in &ids{for (g,up)in [true,false].into_iter().enumerate(){for r in 0..5{
 let(e,f)=root(r,up);let y=ap(&o[5*g+r],&got[&s]);
 let exp:S=if let Some((j,c))=ss(s,e,f){got[&j].iter().map(|(&i,&x)|(i,x*QC(c,O))).collect()}else{Map::new()};
 if y!=exp{return None;}
 }}}
 Some(got)
}
fn lifted_bank(o:&Ops,bank:&Map<[usize;2],S>)->(Map<[usize;2],S>,Value){
 assert!(single(o,0).is_none());let one=single(o,1).expect("odd native action");
 let singleton:Map<_,_>=one.iter().map(|(&i,v)|{assert_eq!(v.len(),1);(i,v.iter().map(|(&j,&c)|(1usize<<j,c)).collect::<S>())}).collect();
 let cols:std::collections::BTreeSet<_>=singleton.values().map(|v|*v.keys().next().unwrap()).collect();assert_eq!(cols.len(),16);
 let mut c0=None;for (&[a,b],t) in bank{
 let v=mul(&singleton[&a],&singleton[&b]);let (&k,&x)=v.first_key_value().unwrap();let s=t[&k]*invert(x);
 if let Some(c)=c0{assert_eq!(s,c);}else{c0=Some(s);}
 assert_eq!(*t,v.iter().map(|(&j,&x)|(j,x*s)).collect());
 }
 (bank.clone(),json!({"abstract_sheet":1,"opposite_sheet_intertwiner":false,"signed_generator_column_checks":160,"exact_exterior_square_checks":120,"pair_over_wedge2_scale":serc(c0.unwrap()),"one_creator_columns":one.iter().map(|(&i,v)|json!([i,v.iter().map(|(&j,&c)|json!([j,serc(c)])).collect::<Vec<_>>()])).collect::<Vec<_>>() }))
}

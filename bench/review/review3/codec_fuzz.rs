use gcompress::gseq::*;
fn rng(s:&mut u64)->u64{*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;s.wrapping_mul(0x9E3779B97F4A7C15)>>11}
fn main(){
  let a:Vec<u64>=std::env::args().skip(1).map(|x|x.parse().unwrap()).collect();
  let (from,to)=(a[0],a[1]); let mut h=0u64;
  for seed in from..to{
    let mut r=seed*7919+1; for _ in 0..5{rng(&mut r);}
    let ng=1+rng(&mut r)%8; let base=20+rng(&mut r)%6000; let mut gs:Vec<Vec<u8>>=vec![];
    for g in 0..ng{
      let mut v:Vec<u8>=vec![];
      let mode=rng(&mut r)%6;
      if g==0||mode==0{ let gc=rng(&mut r)%3; for _ in 0..rng(&mut r)%base{ let x=rng(&mut r); v.push(match gc{0=>b"ACGT"[(x%4)as usize],1=>b"GCGCGCAT"[(x%8)as usize],_=>b"AT"[(x%2)as usize]}); } }
      else { let src=gs[(rng(&mut r)%g) as usize].clone(); v=src;
        if mode%2==0 { v.reverse(); for b in v.iter_mut(){ *b=match *b{b'A'=>b'T',b'T'=>b'A',b'C'=>b'G',b'G'=>b'C',b'a'=>b't',b't'=>b'a',b'c'=>b'g',b'g'=>b'c',x=>x} } }
        let rate=[5,20,60,300,5000][(rng(&mut r)%5)as usize]; let mut o=vec![]; for b in v { let x=rng(&mut r)%rate; if x==0 {match rng(&mut r)%8{0=>{},1=>{for _ in 0..rng(&mut r)%40{o.push(b"ACGT"[(rng(&mut r)%4)as usize])}},_=>o.push(b"ACGT"[(rng(&mut r)%4)as usize])}} else {o.push(b)} } v=o; }
      if rng(&mut r)%4==0 && !v.is_empty(){ for _ in 0..rng(&mut r)%6{ let p=(rng(&mut r) as usize)%v.len(); let l=(rng(&mut r)%50) as usize; let e=(p+l).min(v.len()); let k=rng(&mut r)%4; for b in &mut v[p..e]{ *b=match k{0=>b'N',1=>b.to_ascii_lowercase(),2=>b'R',_=>b'n'} } } }
      if rng(&mut r)%5==0 { let c=v.clone(); for _ in 0..rng(&mut r)%6{v.extend_from_slice(&c[..c.len()/3]);} }
      gs.push(v);
    }
    let anchors=if rng(&mut r)%4==0 {1+(rng(&mut r)%3) as usize} else {0};
    let mut p=MatchParams::default(); match rng(&mut r)%5{0=>{p.k=17},1=>{p.step=1;p.slots=2},2=>{p.k=11;p.min_match=12;p.min_rep=4;p.min_near=4},3=>{p.k=32},_=>{}}
    let lens:Vec<u64>=gs.iter().map(|g|g.len() as u64).collect(); let all:Vec<u8>=gs.concat();
    let refr=if rng(&mut r)%5==0 && anchors==0 {symbols_of(gs[0].clone())} else {vec![]};
    let (enc,_)=encode_owned_ref(all.clone(),&p,&lens,anchors,refr.clone()).unwrap();
    h=h.wrapping_mul(31).wrapping_add(xxhash_rust::xxh3::xxh3_64(&enc));
    let s=GseqStream::open(&enc,all.len()).unwrap();
    let rr:&[u8]=if s.ref_len()>0{&refr}else{&[]};
    assert!(s.decode_all_ref(rr).unwrap()==all,"seed {seed}");
    for _ in 0..3{ let e=(rng(&mut r) as usize)%(all.len()+1); assert!(s.decode_prefix_ref(rr,e).unwrap()==all[..e],"prefix seed {seed} {e}");
      let mut q=vec![]; for _ in 0..3{let x=(rng(&mut r) as usize)%(all.len()+1);let y=(rng(&mut r) as usize)%(all.len()+1);q.push((x.min(y),x.max(y)))}
      for (o,&(x,y)) in s.decode_ranges_ref(rr,&q).unwrap().iter().zip(&q){assert!(o[..]==all[x..y],"range seed {seed}")} }
  }
  println!("{from}-{to} {h:016x}");
}

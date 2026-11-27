//! Parallel Karatsuba product-tree converter from a Fejer-Lagrange nodal polynomial
//! into an exact Gaussian-integer polynomial P(z) in Z[i][z] with an exact dyadic anchor
//! a = (a_num_re + i * a_num_im) / 2^{a_shift} in Q(i).

use num_bigint::BigInt;
use num_traits::Zero;
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::thread;
use std::time::Instant;

type GPolyAsc = Vec<(BigInt, BigInt)>;

fn c_add(a: &(BigInt, BigInt), b: &(BigInt, BigInt)) -> (BigInt, BigInt) {
    (&a.0 + &b.0, &a.1 + &b.1)
}
fn c_sub(a: &(BigInt, BigInt), b: &(BigInt, BigInt)) -> (BigInt, BigInt) {
    (&a.0 - &b.0, &a.1 - &b.1)
}
fn c_mul(a: &(BigInt, BigInt), b: &(BigInt, BigInt)) -> (BigInt, BigInt) {
    let p1 = &a.0 * &b.0;
    let p2 = &a.1 * &b.1;
    let p3 = (&a.0 + &a.1) * (&b.0 + &b.1);
    let im = p3 - &p1 - &p2;
    (p1 - p2, im)
}
fn c_zero() -> (BigInt, BigInt) {
    (BigInt::zero(), BigInt::zero())
}

fn f64_to_fp(x: f64, bits: usize) -> BigInt {
    if x == 0.0 {
        return BigInt::zero();
    }
    let raw = x.to_bits();
    let sign = (raw >> 63) != 0;
    let exp_raw = ((raw >> 52) & 0x7ff) as i32;
    let frac = raw & ((1u64 << 52) - 1);
    let (mant, exp): (u64, i32) = if exp_raw == 0 {
        (frac, -1022 - 52)
    } else {
        ((1u64 << 52) | frac, exp_raw - 1023 - 52)
    };
    let shift = exp + (bits as i32);
    let mut v = BigInt::from(mant);
    if shift >= 0 {
        v <<= shift as usize;
    } else {
        v >>= (-shift) as usize;
    }
    if sign { -v } else { v }
}

fn poly_add(a: &GPolyAsc, b: &GPolyAsc) -> GPolyAsc {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let v = match (a.get(i), b.get(i)) {
            (Some(x), Some(y)) => c_add(x, y),
            (Some(x), None) => x.clone(),
            (None, Some(y)) => y.clone(),
            (None, None) => unreachable!(),
        };
        out.push(v);
    }
    out
}

fn poly_sub(a: &GPolyAsc, b: &GPolyAsc) -> GPolyAsc {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let v = match (a.get(i), b.get(i)) {
            (Some(x), Some(y)) => c_sub(x, y),
            (Some(x), None) => x.clone(),
            (None, Some(y)) => (-&y.0, -&y.1),
            (None, None) => unreachable!(),
        };
        out.push(v);
    }
    out
}

fn poly_mul_exact(a: &[(BigInt, BigInt)], b: &[(BigInt, BigInt)]) -> GPolyAsc {
    let na = a.len();
    let nb = b.len();
    if na == 0 || nb == 0 {
        return vec![];
    }
    if na.min(nb) <= 32 {
        let mut out = vec![c_zero(); na + nb - 1];
        for i in 0..na {
            for j in 0..nb {
                let prod = c_mul(&a[i], &b[j]);
                out[i + j].0 += prod.0;
                out[i + j].1 += prod.1;
            }
        }
        return out;
    }
    let m = (na.max(nb) + 1) / 2;
    let a0 = &a[..m.min(na)];
    let a1 = if na > m { &a[m..] } else { &[] };
    let b0 = &b[..m.min(nb)];
    let b1 = if nb > m { &b[m..] } else { &[] };

    let z0 = poly_mul_exact(a0, b0);
    let z2 = poly_mul_exact(a1, b1);
    let sa = poly_add(&a0.to_vec(), &a1.to_vec());
    let sb = poly_add(&b0.to_vec(), &b1.to_vec());
    let z1_raw = poly_mul_exact(&sa, &sb);
    let z1 = poly_sub(&poly_sub(&z1_raw, &z0), &z2);

    let mut out = vec![c_zero(); na + nb - 1];
    for (i, v) in z0.into_iter().enumerate() {
        out[i].0 += v.0;
        out[i].1 += v.1;
    }
    for (i, v) in z1.into_iter().enumerate() {
        if i + m < out.len() {
            out[i + m].0 += v.0;
            out[i + m].1 += v.1;
        }
    }
    for (i, v) in z2.into_iter().enumerate() {
        if i + 2 * m < out.len() {
            out[i + 2 * m].0 += v.0;
            out[i + 2 * m].1 += v.1;
        }
    }
    out
}

fn shift_poly(p: &mut GPolyAsc, rshift: usize) {
    if rshift == 0 {
        return;
    }
    for (re, im) in p.iter_mut() {
        *re >>= rshift;
        *im >>= rshift;
    }
}

fn build_tree(
    nodes: &[(BigInt, BigInt)],
    alphas: &[(BigInt, BigInt)],
    inv_cap: &BigInt,
    fbits: usize,
    depth: usize,
) -> (GPolyAsc, GPolyAsc) {
    let n = nodes.len();
    if n == 1 {
        let q = vec![(-&nodes[0].0, -&nodes[0].1), (inv_cap.clone(), BigInt::zero())];
        let r = vec![alphas[0].clone()];
        return (q, r);
    }
    let mid = n / 2;
    let ((ql, rl), (qr, rr)) = if depth < 3 {
        thread::scope(|s| {
            let h1 = s.spawn(|| build_tree(&nodes[..mid], &alphas[..mid], inv_cap, fbits, depth + 1));
            let h2 = s.spawn(|| build_tree(&nodes[mid..], &alphas[mid..], inv_cap, fbits, depth + 1));
            (h1.join().unwrap(), h2.join().unwrap())
        })
    } else {
        (
            build_tree(&nodes[..mid], &alphas[..mid], inv_cap, fbits, depth + 1),
            build_tree(&nodes[mid..], &alphas[mid..], inv_cap, fbits, depth + 1),
        )
    };

    let (mut q, mut r1, mut r2) = if depth < 2 {
        thread::scope(|s| {
            let hq = s.spawn(|| poly_mul_exact(&ql, &qr));
            let hr1 = s.spawn(|| poly_mul_exact(&rl, &qr));
            let hr2 = s.spawn(|| poly_mul_exact(&ql, &rr));
            (hq.join().unwrap(), hr1.join().unwrap(), hr2.join().unwrap())
        })
    } else {
        (poly_mul_exact(&ql, &qr), poly_mul_exact(&rl, &qr), poly_mul_exact(&ql, &rr))
    };
    shift_poly(&mut q, fbits);
    shift_poly(&mut r1, fbits);
    shift_poly(&mut r2, fbits);
    let r = poly_add(&r1, &r2);
    (q, r)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let in_path = args.get(1).expect("usage: fejer_to_gpoly <in.txt> <out.gpoly> [fbits] [out_bits] [a_shift]");
    let out_path = args.get(2).expect("missing out.gpoly path");
    let fbits: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(1024);
    let out_bits: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(512);
    let a_shift: usize = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(15);

    let t0 = Instant::now();
    let f = File::open(in_path).expect("open input Fejer file");
    let mut lines = BufReader::new(f).lines();
    let hdr = lines.next().unwrap().unwrap();
    let mut it = hdr.split_whitespace();
    let m_nodes: usize = it.next().unwrap().parse().unwrap();
    let eps: f64 = it.next().unwrap().parse().unwrap();
    let ln_cap: f64 = it.next().unwrap().parse().unwrap();
    let a_re: f64 = it.next().unwrap().parse().unwrap();
    let a_im: f64 = it.next().unwrap().parse().unwrap();
    let inv_cap_f = (-ln_cap).exp();

    let inv_cap = f64_to_fp(inv_cap_f, fbits);
    let mut raw_nodes = Vec::with_capacity(m_nodes);
    let mut raw_alphas = Vec::with_capacity(m_nodes);
    for _ in 0..m_nodes {
        let l = lines.next().unwrap().unwrap();
        let mut t = l.split_whitespace();
        let nr: f64 = t.next().unwrap().parse().unwrap();
        let ni: f64 = t.next().unwrap().parse().unwrap();
        let ar: f64 = t.next().unwrap().parse().unwrap();
        let ai: f64 = t.next().unwrap().parse().unwrap();
        let nr_fp = (f64_to_fp(nr, fbits) * &inv_cap) >> fbits;
        let ni_fp = (f64_to_fp(ni, fbits) * &inv_cap) >> fbits;
        raw_nodes.push((nr_fp, ni_fp));
        raw_alphas.push((f64_to_fp(ar, fbits), f64_to_fp(ai, fbits)));
    }
    let mut perm: Vec<usize> = (0..m_nodes).collect();
    perm.sort_by_key(|&i| (i as u32).reverse_bits());
    let nodes: Vec<_> = perm.iter().map(|&i| raw_nodes[i].clone()).collect();
    let alphas: Vec<_> = perm.iter().map(|&i| raw_alphas[i].clone()).collect();

    println!("Building parallel Karatsuba product tree for M={m_nodes} (fbits={fbits}, out_bits={out_bits})...");
    let (q, r) = build_tree(&nodes, &alphas, &inv_cap, fbits, 0);
    println!("Tree built in {:.2}s! Q len={}, R len={}", t0.elapsed().as_secs_f64(), q.len(), r.len());

    let mut p = if eps == 0.0 {
        r
    } else {
        let eps_fp = f64_to_fp(eps, fbits);
        let mut eq: GPolyAsc = q
            .into_iter()
            .map(|(re, im)| ((re * &eps_fp) >> fbits, (im * &eps_fp) >> fbits))
            .collect();
        for (i, (re, im)) in r.into_iter().enumerate() {
            eq[i].0 += re;
            eq[i].1 += im;
        }
        eq
    };
    while p.len() > 1 && p.last().unwrap().0.is_zero() && p.last().unwrap().1.is_zero() {
        p.pop();
    }
    let deg = p.len() - 1;
    let rshift = fbits - out_bits;
    shift_poly(&mut p, rshift);

    let mut max_bits = 0u64;
    let mut lead_bits = 0u64;
    for (k, (re, im)) in p.iter().enumerate() {
        let b = re.bits().max(im.bits());
        if b > max_bits { max_bits = b; }
        if k == deg { lead_bits = b; }
    }
    let a_num_re = (a_re * ((1u64 << a_shift) as f64)).round() as i64;
    let a_num_im = (a_im * ((1u64 << a_shift) as f64)).round() as i64;
    println!(
        "EXACT GPOLY: deg={deg}, max_bits={max_bits}, lead_bits={lead_bits}, anchor=({a_num_re} + ({a_num_im})*i)/2^{a_shift}"
    );

    if let Some(parent) = std::path::Path::new(out_path).parent() {
        fs::create_dir_all(parent).unwrap();
    }
    let fout = File::create(out_path).unwrap();
    let mut w = BufWriter::new(fout);
    writeln!(w, "{} {} {} {}", deg, a_num_re, a_num_im, a_shift).unwrap();
    for (re, im) in &p {
        writeln!(w, "{} {}", re, im).unwrap();
    }
    println!("Wrote exact GPoly to {out_path} in {:.2}s!", t0.elapsed().as_secs_f64());
}

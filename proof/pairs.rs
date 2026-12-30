// Binary pair incidence for two direct restrictions and two submitted codes.
use std::{env, fs};

fn columns(n: usize, hex: &str) -> Vec<u32> {
    // Tr(t^s), where t^8=t^4+t^3+t^2+1.
    let mut p = [1usize; 256];
    for i in 1..=255 {
        let t = p[i - 1] << 1;
        p[i] = if t >= 256 { t ^ 0x11d } else { t };
    }
    assert_eq!(p[255], 1);
    for i in 1..255 {
        assert!(!p[..i].contains(&p[i]));
    }
    let tr: Vec<u32> = (0..255)
        .map(|s| (0..8).fold(0, |a, j| a ^ p[(s << j) % 255]) as u32)
        .collect();
    assert!(tr.iter().all(|&x| x < 2));
    // E_5 vector dual to the first standard E_95 basis row.
    let mut choices = Vec::new();
    for z in 1..=255 {
        let e: Vec<u32> = (0..255)
            .map(|i| {
                (0..8)
                    .filter(|&j| z >> j & 1 == 1)
                    .fold(0, |a, j| a ^ tr[(5 * i + j) % 255])
            })
            .collect();
        if (0..8).all(|j| {
            (0..255).fold(0, |a, i| a ^ (tr[(95 * i + j) % 255] & e[i])) == u32::from(j == 0)
        }) {
            choices.push(e);
        }
    }
    assert_eq!(choices.len(), 1);
    let e = &choices[0];
    // Columns of the binary 26-row basis of A on the retained positions.
    let mut out = Vec::new();
    let digits: Vec<_> = hex.chars().rev().map(|x| x.to_digit(16).unwrap()).collect();
    assert_eq!(digits.len(), 64);
    assert!(digits[63] < 8);
    for i in 0..255 {
        if digits[i / 4] >> (i % 4) & 1 == 0 {
            continue;
        }
        let mut b = 1;
        for a in [254, 252, 250] {
            for j in 0..8 {
                b = (b << 1) | tr[(a * i + j) % 255];
            }
        }
        out.push((b << 1) | e[i]);
    }
    assert_eq!(out.len(), n);
    out
}
fn restricted(n: usize, mask: &str) -> u64 {
    let c = columns(n, mask);
    // The constant row gives parity zero for all supports of size four.
    let mut count = vec![0u32; 1 << 25];
    let mut pairs = vec![0u64; n * n];
    for pass in 0..2 {
        for i in 3..n {
            for j in 2..i {
                for k in 1..j {
                    let a = c[i] ^ c[j] ^ c[k];
                    for l in 0..k {
                        let v = &mut count[(a ^ c[l]) as usize];
                        if pass == 0 {
                            *v += 1;
                            continue;
                        }
                        let mult = (*v - 1) as u64;
                        if mult == 0 {
                            continue;
                        }
                        for (x, y) in [(i, j), (i, k), (i, l), (j, k), (j, l), (k, l)] {
                            pairs[x * n + y] += mult;
                        }
                    }
                }
            }
        }
    }
    let mut best = (u64::MAX, 0, 0);
    let mut sum = 0u64;
    for i in 1..n {
        for j in 0..i {
            let b = pairs[i * n + j];
            assert_eq!(b % 15, 0);
            sum += b / 15;
            best = best.min((b / 15, i, j));
        }
    }
    assert_eq!(sum % 28, 0);
    println!("n={n} words in shortened C2 of weight 8: {}, minimum pair incidence {} at ({},{}), Pauli lower bound {}",sum/28,best.0,best.1,best.2,3*best.0);
    3 * best.0
}
fn submitted(n: usize, file: &str) -> u64 {
    let text = fs::read_to_string(file).unwrap();
    assert_eq!(text.lines().count(), 42);
    let mut c = vec![[0u64; 3]; n];
    for line in text.lines() {
        let b = line.as_bytes();
        assert_eq!(b.len(), 2 * n + 1);
        assert_eq!(b[n], b'|');
        for i in 0..n {
            for (k, j) in [i + n + 1, i].into_iter().enumerate() {
                assert!(matches!(b[j], b'0' | b'1'));
                c[i][k] = (c[i][k] << 1) | (b[j] - b'0') as u64;
            }
            c[i][2] = c[i][1] ^ c[i][0];
        }
    }
    let cap = 2 * 81 * (n - 2) * (n - 3) * (n - 4) / 6;
    let mut list = Vec::with_capacity(cap);
    for t in 0..2 {
        for i in 4..n {
            for j in 3..i {
                for k in 2..j {
                    for a in c[t] {
                        for b in c[i] {
                            for d in c[j] {
                                for f in c[k] {
                                    list.push(((a ^ b ^ d ^ f) << 1) | (t as u64));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(list.len(), cap);
    list.sort_unstable();
    let mut total = 0u64;
    let mut i = 0;
    while i < list.len() {
        let s = list[i] >> 1;
        let mut cnt = [0u64; 2];
        while i < list.len() && list[i] >> 1 == s {
            cnt[(list[i] & 1) as usize] += 1;
            i += 1;
        }
        total += cnt[0] * cnt[1];
    }
    assert_eq!(total % 20, 0);
    println!(
        "n={n} submitted Pauli pair incidence at (0,1) = {} from {} cross-pairs",
        total / 20,
        total
    );
    total / 20
}
fn main() {
    let files: Vec<_> = env::args().skip(1).collect();
    assert_eq!(files.len(), 2);
    for ((n, m), file) in [
        (
            155,
            "700e04b52c1fd93f9e861088a788b5f3ed78e98674a871ffffdf7ffdff7ffe7f",
        ),
        (
            163,
            "6eb142ff54624d16e7aff1bb265791a58df75ac3df0de7aeffdf7fbdfe7f7e1f",
        ),
    ]
    .into_iter()
    .zip(files)
    {
        let low = restricted(n, m);
        let exact = submitted(n, &file);
        assert!(low > exact);
    }
    println!("PASS");
}

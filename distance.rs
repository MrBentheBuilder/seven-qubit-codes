use std::{env, fs, thread};
const MASK: usize = (1 << 22) - 1;
// A permutation makes the index efficient even for highly structured checks.
// Full syndromes are compared for every positive filter response.
fn index(v: u64) -> usize {
    (v.wrapping_mul(0x9e3779b97f4a7c15) >> 36) as usize
}
fn check(dir: &str, n: usize) -> u64 {
    let h = fs::read_to_string(format!("{dir}/H{n}.txt")).unwrap();
    let mut col = vec![[0u64; 3]; n];
    assert_eq!(h.lines().count(), if n == 146 { 41 } else { 42 });
    for (r, line) in h.lines().enumerate() {
        let b = line.as_bytes();
        assert_eq!(b.len(), 2 * n + 1);
        assert_eq!(b[n], b'|');
        for i in 0..n {
            for (j, t) in [n + 1 + i, i].into_iter().enumerate() {
                assert!(matches!(b[t], b'0' | b'1'));
                col[i][j] |= ((b[t] - b'0') as u64) << r;
            }
            col[i][2] = col[i][0] ^ col[i][1];
        }
    }
    let count = 1 + n * 3 + n * (n - 1) / 2 * 9 + n * (n - 1) * (n - 2) / 6 * 27;
    let mut ball = Vec::with_capacity(count);
    ball.push(0);
    for i in 0..n {
        for a in col[i] {
            ball.push(a);
            for j in 0..i {
                for b in col[j] {
                    ball.push(a ^ b);
                    for k in 0..j {
                        for c in col[k] {
                            ball.push(a ^ b ^ c);
                        }
                    }
                }
            }
        }
    }
    assert_eq!(ball.len(), count);
    let mut offsets = vec![0u32; MASK + 2];
    let mut filter = vec![0u64; MASK + 1];
    for &v in &ball {
        let t = index(v) & MASK;
        offsets[t] += 1;
        filter[t] |= 1 << (index(v) >> 22);
    }
    let mut prefix = 0;
    for x in &mut offsets {
        prefix += *x;
        *x = prefix;
    }
    let mut sorted = vec![0u64; ball.len()];
    for v in ball {
        let p = &mut offsets[index(v) & MASK];
        *p -= 1;
        sorted[*p as usize] = v;
    }
    for w in offsets.windows(2) {
        let g = &mut sorted[w[0] as usize..w[1] as usize];
        g.sort_unstable();
        assert!(g.windows(2).all(|z| z[0] != z[1]), "ball duplicate {n}");
    }
    let mut shell = 0u64;
    for i in 3..n {
        for j in 2..i {
            for k in 1..j {
                for a in col[i] {
                    for b in col[j] {
                        for c in col[k] {
                            let abc = a ^ b ^ c;
                            for d in &col[..k] {
                                for &x in d {
                                    shell += 1;
                                    let v = abc ^ x;
                                    let t = index(v) & MASK;
                                    if (filter[t] >> (index(v) >> 22)) & 1 == 1 {
                                        let g =
                                            &sorted[offsets[t] as usize..offsets[t + 1] as usize];
                                        assert!(!g.contains(&v), "shell-ball match {n}");
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(shell, (n * (n - 1) * (n - 2) * (n - 3) / 24 * 81) as u64);
    println!("PASS {dir} n={n} distinct_ball={count} shell={shell} shell_ball_matches=0");
    shell
}
fn main() {
    assert!(usize::BITS >= 64);
    let jobs = [
        ("seven", 146),
        ("seven", 149),
        ("seven", 153),
        ("seven", 155),
        ("seven", 157),
        ("seven", 161),
        ("seven", 163),
        ("parent", 155),
        ("parent", 163),
    ];
    let workers = env::args()
        .nth(1)
        .map(|a| a.parse::<usize>().unwrap())
        .unwrap_or(2);
    let mut totals = Vec::new();
    for part in jobs.chunks(workers) {
        let handles: Vec<_> = part
            .iter()
            .map(|&(d, n)| thread::spawn(move || check(d, n)))
            .collect();
        for h in handles {
            totals.push(h.join().unwrap())
        }
    }
    let s: u64 = totals[..7].iter().sum();
    let r: u64 = totals[7..].iter().sum();
    assert_eq!(s, 13172851476);
    assert_eq!(r, 4169270070);
    println!("PASS seven={s} restrictions={r} total={}", s + r);
}

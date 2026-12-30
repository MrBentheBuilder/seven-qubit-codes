// Independent incidence check using only emitted matrices and a canonical
// cut between the first and last halves of each remaining ordered support.
use std::fs;
fn cols(dir: &str, n: usize) -> Vec<[u64; 3]> {
    let mut c = vec![[0; 3]; n];
    let txt = fs::read_to_string(format!("{dir}/H{n}.txt")).unwrap();
    assert_eq!(txt.lines().count(), 42);
    for row in txt.lines() {
        let (x, z) = row.split_once('|').unwrap();
        assert_eq!((x.len(), z.len()), (n, n));
        for ((a, b), cell) in x.bytes().zip(z.bytes()).zip(c.iter_mut()) {
            assert!((48..50).contains(&a) && (48..50).contains(&b));
            cell[0] = cell[0] * 2 + (a - 48) as u64;
            cell[1] = cell[1] * 2 + (b - 48) as u64;
            cell[2] = cell[0] ^ cell[1];
        }
    }
    c
}
fn restricted(n: usize) -> (usize, usize) {
    // The X halves span the projected A. Count weights for binary Z words.
    let c: Vec<_> = cols("parent", n).into_iter().map(|v| v[0]).collect();
    let mut entries = Vec::with_capacity(n * (n - 1) * (n - 2) * (n - 3) / 24);
    for d in 3..n {
        for b in 2..d {
            for a in 1..b {
                for i in 0..a {
                    entries.push((
                        c[i] ^ c[a] ^ c[b] ^ c[d],
                        [i as u8, a as u8, b as u8, d as u8],
                    ));
                }
            }
        }
    }
    entries.sort_unstable();
    let mut count = 0;
    let mut pairs = vec![0; n * n];
    for (i, (s, u)) in entries.iter().enumerate() {
        for (t, v) in &entries[i + 1..] {
            if t != s {
                break;
            }
            if u[3] >= v[0] {
                continue;
            }
            let all = [u[0], u[1], u[2], u[3], v[0], v[1], v[2], v[3]];
            count += 1;
            for (j, &x) in all.iter().enumerate() {
                for &y in &all[..j] {
                    pairs[x as usize * n + y as usize] += 1;
                }
            }
        }
    }
    let mut low = usize::MAX;
    for i in 1..n {
        for j in 0..i {
            low = low.min(pairs[i * n + j]);
        }
    }
    (count, low)
}
fn seven(n: usize) -> usize {
    let c = cols("seven", n);
    // After removing sites 0 and 1, the three smallest go with site 0.
    // Store the largest of those versus the smallest of the remaining three.
    let mut v = Vec::new();
    for side in 0..2 {
        for i in 2..n - 2 {
            for j in i + 1..n - 1 {
                for k in j + 1..n {
                    let label = if side == 0 { k * 2 } else { i * 2 + 1 };
                    for a in c[side] {
                        for b in c[i] {
                            for d in c[j] {
                                for e in c[k] {
                                    v.push(((a ^ b ^ d ^ e) << 9) | label as u64);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    v.sort_unstable();
    let mut count = 0;
    for (i, &x) in v.iter().enumerate() {
        if x & 1 == 1 {
            continue;
        }
        for &y in &v[i + 1..] {
            if y >> 9 != x >> 9 {
                break;
            }
            if y & 1 == 1 && ((y & 511) >> 1) > ((x & 511) >> 1) {
                count += 1;
            }
        }
    }
    count
}
fn main() {
    for n in [155, 163] {
        let (w, b) = restricted(n);
        let a = seven(n);
        println!("n={n} words={w} min={b} submitted={a}");
        assert_eq!(
            (w, b, a),
            if n == 155 {
                (230494, 454, 31)
            } else {
                (350569, 617, 30)
            }
        );
        assert!(a < 3 * b);
    }
    println!("PASS");
}

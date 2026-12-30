//! Separate computation for the binary [[255,213,8]] construction in
//! Galindo, Hernando and Sastriques-Guardiola, arXiv:2612.11065, sec. 4.5.
//! No inputs and no dependencies. Compile with rustc --edition 2021 -O masks.rs
use std::collections::BTreeMap;
const N: usize = 255;
const DIM: usize = 10;
const ORDER: usize = 1 << DIM;
type Gram = [u16; DIM];

fn multiply(a: u8, b: u8) -> u8 {
    let mut p = 0u16;
    for i in 0..8 {
        if (a >> i) & 1 != 0 {
            p ^= (b as u16) << i;
        }
    }
    for i in (8..=14).rev() {
        if (p >> i) & 1 != 0 {
            p ^= 0x11d << (i - 8);
        }
    }
    p as u8
}
fn tr(mut a: u8) -> u8 {
    let mut s = 0;
    for _ in 0..8 {
        s ^= a;
        a = multiply(a, a);
    }
    assert!(s < 2);
    s
}
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
struct Word([u64; 4]);
impl Word {
    fn make(f: impl Fn(usize) -> bool) -> Self {
        let mut v = Self::default();
        for i in 0..N {
            if f(i) {
                v.0[i / 64] |= 1 << (i % 64);
            }
        }
        v
    }
    fn plus(self, rhs: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] ^ rhs.0[i]))
    }
    fn times(self, rhs: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] & rhs.0[i]))
    }
    fn weight(self) -> u32 {
        self.0.iter().map(|x| x.count_ones()).sum()
    }
    fn dot(self, v: Self) -> bool {
        self.times(v).weight() % 2 == 1
    }
}
fn ambient() -> Vec<Word> {
    (0..N).map(|j| Word::make(|i| i == j)).collect()
}
// Intersect a space with one hyperplane by updating its basis directly.
// The removed vector, when present, is a complementary direction.
fn impose(space: &mut Vec<Word>, normal: Word) -> Option<Word> {
    let pivot = space.iter().position(|x| x.dot(normal))?;
    let u = space.swap_remove(pivot);
    for v in space {
        if v.dot(normal) {
            *v = v.plus(u);
        }
    }
    Some(u)
}

// Proposition 4.1(ii)-(iii). Construct the dual spaces directly.
// Polynomial-basis bits of t^(b*i) span E_b for the full orbits.
fn dual_spaces(second_orbit: bool) -> (Vec<Word>, Vec<Word>) {
    let mut t = [1u8; N];
    for i in 1..N {
        t[i] = multiply(2, t[i - 1]);
        assert!(t[i] != 1);
    }
    assert_eq!(multiply(2, t[N - 1]), 1);
    let orbit = |b: usize| {
        (0..8)
            .map(|j| Word::make(|i| (t[(b * i) % N] >> j) & 1 != 0))
            .collect::<Vec<_>>()
    };
    let mut d = orbit(N - 1);
    d.extend(orbit(N - 3));
    let mut v = orbit(N - 5);
    v.push(Word::make(|_| true));
    // Pairing Tr(c X^5) with Tr(t^j X^95) gives Tr(c t^(8j))
    // since 5 + 95*8 = 0 mod 255.
    let matches: Vec<u8> = (1..=255u8)
        .filter(|&c| (0..8).all(|j| tr(multiply(c, t[8 * j])) == u8::from(j == 0)))
        .collect();
    assert_eq!(matches.len(), 1);
    let c = if second_orbit { 1 } else { matches[0] };
    assert_eq!(matches[0], t[231]);
    // Cover every nonzero coefficient by coordinate permutations.
    let mut covered = [false; 256];
    for seed in [0, 231] {
        for power in [1, 128, 128 * 128, 128 * 128 * 128] {
            for j in 0..N {
                covered[t[(seed * power + 5 * j) % N] as usize] = true;
            }
        }
    }
    assert!(covered[1..].iter().all(|&x| x));
    let last = Word::make(|i| tr(multiply(c, t[(5 * i) % N])) != 0);
    for j in 0..8 {
        let split = Word::make(|i| tr(t[(95 * i + j) % N]) != 0);
        assert_eq!(last.dot(split), tr(multiply(c, t[8 * j])) != 0);
        if !second_orbit {
            assert_eq!(last.dot(split), j == 0);
        }
        assert!(d.iter().chain(v.iter()).all(|w| !w.dot(split)));
    }
    v.push(last);
    let a: Vec<Word> = d.iter().chain(v.iter()).copied().collect();
    assert_eq!((d.len(), v.len()), (16, DIM));
    assert!(d.iter().all(|x| a.iter().all(|y| !x.dot(*y))));
    let mut test = ambient();
    for &row in &a {
        assert!(impose(&mut test, row).is_some());
    }
    assert_eq!(test.len(), N - 26);
    println!("Direct dual construction: dim D=16, dim A=26, split coefficient 0x{c:02x}");
    (d, v)
}
fn gram(m: Word, v: &[Word]) -> Gram {
    std::array::from_fn(|i| {
        (0..DIM)
            .map(|j| u16::from(m.dot(v[i].times(v[j]))) << j)
            .sum()
    })
}
// Tabulate y -> H(m)y on all 1024 vectors rather than eliminating rows of H.
fn action(h: Gram) -> [u16; ORDER] {
    let mut a = [0; ORDER];
    for i in 0..DIM {
        for j in 0..1 << i {
            a[j + (1 << i)] = a[j] ^ h[i];
        }
    }
    a
}
fn tab(t: &[Word], v: &[Word]) -> Vec<(Word, [u16; ORDER])> {
    assert_eq!(t.len(), DIM);
    (0..ORDER)
        .map(|k| {
            let mut w = Word::default();
            for j in 0..DIM {
                if (k >> j) & 1 == 1 {
                    w = w.plus(t[j]);
                }
            }
            (w, action(gram(w, v)))
        })
        .collect()
}

fn dimension(size: u32) -> u32 {
    assert!(size.is_power_of_two());
    size.trailing_zeros()
}
fn main() {
    run(false);
    if std::env::args().any(|s| s == "--all-splits") {
        run(true);
    }
}
fn run(second_orbit: bool) {
    let (d, v) = dual_spaces(second_orbit);
    let mut b = ambient();
    for &x in &d {
        for &y in d.iter().chain(v.iter()) {
            impose(&mut b, x.times(y));
        }
    }
    let mut r = b.clone();
    let mut t = Vec::new();
    for &x in &v {
        for &y in &v {
            if let Some(u) = impose(&mut r, x.times(y)) {
                t.push(u);
            }
        }
    }
    println!("dim B={} dim R={} dim B/R={}", b.len(), r.len(), t.len());
    assert_eq!((b.len(), r.len(), t.len()), (95, 75, 20));
    assert!(r
        .iter()
        .all(|z| z.weight() % 4 == 0 && b.iter().all(|x| !z.dot(*x))));
    let g = action(gram(Word::make(|_| true), &v));
    assert_eq!(g.iter().filter(|&&x| x == 0).count(), 128);
    let left = tab(&t[..DIM], &v);
    let right = tab(&t[DIM..], &v);
    let mut hist = BTreeMap::new();
    // Columns: all, first failure J, first failure ker H/J,
    // first failure ker (H+G)/J, H=0 survivors, H=G survivors, other.
    let mut counts = [[0usize; 7]; 4];
    let mut other_example = None;
    for (u, p) in &left {
        for (w, q) in &right {
            let m = u.plus(*w);
            let z = (m.weight() % 4) as usize;
            assert_eq!(z & 1, ((p[256] ^ q[256]) >> 8) as usize & 1);
            assert_eq!(
                z,
                (u.weight() + w.weight() - 2 * u.times(*w).weight()) as usize % 4
            );
            let mut h_count = 0;
            let mut k_count = 0;
            let mut j_count = 0;
            for i in 0..ORDER {
                let x = p[i] ^ q[i];
                h_count += u32::from(x == 0);
                k_count += u32::from(x == g[i]);
                j_count += u32::from(x == 0 && g[i] == 0);
            }
            let h = dimension(h_count);
            let k = dimension(k_count);
            let j = dimension(j_count);
            *hist.entry((z, 10 - h, 10 - k, 10 - j)).or_insert(0usize) += 1;
            let reason = if j == 1 {
                1
            } else if h - j == 1 {
                2
            } else if k - j == 1 {
                3
            } else if h == 10 {
                4
            } else if k == 10 {
                5
            } else {
                other_example = Some(m);
                6
            };
            counts[z][0] += 1;
            counts[z][reason] += 1;
        }
    }
    println!("residue rank_H rank_HplusG rank_stack count");
    for ((z, a, b, c), n) in hist {
        println!("{z} {a} {b} {c} {n}");
    }
    println!("residue total J kerH/J ker(H+G)/J Hzero Hfull other");
    for (i, row) in counts.iter().enumerate() {
        assert_eq!(row[0], row[1..].iter().sum());
        println!(
            "{i} {} {} {} {} {} {} {}",
            row[0], row[1], row[2], row[3], row[4], row[5], row[6]
        );
    }
    assert_eq!(counts.iter().map(|row| row[0]).sum::<usize>(), 1 << 20);
    assert_eq!(other_example, None);
    assert_eq!(counts.map(|r| r[4]), [1, 0, 0, 0]);
    assert_eq!(counts.map(|r| r[5]), [0, 0, 0, 1]);
    println!("PASS");
}

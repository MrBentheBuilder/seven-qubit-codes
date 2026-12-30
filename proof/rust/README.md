# Independent check of coordinate restrictions

The input is the 255-coordinate, 213-logical-qubit row of [Galindo, Hernando and Sastriques-Guardiola, Sections 4.1, 4.2 and 4.5](https://arxiv.org/pdf/2612.11065). The script contains all required parameters. It uses Rust 1.63 or later and the standard library.

    rustc --edition 2021 -O -C overflow-checks=yes masks.rs
    ./masks
    ./masks --all-splits

Windows users can invoke ./masks.exe. Compare with masks.log and all-splits.log respectively. The default run uses the paper's specified split. The second run checks a second orbit as well.

## Independent construction

Put t equal to the primitive root in the paper and index sites by X=t^i, 0≤i<255. For an exponent b with orbit of size eight, the eight coordinate bits of X^b span E_b by nondegeneracy of the trace pairing. Proposition 4.1 gives the following dual spaces directly.

    D = C^⊥  = E_{−1} ⊕ E_{−3}
    A = C2^⊥ = D ⊕ E_{−5} ⊕ E_0 ⊕ <Tr(cX^5)>

The last line in this expression must pair to 1 against the first standard row of E_95 and 0 against its other seven rows. The pairing of Tr(cX^5) and Tr(t^j X^95) equals Tr(c t^(8j)). This follows on expanding the traces and summing monomials, since 5+8·95 is divisible by 255. The program solves these eight constraints and then checks the actual binary dot products. It obtains c=t^231, or 0xf5 in polynomial coordinates. It checks dimension 16 for D and 26 for A.

## Mask test

Write B for the annihilator of all products d·a taken coordinate by coordinate, with d in D and a in A. Write R for the corresponding space using a,a' in A instead. For a mask m in B let H be the retained pairing on A/D, and G the full pairing. Intersect the ambient space with the defining hyperplanes of B, then intersect B with the remaining product constraints for R. Each time the dimension drops at this second stage, record the vector removed from the current basis. These 20 vectors span a complement to R inside B. Every basis vector of R has weight divisible by four and is orthogonal to B, so weight modulo four is constant on each quotient class.

The preserved graph operator on A/D is self-adjoint for both H and G and has no binary eigenvalue. Hence J=ker H ∩ ker G, ker H / J and ker(H+G) / J are invariant subquotients, none of dimension one. The Rust implementation computes dimensions by counting the vectors in each kernel. It evaluates all 1,024 vectors on all 1,048,576 classes, with two tables for complementary ten-dimensional halves of B/R. The first table in the output gives the corresponding rank distributions. The second records a class in the first applicable exclusion column, in the order listed above. Its last columns distinguish surviving forms equal to zero, equal to G and all others. The full mask lies in B and produces G. The class of zero produces the zero form. Since the map from B to forms has kernel R, the surviving classes are precisely R and its all-ones translate. All their masks preserve stabilizer commutation by the zero or unchanged pairings, respectively. Each class contains 2^75 masks. Preserving commutation alone does not guarantee retention of the parent rank or a given code distance.

## Optional extension to the other hyperplanes of E_95

Allow any seven-dimensional subspace of E_95 to stay in C2 while all other orbit assignments remain fixed. By the perfect pairing with E_5 each choice corresponds to exactly one nonzero coefficient c. Permuting coordinates by X ↦ aX multiplies c by a^5. Permuting coordinates by X ↦ X^2 replaces c by c^128 because the absolute trace is invariant under the 128th power. These permutations preserve D and the full E_{−5} and E_0 summands. On exponents modulo 255 the first operation adds multiples of five and the second multiplies by 128, whose residue has order four modulo five. The two orbit representatives c=t^231 and c=1 therefore suffice. The program checks coverage of all 255 coefficients. The second computation gives different rank counts, but still only H=0 and H=G survive. The conclusion concerns direct restriction of all rows of any admissible parent with the specified spaces and graph property. It does not classify other alterations of the stabilizer.

## Controls

Three separate source perturbations were rejected in local tests. Replacing the field polynomial by 0x11b failed the primitive-element check. Duplicating a dual row in place of the split row failed independence. Duplicating a quotient direction in place of another doubled the number of zero-form classes, triggering the uniqueness check.


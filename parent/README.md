# A direct 42-row parent and two restricted stabilizers

The source for the family and its support of weight eight is [Galindo, Hernando and Sastriques-Guardiola, Sections 3 and 4, in particular Definition 3.5 and Tables 1 and 2](https://arxiv.org/pdf/2612.11065). The following reproducible member uses a particular choice of coupling for the authors' 255-qubit, 213-logical-qubit row. The calculation below constructs the stabilizer via parity checks. The two restrictions use the masks in parent.py. No equivalence claim is made about other constructions with matching parameters.

Run `python -B parent.py` with Python 3.10 or later and assertions enabled. No additional packages are needed. The program recomputes all files and compares the bytes. Use `python -B parent.py --write` if the files are missing. Existing files must agree. The expected output is parent.log. Each H file uses binary X|Z rows, leftmost digit first in retained position order. Each .logical file uses zero-based indices after restriction. The least significant mask bit is coordinate 1 in the paper.

## Constructing the rows

Put ξ = t in F₂[t]/(t⁸+t⁴+t³+t²+1). Index positions by i=0,…,254, with evaluation point ξⁱ. For any b used here, let E(b) be the eight ordered binary rows with entries Tr(ξ^(j+bi)), 0≤j<8, using absolute field trace. D consists of E(−1) and E(−3). Write L=E(95), K=E(5). Choose e in the span of K whose dot products against L in order form (1,0,…,0). The script checks uniqueness by evaluating all 256 choices.

Let V have rows 1 (all ones), L₀, e, L₁,…,L₇. Let A be the span of D and V. Then D and A have dimensions 16 and 26. Direct calculation gives D orthogonal to A and

    VVᵀ = diag(1, [[0,1],[1,0]], 0₇).

For identification with the paper, two field monomial evaluation rows pair to zero unless their exponents sum to zero modulo 255. The orbit of 95 is the negative of the orbit of 5. The missing orbits 1 and 3 give D=C^⊥. The missing orbits 0 and 5 add 1 and L to the dual checks for C₂. Splitting the first trace row of orbit 95 into C₁ adds exactly e as the final check. These orthogonalities and the dimension count give A=C₂^⊥. In particular G₁ has rows 1, K, L₀ in the order of Section 4.5.

Take X block diagonal with the two companion matrices for t³+t+1 and t⁷+t+1, with ones on the superdiagonal. The script checks that X and X+I are invertible and that X(VVᵀ) is symmetric. Take the rows

    (D | 0), (0 | D), (V | XV).

They commute and have rank 42. Let P=G₁Vᵀ. It is invertible. In the paper's mixed-row notation the coupling is A₁=P Xᵀ P⁻¹. Indeed A₁P=G₁(XV)ᵀ, so all mixed normalizer rows (G₁ | A₁G₁) commute with those 42 rows. The normalizer also contains C₂×C₂. Their combined dimension 10+2·229=468 fills the entire symplectic orthogonal complement. This describes one admissible coupling and does not assume a unique published stabilizer matrix.

## Certifying the distance

The script explicitly checks every binary coefficient row of the field-valued columns (ξ^(−bi)) for b=1,…,4 in D and b=0,…,6 in A. On any w distinct evaluation points, w successive such checks give an invertible Vandermonde matrix times an invertible diagonal matrix. Therefore C=D^⊥ has minimum weight at least 5 and C₂=A^⊥ has minimum weight at least 8.

For any nonzero normalizer row (u,v) inside C₂×C₂ the support union has size at least 8. Otherwise u,v,u+v are nonzero in C since A₁ and A₁+I are invertible. The size of the support union is half the sum of these three binary weights, at least 8 by integrality. This reasoning applies to every admissible coupling for the fixed spaces.

For both masks the restricted dot product agrees with the full dot product on A, checked on all 26² ordered basis pairs. Restriction is injective on A. Each stabilizer lies in A×A because its normalizer contains C₂×C₂. Thus even when the admissible coupling varies, all 42 stabilizer dimensions remain and commutation is preserved. Any word commuting with the restricted rows pads by zeros to a normalizer word of the same weight in the parent. This proves the lower bound also for each restriction.

The authors' Table 2 word Y on positions 10,58,93,95,117,118,136,155 belongs to C₂, with all positions retained. The program checks that adding Y to the restricted A basis raises rank from 26 to 27. Thus (Y,0) is a logical operator of weight eight, outside every restricted stabilizer covered above. The two restricted codes have exact distance eight and are pure. Their k values are 155−42=113 and 163−42=121.

As negative controls the checker also removes the first retained coordinate in each mask and detects a violated commutation. Toggling that site in the logical support also gives a nonzero syndrome. These tests address the specific coordinate labels and the specified parent family. Relabeling requires relabeling the masks as well.

# Seven binary stabilizer codes of distance eight and a puncture code of dimension 76

MrBentheBuilder, Independent Researcher | Research preprint, 30 December 2026

[Read the paper](SevenCodes.pdf) | [Zenodo v1.0.0](https://doi.org/10.5281/zenodo.25809084) | [GitHub](https://github.com/MrBentheBuilder/seven-qubit-codes)

The paper, typesetting source, documentation and original data are licensed under [CC BY 4.0](LICENSE-DATA.md). Python and Rust code is licensed under [MIT](LICENSE-CODE.txt).

Read SevenCodes.pdf first. SevenCodes.tex is the editable manuscript. The proofs concern the printed parameters, two fixed restrictions, the puncture code for the stated family and the two inequivalence comparisons. No broad priority, decoder or hardware claim is made.

## Run the checks

Extract all files under one directory. From that directory run

    python -B replay.py

Use CPython 3.10 or later, assertions enabled, and stable 64-bit rustc with edition 2021 support. A linker must be available. Scripts use only standard libraries. The default uses three distance workers. Use --workers 1 for low memory or --workers 9 on a larger machine. Allow several GB of RAM and write access for temporary executables. No script needs a network connection. The replay checks all file hashes, recompiles the Rust programs and compares fresh results to the recorded logs. It fails on any difference except order of the parallel distance output. The final message should read FULL PASS.

    python -B replay.py --quick

Quick mode skips the distance sweeps. The pair invariant uses the distance lower bound, so quick mode alone cannot certify all results. To typeset the paper separately, use Tectonic on SevenCodes.tex with standard LaTeX packages installed. The PDF was rendered with Tectonic 0.17.0.

## Map of the evidence

* seven/ contains the seven binary matrices and one weight-eight logical operator per code. Each ASCII row is X|Z in qubit order. A .logical file lists Pauli letters and zero-based indices. The hashes in matrices.json came from the reconstructed files checked against the original hex appendix.
* verify.py checks ranks, commutation, logical witnesses, the 35 equal-syndrome splits per witness and the rank of the combined commutation constraints. distance.rs establishes the lower bound for each of the nine short matrices. logs/nine.log records both totals. A bucket index is only a filter. All positive candidates undergo exact syndrome comparison.
* parent/ constructs one admissible 255-qubit parent and its two projections from scratch. Its matrix files are distinct from seven/ at identical lengths. The weight-eight word comes from Table 2 of Galindo et al. The parent uses a proof by consecutive checks instead of exhaustive enumeration. parent/README.md gives details.
* proof/residues.py checks the small modular sets in Sections 3 to 5. proof/mask_audit.py independently derives the two projected ranks, pairings and witness checks. proof/classify.py uses the primal trace bases. proof/rust/masks.rs starts on the dual side and counts kernel elements. replay.py compares every rank stratum for the stated split. The Rust --all-splits calculation covers both permutation orbits. An independent script proof/splits.py checks one explicit coupling per hyperplane for all 255 choices. The universal statement uses the proof in Sections 3 to 5. See proof/rust/README.md.
* proof/pairs.rs derives the shortened binary checks from the field and uses multiplicities. proof/ordered.rs uses the projected X blocks and canonical ordered partitions. Both count centralizer operators, including stabilizers. The results in logs/pairs.log and logs/ordered.log agree.
* comparison/table.csv gives a dated external comparison. See comparison/README.md for an optional independent check against the archived source. The external snapshot is not needed for any mathematical proof of a code or the classification.

## Limits

The seven matrices are existence certificates. The original search engine, original archive, image and third-party papers are not part of this reconstruction. The supplied programs verify the matrices without trusting a search method. Theorem 2 classifies commutation-preserving masks, including rank-losing masks. It does not classify codes obtainable by changing the projected row space. At 155 and 163 the inequivalence argument is uniform in the admissible coupling for the fixed split and fixed respective masks. It does not compare the seven with every possible mask or every other code. The paper is a preprint. Internal computational checks and AI-assisted reviews do not establish external peer review.

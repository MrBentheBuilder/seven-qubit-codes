# Dated comparison source

The comparison is with Grassl's table as recorded in the 4 November 2026 CSV from Marin Girard. Each of the seven (n,k) cells has distance lower bound seven there. The largest k listed at d at least eight is smaller by one. This statement about the snapshot remains separate from the question of which codes had already appeared elsewhere.

* [Grassl tables](https://www.codetables.de/)
* [Girard snapshot and tracking history](https://github.com/MarinAndreGirard/qubit-stabilizer-codes-2026/blob/main/comparison/codetables-2026-11-04.csv)
* [Demin, 10 December 2026](https://zenodo.org/records/25069087)
* [Galindo, Hernando and Sastriques-Guardiola](https://arxiv.org/abs/2612.11065)

To check the comparison, download the named CSV from Girard separately without changing line endings. From the bundle root run the following with its actual path.

    python -B comparison/table.py PATH_TO_ORIGINAL_CSV

The program checks all 33,152 keys and the exact SHA-256 digest before rebuilding the seven rows. Compare stdout against table.csv. It never uses predicted parameters. A later snapshot can have different values. This optional check is outside replay.py and requires no credentials or internet access once the source CSV is available.

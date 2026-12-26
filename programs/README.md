# Circles in a World Without Edges: programs, stored output, proof

In this folder "the paper" means the complete proof, `../proof/tori-proof.pdf`. Numbers of lemmas and propositions are those of that text.

For the paper "Circles in a World Without Edges: Optimal Packings on Square and Triangular Tori" by Hanyu Yang.

**Theorem.** The largest N equal circles that fit on a flat torus are found, with all optimal arrangements, for N = 9 to 18 on the square torus and for N = 8, 10, 11, 14, 15, 17, 18, 20 on the triangular one.

| command | what it does | needs | time |
|---|---|---|---|
| `./verify.sh` | reads the stored output of the first search program with an exact checker, for all eighteen cases: packings, tiles, completeness, every box system | bash, python3 | about 5 minutes |
| `./verify_second.sh` | the same for the second search program, with its own checker | python3, scipy | about 10 minutes |
| `python3 closed_forms.py` | shows in exact arithmetic that the formulas and polynomials in the tables of the paper belong to the stored packings | python3 | a second |
| `python3 symmetries.py` | the symmetries of the packings and which ones equal their mirror images, exact | python3 | half a minute |
| `python3 single_walk.py WORK sq17 tri20 ...` | walks through all tile patterns of a case in one process and compares the open patterns with the stored output | g++, python3 | seconds to an hour per case |

Both `verify` scripts take single cases as arguments, for example `./verify.sh sq9 tri8`. They end with `ALL ... RUNS OK`. They do **not** repeat the searches: the statement "this state admits nothing" is taken from the search program.

## Repeat the searches

The searches and `verify.sh` need Linux (`sha256sum`, `/proc`).

First program (C++, g++ with 128-bit integers): `FOLDER/engine/run.sh OUT "N f tiles slices"`. Second program (Rust): `square_5_16/second/run.sh CERTDIR OUT N`, `triangular_2_15/second/run.sh CERTDIR OUT N`, `larger/second.sh sq|tri N OUT 64`.

| case | folder | N f tiles slices | first, core-hours | second, core-hours |
|---|---|---|---|---|
| sq9 to sq16 | `square_5_16` | `9 0.343723 14 1` (and once more with other tiles, `9 0.343723 15 1`), `10 0.316227 16 1`, `11 0.305448 18 4`, `12 0.300462 18 1`, `13 0.278148 22 4`, `14 0.276178 22 4`, `15 0.274873 22 2`, `16 0.258819 24 4` | 0.4 | 0.6 |
| tri8 to tri15 | `triangular_2_15` | `8 0.333333 13 1`, `10 0.291797 16 1`, `11 0.288675 17 1`, `14 0.2520198 24 16`, `15 0.249999 24 4` | 0.7 | 0.4 |
| sq17 | `larger/sq` | `17 0.245116 30 128` | 7.0 | 14.3 |
| sq18 | `larger/sq` | `18 0.243049 28 64` | 0.8 | 6.9 |
| tri17 | `larger/tri`; with `BOXW=4096`, but the six slices 1, 34, 40, 47, 88 and 116, in which boxes are left, with `BOXW=16384` | `17 0.229699 27 128` | 0.9 | 4.8 |
| tri18 | `larger/tri` | `18 0.229415 27 64` | 0.1 | 1.5 |
| tri20 | `larger/tri` | `20 0.218217 30 64` | 0.7 | 10.8 |

## Contents

- `PROOF.md`: the long version of the proof. Comments such as [P12] in the programs refer to its lemmas.
- `*/engine`: first program (`torus.cpp` with `kernel.inc`, `lp.inc`, `solver.inc`) and the program that proposes the tiles. `SHA256SUMS` ties the stored output to this source, so old comments were left as they are. Comments that name `csq.cpp`, `extract.sh`, `csq_optimality` or `torus_packing_circles` refer to earlier folders and to an earlier program for circles in a square, from which the cutting kernel was taken; it is not needed here. That earlier program was written after its writer, a language model, had read the paper and the program of J. Hernandez, *The densest packing of 34 equal circles in a square* (Zenodo, 2026, doi:10.5281/zenodo.25549771, program under the MIT licence), and it follows them closely: small tiles, the rule for cutting and its proof, the limit on repeated cuts, the layout of the output.
- `*/exact`: `check.py` (exact checker), `images.py` (is every image of a packing in the output?), `cert/` (exact coordinates, contacts and multipliers), `make_cert.py` (their finder, not trusted).
- `*/second`: second program, described in `README.md` there, with its tiles, checker, stored output and tests.
- `*/results`: stored output of the first program, and the outputs of the tests with planted errors.
- `above_optimum.txt`: with a threshold slightly above the optimum the first program leaves nothing, in all eighteen cases. `single_walk.txt`: output of `single_walk.py`.
- `square_5_16/tests/random_search.py`: the ordinary optimisation program with random starts (numpy, scipy, mpmath): `python3 random_search.py ../exact/cert N seconds seed`.

The known cases sq5, sq6, sq8, tri2 to tri7, tri9 and tri12 are included as tests: `./verify.sh sq5 sq6 sq8 tri2 tri3 tri4 tri5 tri6 tri7 tri9 tri12`.

**How this was made.** The arguments, programs and texts were produced by large language models (Claude, by Anthropic), directed by the author. No person has checked the proof.

Licence: MIT. Parts of the first program come from a program by J. Hernandez, also under the MIT licence; see `LICENSE-Hernandez.txt`.

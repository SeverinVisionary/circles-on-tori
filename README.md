# Circles in a World Without Edges: complete proof and programs

Supplement to the paper "Circles in a World Without Edges: Optimal Packings on Square and Triangular Tori" by Hanyu Yang.

**Result.** The optimal packings of N equal circles on a flat torus, for N = 9 to 18 on the square torus and for N = 8, 10, 11, 14, 15, 17, 18 and 20 on the triangular one.

The paper explains the result and the idea of the proof. This repository has the rest.

## Files

- `proof/tori-proof.pdf`: the complete proof. The LaTeX source is next to it.
- `programs/`: the programs, the data and their description, `programs/README.md`.
- `SHA256SUMS`: checksums of all files. `./check_files.sh` compares them.

## Check the computer part

Run `cd programs && ./verify.sh`. Time: about five minutes; the searches themselves take about 11 CPU hours. What each step needs is in `programs/README.md`.

## How this was made

The arguments, the programs and the text were produced by large language models (Claude, by Anthropic), directed by the author, and reviewed by such models. No person has checked the proof. It has not been peer reviewed.

## Licence

Everything in `programs/`: MIT. Everything else: CC BY 4.0. See `LICENSE`.

The programs contain parts taken over from the program of Hernandez for circles in a square, which is also under the MIT licence. The notice is in `programs/LICENSE-Hernandez.txt`.

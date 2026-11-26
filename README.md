# gw_bmhv_relations

Code and derivation notes for a study of the relation between Ginsparg–Wilson (GW) lattice chiral fermions and the Breitenlohner–Maison–'t Hooft–Veltman (BMHV) treatment of γ5 in dimensional regularization, in both directions:

- **GW → BMHV:** the GW relation in BMHV, the mode (Pauli–Villars) picture, the CKS identification, the R-locality classification, and a subtracted mode rule for the finite BMHV counterterms through three loops.
- **BMHV → GW:** a continued-codimension defect regulator ("theory B") at one and two loops.
- Supporting multi-loop BMHV computations (scheme conversion, Slavnov–Taylor counterterms, γ5-odd sectors) and a reading-point (Kreimer) three-loop check.

Papers: in preparation (links will be added here).

See [CLAIMS.md](CLAIMS.md) for the map from each result of the paper to its section, credit, status, code and independent check.

## Layout

- `derivation/track*/` — derivation notes (LaTeX) for each work track, each with its independent referee report (`referee_report*.md`).
- `calc/track*/` — the computation behind each note (the "worker" code).
- `calc/ref*/` — independent recomputations written separately by a referee, without importing the worker code. Results quoted as "established" in the papers were obtained by both.

Each code directory has the scripts, their printed outputs (`*.out`) and usually a `run_all.sh`. Scratch directories (`fw/`) are not included.

## Requirements

Python 3 with sympy, mpmath, numpy, scipy (run with `python3 -I`); FORM 4.3.1 with the Forcer package; Wolfram Mathematica / wolframscript for some tracks. Several scripts assume a small FORM header (`calc/trackM4/form_hdr.txt`) and single-threaded runs.

Some scripts contain absolute paths of the original machine; adjust them before running.

## License

MIT, see `LICENSE`.

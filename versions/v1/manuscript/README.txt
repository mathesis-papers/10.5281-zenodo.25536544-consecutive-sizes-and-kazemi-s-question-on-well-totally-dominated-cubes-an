Consecutive sizes and Kazemi's question on well-totally-dominated cubes
An extension of results of Finbow, Hartnell and Nowakowski and of Verstraten
Haobo Ma and Wenlin Zhang, 20 December 2026
CC BY 4.0  https://creativecommons.org/licenses/by/4.0/

Run tectonic note.tex with Tectonic 0.17.0 to build note.pdf.
The bibliography is included in note.tex.

Run python3 check.py with Python 3.8 or later. Only the standard library
is needed. The program enumerates all subsets for total domination in
dimensions 1 through 4 and tests the rank constructions through dimension
12. It checks the face constructions in selected cubes and the degree gap
bound on every labelled simple graph with at most six vertices. For
Theorem 6 it checks the packing and remainder bounds in dimensions 40
through 500 and computes neighborhood unions in dimensions 40, 64 and 100.

The Lean theorem hypercube_wellTotallyDominated_iff linked on page 5
covers the classification for positive dimensions. The parity bijection,
rank formula and interval bounds have written proofs in the note.

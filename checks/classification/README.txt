The singular set of an area minimizing hypersurface in nine dimensions
Aria Halavati, Zachary Lihn and Luca Spolaor

Arithmetic verification for Theorem 11.1

Extract the archive into an empty directory and change to that directory.
With Python 3.10 or later, NumPy installed and assertions enabled, run

    python3 -B verify_all.py

All paths are relative to the extracted folder. No network is needed for
the checks. Use shasum -a 256 -c SHA256SUMS to verify the individual files.

Section 11.7 describes the verification. The first 24 checks concern the
density, spectral and moment estimates and the area comparisons. The
last three check the integer factors and parameter covers for the three
sign counts in Appendix J. The files rank4.npz, rank3.npz and rank2.npz
contain these factors. The rational tables are in the three JSON files.
The mathematical derivations of the inequalities and their interpretation
as constraints on the moments of a link are given in the article.

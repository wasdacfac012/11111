# Astra V12 research archive

Independent research on Codeforces 2291A. No changes to original solver or default branch, and no contest submission. Read the root Chinese report and phase12/REPRODUCE.md first.

Source code, rigorous models and proofs, per-case formal and historical CSVs, raw formal outputs, seeds and manifests, and independent experimental records are included. Large generated inputs, compiled binaries, and the original ZIP are preserved in the complete Library archive; use the generation/replay scripts or that archive for exact inputs. This branch does not assert an official score or a new promoted submission. Frozen A/B both failed to demonstrate robust actual score improvements.

Main executable components: phase12/AstraChainExact_single.cpp (narrow-chain exact or anytime, not a general N=500 exact polynomial solver) and phase12/AstraParetoAnytime_single.cpp (n<=22).

V13 research is conducted independently from these frozen records.

Complete archive: Astra_V12_完整研究交付.zip (82,717,566 bytes; SHA256 a2183529f92dc2469c79cf6425d6a06276ea8e1cf6af5b4f0b3353a21d82a332), saved separately in the user Library. This Git branch contains the research text/source/reduced data subset, not the large generated inputs and binaries.

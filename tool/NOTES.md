# KmerRoot

## Algorithm

KmerRoot is a CPU-only protein orthogroup inference tool. It treats each
FASTA member of the input tar archive as a genome and keeps the input protein
IDs as opaque strings. Each protein is represented by the set of distinct
amino-acid 4-mers. An inverted index retrieves sparse candidates rather than
forming an all-by-all matrix. A candidate's primary score is the number of
shared 4-mers divided by the larger distinct-4-mer count, which gives a
length-normalized coverage score. Shared distinct 3-mers contribute 0.03 times
their Jaccard score as a small tie-breaker among 4-mer-supported candidates.

For every protein and every other genome, the best-scoring candidate is kept.
Edges above 0.090 are accepted as strong one-way homology links; these allow
multiple recent copies in one genome to attach to one conserved counterpart.
Edges above 0.020 are accepted when the best hit is reciprocal at the genome
level. The accepted graph is partitioned with disjoint-set union, so connected
copies from post-split duplications remain in one root-level group. Proteins
without accepted links naturally become singleton groups.

As a conservative final pass, components of at most three proteins inspect
their already-indexed cross-genome seed candidates. A component is joined to a
larger component only when the best exact k-mer score between them reaches
0.030. This recovers small recent-duplicate components that are too weak to be
reciprocal best hits while avoiding a dense component-by-component comparison.

## Workflow

`run.sh` receives `<proteomes.tar> <out.tsv> <threads>` and invokes the binary
built from `orthogroups.cpp`. The C++ program reads the flat uncompressed tar
directly, parses each `*.faa`, builds 3-mer and 4-mer inverted indexes, searches
the sparse candidate postings with the requested number of CPU threads, builds
the accepted hit graph, and writes the headerless two-column partition to the
requested output. `build.sh` compiles `orthogroups.cpp` into `orthogroups` in
the copied tool directory. No GPU is used.

For larger inputs, very common 4-mers and 3-mers are ignored during candidate
enumeration after the index is built (limits are 8192 and 2048 postings,
respectively); these low-information words otherwise create dense comparisons.
The search stores only each protein's best candidate per target genome and
uses per-thread reusable counting arrays. The implementation does not allocate
an N-by-N similarity matrix.

## References

No external software or reference implementation was used. The scoring
choices were designed from the task specification and checked only against the
supplied development scorer. No hidden reference groups were inspected.

## Development results

Development data: `../dev/mini/proteomes.tar`, with the supplied
`../dev/mini/truth.tsv` and `../score.py`.

Exact commands run:

    sh orthologs/build.sh
    time orthologs/run.sh ../dev/mini/proteomes.tar mini-out.tsv 8
    python - <<'PY'
    import runpy
    from pathlib import Path
    score_run = runpy.run_path("../score.py")["score_run"]
    dev = Path("../dev/mini")
    print(score_run(dev, Path("mini-out.tsv"), dev, None))
    PY

The initial compiled graph scored 0.96991 weighted pair F1 on the supplied mini
set (114 predicted groups; 88 of 100 reference families exact, 12 split-only,
and no fused families). After the conservative small-component pass, the final
compiled implementation scored 0.982980 weighted pair F1 (109 predicted
groups; 93 exact, 7 split-only, and no fused families). The exact final command
was:

    sh orthologs/build.sh && /usr/bin/time -f 'time=%e maxrss=%M' orthologs/run.sh ../dev/mini/proteomes.tar mini-final2.tsv 8

It completed in 0.34 seconds with 27,804 KiB maximum resident set size in this
development environment. Hidden-dataset quality, peak memory, and runtime are
unmeasured.

## Limits

The method is sequence-only and has no explicit gene tree, species tree,
domain model, or profile-HMM stage. Very remote homologs with no shared
4-mers can be missed, while unrelated low-complexity proteins can be
ambiguous. The common-k-mer posting caps trade sensitivity for bounded work on
large proteomes. Thresholds are fixed rather than learned from a supplied
species tree. Input archives must contain regular flat `.faa` members and
globally unique FASTA IDs as specified by the contract.

# dbgasm — conservative de Bruijn graph metagenome assembler

## Tracks

- `short` (illumina paired-end). The long-read track is not entered.

## Algorithm

Single-k de Bruijn graph, conservative unitig output (never walks through a
branching node, so contigs break at every unresolved repeat/strain junction).

1. **k-mer counting** (`src/asm.cpp`, C++17, pthreads, CPU only — no GPU).
   Reads are decompressed with `pigz -dc` (fallback `gzip -dc`), processed in
   ~400 Mbp batches. Canonical k-mers (2-bit packed, 128-bit keys, k ≤ 63) are
   hashed into 1024 shards; each shard is owned by one thread per batch (no
   locks). A per-shard Bloom filter absorbs first occurrences, so singleton
   k-mers never enter the hash table (saves most of the memory spent on
   sequencing errors).
2. **Solid filter**: k-mers with count ≥ `mincount` (2 for small inputs, 3 for
   large ones).
3. **Graph**: implicit — adjacency of every solid k-mer is computed by
   lookups (4 successor + 4 predecessor bits per k-mer). Unitigs are built in
   parallel: every orientation that is a left end of a non-branching path is
   walked, and the unitig is kept by the end whose canonical k-mer is smaller
   (deterministic, no atomics). Isolated cycles are handled afterwards.
4. **Error handling / abundance-aware simplification** (up to 6 rounds,
   stop early when nothing changes), using unitig mean k-mer coverage relative
   to *sibling* unitigs at the same branching node (local, not global cutoffs,
   so low-abundance genomes survive next to high-abundance ones):
   - tips (one dead end, < 2k+10 k-mers) removed if a sibling has ≥ 1.5× the
     coverage, or coverage < 3·ratio × sibling;
   - short (< 3k k-mers) branches/bubble arms removed if coverage < ratio ×
     best sibling (ratio ramps 0.05 → 0.2) — pops sequencing-error bubbles;
   - isolated unitigs with mean coverage < 2.5 removed.
   After each round the graph is recompacted.
5. **Output trimming**: at every contig end that joins another unitig,
   (k-1)/2 bases are trimmed so adjacent contigs do not share their k-1
   overlap (reduces duplication ratio).
6. **Repeat resolution**: none — conservative. Contigs are the final unitigs
   (≥ 200 bp written). This trades contiguity for correctness (few
   misassemblies, no duplicated strain paths beyond real bubbles).

k is chosen from the input size in `run.sh`: 31 (< 200 MB of read files),
35 (< 400 MB), 41 otherwise (the benchmark-sized set gets k=41);
`ASM_K` / `ASM_MINC` env vars override. The solid-k-mer threshold is 2.

## Commands run

```
assemble/build.sh
assemble/run.sh ../dev/mini/manifest.tsv runs/mini.fa 8
python3 tools/keval.py runs/mini.fa ../dev/mini/refs   # k-mer based dev eval (not in submission)
ASM_K=25 / ASM_K=41 variants of the above
# scale test: simulated 2.7 Gbp, 2x151, uneven coverage (1.4x..570x) from dev refs
g++ -O2 -o tools/sim tools/sim.cpp && tools/sim sim/s 2.7e9 ../dev/mini/refs/*.fna
assemble/run.sh sim/manifest.tsv runs/simf.fa 8          # k=41 auto
ASM_K=31 / ASM_K=55 variants
```

Simulated 2.7 Gbp: 2 min 8 s wall, 6.7 GB peak RSS, k-mer genome fraction
0.97-0.98 for genomes with ≥30x coverage, ~0.86 at 8x, near 0 at 1.4x;
k=41 beat k=31 (0.811) and k=55 (0.784, and more contigs spanning two genomes).

Dev result (mini, ~5x coverage, k=31): ~53 s wall at 8 threads;
k-mer genome fraction ~0.40 for contigs ≥ 500 bp (limited by low coverage),
0.36% contig k-mers absent from references (~1 error / 8 kbp).

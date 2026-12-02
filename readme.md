## Insertion Sequences Target Prober:

A blast-based pipeline to determine insertion sequence targets and reconstruct their insertion sites.

This is a python program to blast insertion sequence flanking regions to identify their targets. It takes a fasta file containing insertion sequences of interest and a local blast database to search. It finds every copy of each insertion sequence in the database, then blasts the DNA either side of each copy to find its target: the "empty site", which is the same locus in a genome that does not carry the insertion sequence. Each insertion site is then reconstructed and checked against its empty site. If no local database is available, an NCBI database can be searched on the NCBI BLAST server instead.

For each insertion sequence it reports:

-   The targets (empty sites) found, as fasta files
-   The target site duplication (TSD) at every copy, and whether the insertion is confirmed by an empty site
-   The sequence of every insertion site, centred on the insertion point and in the orientation of the insertion sequence
-   The independent insertion events, after copies of the same insertion shared by related genomes are grouped together

## Dependencies

Insertion Sequences Target Prober is tested to work under Python 3.12.

The required dependencies are: blast, biopython (1.83 or later), pandas, cd-hit

All of them are available on conda and can be installed together:

``` bash
conda create -n identify_targets -c conda-forge -c bioconda python=3.12 biopython pandas blast cd-hit
conda activate identify_targets
```

A suitable locally stored blast database is also required to search against. Both the non-redundant nucleotide database and locally built databases using makeblastdb have been successfully used. Locally built databases must be made with `-parse_seqids` so that the flanking regions can be extracted from them:

``` bash
makeblastdb -in genomes.fasta -dbtype nucl -parse_seqids -out /path/to/blastdb
```

If no local database is available, the NCBI BLAST server can be used instead (see [Searching the NCBI BLAST server](#searching-the-ncbi-blast-server)). This is much slower and is only suitable for small searches.

## Usage

Below is an example of how to use the Insertion Sequence Targets program.

``` bash
python identify_targets.py \
    --query examples/ISEC11.fasta \
    --database /path/to/blastdb \
    --output examples/ISEC11 \
    --threads 1
```

The same search on the NCBI BLAST server, restricted to *E. coli* sequences:

``` bash
python identify_targets.py \
    --query examples/ISEC11.fasta \
    --database core_nt \
    --remote \
    --email your.name@example.org \
    --entrez_query "Escherichia coli[organism]" \
    --max_target_seqs 100 \
    --output examples/ISEC11_remote
```

## Insertion sequence target identification

To identify insertion sequence targets, run the script using `python identify_targets.py` with the following required options:

-   `-q` `--query` str, The path to a fasta file containing insertion sequences. Each sequence in the file is searched separately
-   `-db` `--database` str, The path to the blast database. With `--remote`, the name of the NCBI database (e.g. core_nt) to search if there is no local database at this path

### Optional options:

-   `-o` `--output` str, Output name or directory. Default: a results folder next to the script (see [Outputs](#outputs))
-   `-t` `--threads` int, Number of threads for blast and cd-hit to use. Default: 1
-   `-f` `--flank_length` int, Length of each flanking region. Must be at least 50; 100 or more is recommended. Default: 200
-   `-m` `--minimal` bool, Removes any unnecessary steps for target identification. Skips the human-readable blast csv and the target alignments text file. Disabled by default
-   `-mts` `--max_target_seqs` int, Maximum number of database sequences the insertion sequence blast returns. Default: 50000 (capped at 5000 on the NCBI server)
-   `-n` `--normalise_orientation` bool, Reverse complements any insertion sequence whose longest open reading frame (normally the transposase) is on the minus strand before searching, so that sites are reported relative to the transposase. Disabled by default
-   `--repeat_db` str, Fasta of known insertion sequences (e.g. from ISfinder) used to flag sites that sit inside another mobile element. Default: the query fasta
-   `--skip_scans` bool, Skips the repeat and low-complexity checks of each site. Useful for quick tests. Disabled by default

#### Blast search parameters and filtering options:

The reward, penalty and gap values apply to the flanking region blast. The insertion sequence blast uses the blastn defaults.

-   `-r` `--reward` int, Reward value. Default: 2
-   `-p` `--penalty` int, Penalty value. Default: -3
-   `-go` `--gapopen` int, Gap open cost. Default: 0
-   `-ge` `--gapextend` int, Gap extension cost. Default: 4
-   `-a` `--alignments` int, Max number of alignments per target sequence (max hsps) in the flanking region blast. Not recommended to change. Default: 1
-   `-e` `--evalue` float, Threshold evalue for filtering insertion sequence blast searches. Default: 1e-10
-   `-i` `--identity` float, Threshold identity for filtering insertion sequence blast searches, measured as identical bases over the full length of the insertion sequence. Default: 0.95
-   `-bi` `--bitscore_insertion_sequence` float, Threshold bitscore multiplier for filtering insertion sequence blast searches. Lower is more lenient. Default: 1.5
-   `-bt` `--bitscore_target` float, Threshold bitscore multiplier for filtering target sequence blasts. Lower is more lenient but would not recommend changing. Default: 1.1
-   `--other_insertion_sequence` str, Type any additional parameters for the insertion sequence blast in full, in quotes. Use `-e` and `-mts` instead of `-evalue` and `-max_target_seqs`
-   `--other_target` str, Type any additional parameters for the target blast in full, in quotes

#### NCBI BLAST server options:

-   `--remote` bool, Uses the NCBI BLAST server when `--database` is not a local blast database. A local database is always used in preference. Disabled by default
-   `--email` str, Your email address. Required with `--remote`, because NCBI asks for one when sequences are downloaded
-   `--api_key` str, NCBI API key. Optional; raises the download rate limit from 3 to 10 requests per second
-   `--entrez_query` str, Restricts the search to part of the NCBI database, e.g. `"Escherichia coli[organism]"`. Strongly recommended with `--remote`

## How it works

1.  **Finding the copies.** The insertion sequence is blasted against the database. Alignments are kept if they pass the evalue, identity (`-i`) and bitscore (`-bi` × the insertion sequence length) thresholds, so only near full-length copies are used. `--max_target_seqs` is set high by default because blast's own default of 500 silently drops copies in large databases. If an alignment stops a few bases short of an end of the insertion sequence, the copy's boundary is moved out by the missing bases so that no insertion sequence bases are left in the flanks. Copies missing more than 2 bases at either end are flagged `ends_incomplete`.

2.  **Extracting the flanks.** The `-f` bases either side of each copy are extracted from the database (or downloaded from NCBI with `--remote`). The flanks are then put into the orientation of the insertion sequence: for a copy on the minus strand, the reverse complement of the downstream flank becomes the left flank and vice versa. This means that sites from copies on either strand can be compared directly.

3.  **Finding the empty site.** The left and right flanks of each copy are joined together and blasted against the database. If the insertion sequence inserted at this locus, a genome without the insertion will carry the two flanks side by side, and that is the empty site. The top hit only counts as an empty site if its bitscore is more than `-bt` × the length of the joined flanks. A hit to one flank alone, such as the copy's own genome where the insertion sequence separates the flanks, cannot reach that score, so a passing hit must cover both flanks. Copies with a flank shorter than 50 nt (the copy sits near the end of a contig) are not searched, because a hit to the longer flank alone could pass the threshold.

4.  **Calling the target site duplication.** Most insertion sequences duplicate a few bases of their target when they insert, leaving the same short sequence at both ends of the copy. The TSD is the longest sequence (up to 15 bp) at the end of the left flank that is repeated at the start of the right flank. One mismatch is allowed in TSDs of 6 bp or more. Short TSDs can be found by chance: for example, a 2 bp TSD reads as 3 bp when the next bases happen to match. To avoid this, each copy is given the most common TSD length of the insertion sequence (the modal TSD) wherever its flanks support it. The modal TSD is taken from the empty-site junctions (step 5) when at least 5 clean ones are available, and from the flanks of complete copies otherwise. The empty sites are preferred because copies inside composite transposons have no TSD and no empty site, and can outnumber true insertions.

5.  **Validating the junction.** The joined flanks are aligned to the empty site. In a clean insertion, every flank base lines up with the empty site except the second copy of the TSD. So exactly the TSD length of bases is left unaligned at the junction (`junction_gap`), the empty site has no extra bases there (`subject_gap` = 0), and at least 50 nt of each flank aligns. A copy that meets all three is `validated`. Anything else suggests that the boundaries are wrong, or that the insertion came with a deletion or rearrangement of the target.

6.  **Checking for artefacts.** Each site is also checked for:
    -   An insertion point that resembles an end of the insertion sequence (`end_leak`). This happens when the boundary is wrong, or when the copy sits next to another copy.
    -   A site inside another insertion sequence (`in_repeat`). The site is blasted against `--repeat_db`, and 30 nt or more at 80% identity or more counts as a hit. By default only the query fasta is used, so insertions into other elements are only caught if those elements are in the query or in `--repeat_db`.
    -   Low-complexity sequence around the insertion point (`low_complexity`), from dustmasker. This is reported only and does not exclude a site.

    A site is **usable** if it is validated, is not inside a repeat, and has none of the excluding flags in [Flags](#flags).

7.  **Grouping copies into insertion events.** Related genomes often share the same insertion through inheritance rather than independent insertions, and counting each copy would overweight those sites. The sites of all copies of an insertion sequence (±100 nt) are clustered with cd-hit-est at 95% identity. Each cluster is one insertion event, represented by its best copy (usable, validated, at the modal TSD, then longest flanks). Finally, the usable events of every insertion sequence in the input are clustered together. This means that a site found by two related insertion sequences (e.g. two isoforms of the same element) is counted once.

### Site coordinates

Every site is reported in the orientation of the insertion sequence as it was searched (or relative to the transposase with `-n`), as the target looked before insertion, with the TSD kept once. Position +1 is the first base of the TSD (with no TSD, the first base right of the insertion point), -1 is the base before it, and there is no position 0. For a copy with a 5 bp TSD `ACGTA`:

```
copy          ...GGCTT ACGTA [insertion sequence] ACGTA CCATG...
target site   ...GGCTT ACGTA CCATG...
```

In the target site, GGCTT is positions -5 to -1, ACGTA is +1 to +5, and CCATG is +6 to +10.

`site_m50_p50` is positions -50 to +50 (100 nt) and `win_m100_p100` is -100 to +100 (200 nt). Positions beyond the end of a short flank are filled with N.

## Outputs

Where the files are written depends on `--output`:

-   No `--output`: a results folder in the same directory as the script
-   An existing directory, or a path that contains a directory (e.g. `examples/ISEC11`): that directory, created if needed
-   Any other name (e.g. `ISEC11`): results/ISEC11 next to the script

Each insertion sequence in the query fasta gets its own folder named after its fasta id. The summary tables cover the whole input, are named after the input fasta, and are written next to these folders. For a bare output name, everything is written into the one results/name folder instead. For example, the usage example above (input file ISEC11.fasta containing `>ISEc11`) gives:

```
examples/ISEC11/
├── ISEC11_all_events.tsv
├── ISEC11_cluster_events.tsv
├── ISEC11_qc_summary.tsv
└── ISEc11/
    ├── ISEc11_sites.tsv
    ├── ISEc11_events.tsv
    ├── ISEc11_all_targets.fasta
    ├── ISEc11_unique_targets.fasta
    └── ...
```

Tables are tab separated, with NA for missing values and yes/no for true/false.

### Per insertion sequence:

-   `sites.tsv` One row per copy of the insertion sequence: its location, TSD, empty site, junction checks, flags and site sequence. This is the main result; its columns are described below
-   `events.tsv` One row per independent insertion event: the number of copies, genomes and validated copies in it, whether it is usable, its TSD, and the site of its representative copy
-   `all_targets.fasta` A fasta of all identified targets (empty sites) including replicates. Named accession:start-end[i], where i is the record in concat_flanks.fasta that found it; targets on the minus strand have the larger coordinate first
-   `unique_targets.fasta` A fasta of unique identified targets - replicates are removed, including the same target found from copies on opposite strands
-   `blasted_flanks.out` The top alignment of each set of joined flanks to its target, marked "empty site" or "below bit score threshold". Good for finding potential insertions or deletions which occur during the transposition event. Not written with `-m`
-   `insertion_seq_blast.csv` Every alignment from the insertion sequence blast, tab separated with a header row. The columns are those of blast tabular output (qseqid qlen length qstart qend sseqid stitle sacc slen sstart send pident mismatch gapopen evalue bitscore), plus satisfactory (True if the alignment passed the filters). Not written with `-m`
-   `insertion_seq_blast.xml` The blast output of the insertion sequence search
-   `flanking_regions.fasta` Each copy with its flanks, as extracted from the database
-   `concat_flanks.fasta` The joined left and right flanks of each searched copy, in the orientation of the insertion sequence. junction= gives the length of the left flank
-   `blasted_flanks.xml` The blast output of the flanking region search (blasted_flanks_batch1.xml, blasted_flanks_batch2.xml, ... with `--remote`)
-   `filtered_target_coords.txt` The regions extracted from the local database

### Summary of the whole input:

-   `all_events.tsv` The events of every insertion sequence in the input, with the cluster_event_id each usable event was merged into
-   `cluster_events.tsv` One row per usable insertion event after merging the events found by more than one insertion sequence in the input
-   `qc_summary.tsv` One row per insertion sequence: the number of alignments, copies and copies searched, the percentage of copies that are complete, have an empty site, are validated and are usable, the modal TSD and the distribution of TSD lengths, the number of events, and a count of each flag. Check this first to see whether a run worked

### sites.tsv columns:

| Column | Description |
|---|---|
| `copy_id` | accession:start-end:strand of the copy (1-based, insertion sequence boundaries) |
| `element_id` | Insertion sequence (fasta id) |
| `acc` `elem_lo` `elem_hi` `is_strand` | Location and strand of the copy |
| `pident` `qstart` `qend` `qlen` | Blast alignment of the insertion sequence to the copy |
| `ends_complete` | yes if the alignment reaches within 2 bases of both ends of the insertion sequence |
| `len_L` `len_R` | Length of the left and right flanks (shorter than `-f` near a contig end) |
| `concat_index` | The copy's record in concat_flanks.fasta, and the [i] in all_targets.fasta (NA if not searched) |
| `tsd_len_own` | TSD length found in the copy's own flanks |
| `tsd_len` `tsd_seq` `tsd_mm` | TSD used for the site (anchored on the modal TSD), its sequence and number of mismatches |
| `tsd_mode` | Modal TSD length of the insertion sequence |
| `has_empty` `empty_acc` `empty_coords` `empty_bitscore` | Whether an empty site was found, where, and its bitscore |
| `junction_gap` `subject_gap` `aligned_L` `aligned_R` | Junction checks against the empty site (see [How it works](#how-it-works), step 5) |
| `junction_pid` `aln_pid` | Identity to the empty site within 50 nt of the junction, and over the whole alignment |
| `validated` | yes if junction_gap equals tsd_len, subject_gap is 0, and at least 50 nt of each flank aligns |
| `boundary_qc` | The copy's flags, comma separated, or pass |
| `in_repeat` `low_complexity` | Artefact checks (NA if not tested) |
| `usable` | yes if the site can be used as an insertion site |
| `site_m50_p50` `win_m100_p100` | Site sequence from -50 to +50 and from -100 to +100 |
| `event_id` `is_event_rep` | The insertion event the copy belongs to, and whether it represents the event |

### Flags:

| Flag | Meaning | Excludes the site |
|---|---|---|
| `ends_incomplete` | The alignment misses more than 2 bases at an end of the insertion sequence, so the boundaries are uncertain | yes |
| `flank_short` | A flank is shorter than 50 nt, so the copy was not searched for an empty site | yes |
| `tsd_offmode` | The TSD differs from the modal TSD by more than 1 bp | yes |
| `junction_gap_ne_k` | The number of unaligned bases at the junction is not the TSD length | yes |
| `subject_gap` | The empty site has extra bases at the junction, e.g. a deletion on insertion | yes |
| `short_alignment` | Less than 50 nt of a flank aligns to the empty site | yes |
| `end_leak` | The 10 bases around the insertion point resemble an end of the insertion sequence | yes |
| `tsd_absent` | No TSD, although the insertion sequence normally makes one | no |

## Searching the NCBI BLAST server

If there is no local blast database at `--database` and `--remote` is given, both blast searches are run on the NCBI BLAST server against the NCBI database named by `--database` (e.g. core_nt or nt). The flanking regions are downloaded from NCBI Nucleotide, which is why an email address is required.

-   A local database is always preferred: if one exists at `--database`, `--remote` is ignored
-   The NCBI server is shared and slow. In testing, one insertion sequence restricted to a single species (71 copies) took more than 20 hours. Use `--entrez_query` and a small `--max_target_seqs` to keep searches small, and build a local database for anything larger
-   `--max_target_seqs` is capped at 5000, and `--threads` has no effect on the server searches
-   The joined flanks are sent in batches of 50
-   Copies whose region cannot be downloaded at the expected length (e.g. a sequence updated since it was searched) are skipped

## Blast database

The tested non-redundant blast database (660 GB) was built using update_blastdb in the blast conda package:

``` bash
update_blastdb.pl --decompress nt --num_threads 10
```

NCBI also provides core_nt, a smaller version of nt that leaves out most eukaryotic genome sequences. It is downloaded the same way:

``` bash
update_blastdb.pl --decompress core_nt --num_threads 10
```

## Changes from identify_targets.py

-   Insertion sites are reconstructed and checked: TSD calling, junction validation against the empty site, artefact flags and grouping into insertion events. The original script wrote the target sequences only
-   Flanks are oriented to the insertion sequence, so sites from copies on either strand can be compared directly
-   Copies with a flank shorter than 50 nt are no longer searched, which removes false targets found from the copy's own genome
-   A target found from copies on opposite strands is written to unique_targets.fasta once
-   `--max_target_seqs` defaults to 50000; blast's default of 500 silently dropped copies in large databases
-   The insertion sequence blast is run once instead of twice. The csv is written from the same results and now has a header row and a satisfactory column
-   New options: `--remote`, `-mts`, `-n`, `--repeat_db` and `--skip_scans`. `-f` must now be at least 50
-   cd-hit is now required

## Blast counter

blast_counter.py is a helper tool to parse the output csv from the initial insertion sequences blast search and count the highest number of insertion sequence copy numbers per blast search. It reads the csv written by identify_targets.py as well as the original; the new header row is skipped with a warning ("Skipping first line").

The outputs can be used to gauge the consensus insertion sequence from an insertion sequence blast, directly by copy number count or by downstream multiple sequence alignment and consensus determination.

Blast counter was written by Claude Sonnet 4.5 via Perplexity then modified for the purposes of this project.

Blast counter outputs two files:

-   `output.csv` A csv file of the blasted sequence and the number of times it occurs in the blast database
-   `output.fasta` A fasta with all insertion sequences which match the filtering criteria

Options:

-   `-i` `--input` str, Path to blast csv file
-   `-db` `--database` str, The path to the blast database
-   `-o` `--output` str, Output name or directory
-   `-mip` `--min-pident` float, Minimum percent identity threshold. Default: 0.0
-   `-me` `--max-evalue` float, Maximum e-value threshold. Default: infinity
-   `-mipl` `--min-pct-length` float, Minimum percentage of query length that must be aligned. Default: 0.0

Example usage:

``` bash
python blast_counter.py -i ISEc11_insertion_seq_blast.csv -db /path/to/blastdb -o ISEc11_99pident --min-pident 99 --max-evalue 0.001 --min-pct-length 95
```

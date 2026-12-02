# Dependencies: python 3.12, Biopython (>= 1.83), pandas, blast (BLAST+), cd-hit
# All of them install together from conda:
#   conda create -n identify_target_sites -c conda-forge -c bioconda python=3.12 biopython pandas blast cd-hit

"""
Finds the target sites of an insertion sequence (IS) and reconstructs each insertion site.

  1. blast the IS against a database to find its copies                      (as identify_targets_stranded.py)
  2. extract the host DNA either side of each copy                           (as identify_targets_stranded.py)
  3. blast the joined flanks to find the empty site (the locus without the IS) (as identify_targets_stranded.py)
  4. call the target site duplication (TSD), validate the junction against the empty site,
     and flag artefacts                                                      (from the rna-guided pipeline, s03_sites.py)
  5. collapse copies of the same insertion into independent events          (from the rna-guided pipeline, s03_sites.py)

Every site is reported in the orientation of the query as it was searched (use -n to put the transposase on +),
anchored on the TSD: position +1 is the first TSD base and the TSD is kept once.
"""

from typing import Iterator
from collections import Counter
from pathlib import Path
import argparse
import subprocess
import tempfile
import shutil
import shlex
import time
import re

from Bio import Blast, SeqIO, Entrez
from Bio.Align import PairwiseAligner
import Bio.Seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

import pandas as pd


# Thresholds carried over from the rna-guided pipeline (s03_sites.py and rgt/sites.py)
MIN_FLANK: int = 50                 # shortest flank, and shortest empty-site alignment on each side, that counts as informative
TSD_MAX: int = 15                   # longest TSD looked for in a copy's own flanks
TSD_MM_FROM: int = 6                # TSDs of at least this length may carry 1 mismatch
ANCHOR_SLACK: int = 3               # a copy whose own TSD exceeds the modal TSD by more than this keeps its own
JUNCTION_WIN: int = 10              # bases beyond the TSD, either side of the junction, checked for gaps
MODE_MIN_JUNCTIONS: int = 5         # clean empty-site junctions needed before they (rather than the flanks) set the modal TSD
END_LEAK_MIN_MATCH: int = 8         # matches out of 10 for the insertion point to count as resembling an element end
CDHIT_IDENTITY: float = 0.95        # identity at which two +/-100 nt site windows count as the same insertion event
REMOTE_MAX_TARGET_SEQS: int = 5000  # largest -max_target_seqs the NCBI BLAST server accepts
REMOTE_BATCH_SIZE: int = 50         # joined flanks sent per request to the NCBI BLAST server

# A copy carrying any of these flags is not usable as an insertion site
BAD_FLAGS: set = {"ends_incomplete", "tsd_offmode", "junction_gap_ne_k", "subject_gap", "short_alignment",
                  "end_leak", "flank_short"}

CSV_COLUMNS: list = ["qseqid", "qlen", "length", "qstart", "qend", "sseqid", "stitle", "sacc", "slen", "sstart", "send",
                     "pident", "mismatch", "gapopen", "evalue", "bitscore", "satisfactory"]
SITE_COLUMNS: list = ["copy_id", "element_id", "acc", "elem_lo", "elem_hi", "is_strand", "pident", "qstart", "qend",
                      "qlen", "ends_complete", "len_L", "len_R", "concat_index", "tsd_len_own", "tsd_len", "tsd_seq",
                      "tsd_mm", "tsd_mode", "has_empty", "empty_acc", "empty_coords", "empty_bitscore", "junction_gap",
                      "subject_gap", "aligned_L", "aligned_R", "junction_pid", "aln_pid", "validated", "boundary_qc", "in_repeat",
                      "low_complexity", "usable", "site_m50_p50", "win_m100_p100", "event_id", "is_event_rep"]
EVENT_COLUMNS: list = ["event_id", "element_id", "n_copies", "n_genomes", "n_validated", "usable", "tsd_len",
                       "low_complexity", "rep_copy", "rep_site"]
CLUSTER_EVENT_COLUMNS: list = ["cluster_event_id", "n_events", "elements", "rep_event", "rep_site"]
QC_COLUMNS: list = ["element_id", "flipped", "is_alignments", "copies", "pct_ends_complete", "copies_searched",
                    "tsd_mode", "pct_at_mode", "tsd_len_dist", "pct_has_empty", "pct_validated", "pct_boundary_fail",
                    "pct_in_repeat", "pct_usable", "events", "events_usable", "flags"]


def parse_args() -> argparse.Namespace:
    """
    Parses arguments, sets defaults
    """

    parser = argparse.ArgumentParser(
                        prog='blastn IS element target sites',
                        description='This program blasts the flanking regions of an insertion sequence, using a high gapopen and gapextend penalty, then reconstructs and validates each insertion site',
                        epilog='Thanks for using! -Chris')
    parser.add_argument("-q", "--query", required = True, help="Path of the query sequence fasta file including extensions")
    parser.add_argument("-db", "--database", required = True, help = "Path of the database name excluding extensions. With --remote, the NCBI database name (e.g. core_nt) used when no local database exists at this path")
    parser.add_argument("-o", "--output", required = False, default = "", help = "Output name or directory. Default is a results folder next to this script")
    parser.add_argument("-f", "--flank_length", required = False, type = int, default = "200", help = "Length of how long each flanking region is. Minimum = 50, 100 or more recommended. Default = 200")
    parser.add_argument("-t", "--threads", required = False, default = "1", type = int, help = "Number of threads to use. Default = 1")
    parser.add_argument("-m", "--minimal", action = "store_true", help = "Removes any unnecessary steps for target identification (the human-readable blast csv and alignment text files). Disabled by default.")
    parser.add_argument("-r", "--reward", required = False, default = "2", type = int, help = "Reward value. Default = 2. Only change if you need to alter blastn parameters")
    parser.add_argument("-p", "--penalty", required = False, default = "-3", type = int, help = "Penalty value. Default = -3. Only change if you need to alter blastn parameters")
    parser.add_argument("-go", "--gapopen", required = False, default = "0", type = int, help = "Gap open penalty. Default = 0. Only change if you need to alter blastn parameters")
    parser.add_argument("-ge", "--gapextend", required = False, default = "4", type = int, help = "Gap extend penalty. Default =4 . Only change if you need to alter blastn parameters")
    parser.add_argument("-a", "--alignments", required = False, default = "1", type = int, help = "Maximum number of alignments per target sequence. Default = 1. Only change if you need to alter blastn parameters")
    parser.add_argument("-e", "--evalue", required = False, default = "1e-10", type = float, help = "Threshold evalue for filtering insertion sequence blast searches. Default = 1e-10")
    parser.add_argument("-i", "--identity", required = False, default = "0.95", type = float, help = "Threshold percent identity for filtering insertion sequence blast searches. Default = 0.95")
    parser.add_argument("-bi", "--bitscore_insertion_sequence", required = False, type = float, default = "1.5", help = "Threshold bitscore multiplier for filtering insertion sequence blast searches. Lower is more lenient. Default = 1.5")
    parser.add_argument("-bt", "--bitscore_target", required = False, default = "1.1", type = float, help = "Threshold bitscore multiplier for filtering target sequence blasts. Lower is more lenient but would not recommend changing. Default = 1.1")

    parser.add_argument("--other_insertion_sequence", default = "", required = False, type = str, help = "Type any additional parameters for the insertion sequence blast in full (not -evalue or -max_target_seqs, which are set by -e and -mts)")
    parser.add_argument("--other_target", default = "", required = False, type = str, help = "Type any additional parameters for the target blast in full")

    # New in this version
    parser.add_argument("-mts", "--max_target_seqs", required = False, default = "50000", type = int, help = "Maximum number of database sequences the insertion sequence blast returns. BLAST's own default of 500 silently drops copies in large databases. Capped at 5000 on the NCBI server. Default = 50000")
    parser.add_argument("-n", "--normalise_orientation", action = "store_true", help = "Reverse complement any query whose longest open reading frame (normally the transposase) is on the - strand before searching, so sites are reported relative to the transposase. Disabled by default.")
    parser.add_argument("--repeat_db", required = False, default = "", type = str, help = "Fasta of insertion sequences/repeats (e.g. ISfinder) used to flag sites that sit inside other mobile elements. Default = the query fasta")
    parser.add_argument("--skip_scans", action = "store_true", help = "Skip the repeat and low-complexity scans of each site (quick tests). Disabled by default.")
    parser.add_argument("--remote", action = "store_true", help = "Use the NCBI BLAST server when -db is not a local BLAST database. A local database is always preferred. Requires --email")
    parser.add_argument("--email", required = False, default = "", type = str, help = "Your email address. NCBI requires one for downloading flank sequences in --remote mode")
    parser.add_argument("--api_key", required = False, default = "", type = str, help = "NCBI API key. Optional; raises the download rate limit in --remote mode from 3 to 10 requests per second")
    parser.add_argument("--entrez_query", required = False, default = "", type = str, help = "Restrict --remote searches with an Entrez query, e.g. \"Escherichia coli[organism]\"")

    args = parser.parse_args()

    # Flanks shorter than MIN_FLANK are never searched, so the run would finish without finding a single site.
    if args.flank_length < MIN_FLANK:
        parser.error(f"-f/--flank_length must be at least {MIN_FLANK} nt, because shorter flanks are not searched (100 or more is recommended)")

    return args


def check_dependencies(args: object) -> None:
    """
    Checks that every external program this script calls is on the PATH before any work starts. \n
    Exits with the conda command that installs whatever is missing.
    """
    required: list[str] = ["blastn", "blastdbcmd", "cd-hit-est"]
    if not args.skip_scans:
        required += ["makeblastdb", "dustmasker"]

    missing: list[str] = [program for program in required if shutil.which(program) is None]
    if missing:
        raise SystemExit(f"Missing programs: {', '.join(missing)}\n"
                         "Install them with: conda install -c conda-forge -c bioconda blast cd-hit")


def resolve_database(args: object) -> object:
    """
    Decides where the blast searches run. A local BLAST database at args.database is always preferred. \n
    If there is none and --remote was given, the NCBI BLAST server is used, with args.database as the NCBI database name. \n
    Sets args.use_remote and returns the args object.
    """
    args.use_remote = False
    local_check = subprocess.run(["blastdbcmd", "-db", args.database, "-info"], capture_output = True, text = True)

    if local_check.returncode == 0:
        if args.remote:
            print(f"Local BLAST database found at {args.database}: using it instead of the NCBI server")
        return args

    if not args.remote:
        raise SystemExit(f"No local BLAST database found at {args.database}.\n"
                         "Build one with: makeblastdb -in genomes.fasta -dbtype nucl -parse_seqids -out <name>\n"
                         "or add --remote --email <your email> to search the NCBI database of that name instead.")
    if not args.email:
        raise SystemExit("--remote needs --email: NCBI requires a contact address for sequence downloads.")

    args.use_remote = True
    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key
    if args.max_target_seqs > REMOTE_MAX_TARGET_SEQS:
        print(f"Capping --max_target_seqs at {REMOTE_MAX_TARGET_SEQS} for the NCBI server")
        args.max_target_seqs = REMOTE_MAX_TARGET_SEQS
    print(f"No local database at {args.database}: using the NCBI BLAST server database '{args.database}'")

    return args


def blast_location_flags(args: object) -> list[str]:
    """
    Returns the blastn flags that point a search at the local database or at the NCBI server. \n
    blastn refuses -num_threads together with -remote, so threads are only passed for local searches.
    """
    if args.use_remote:
        flags: list[str] = ["-db", args.database, "-remote"]
        if args.entrez_query:
            flags += ["-entrez_query", args.entrez_query]
        return flags

    return ["-db", args.database, "-num_threads", str(args.threads)]


def process_args_output(args: object) -> object:
    """
    Processes the args.output object to direct the exported files to results/output_name \n
    If a directory is provided as args.output, output to that directory instead. \n
    Returns the args object with arguments other than args.output unchanged.
    """

    output_name: str = args.output
    path_string: str = str(args.query)
    path_object: object = Path(path_string)
    script_directory: str = str(Path(__file__).parent.resolve())

    # If no output was provided, get args.query and set the output name to what is provided by args.query.
    # If a directory was provided as the output, add args.query to the end of the output path for final filenames.
    if args.output == "":
        out_path: str = str(path_object.stem)
    elif Path(args.output).is_dir():
        output_name = str(output_name) + "/" + str(path_object.stem)
        out_path = str(path_object.stem)
    else:
        out_path = output_name

    # If the output path doesn't contain a directory, create a results folder in the same directory as the script and save all files in the results folder.
    if str(Path(output_name).parent) == ".":
        results_path: object = Path(script_directory + "/results")
        results_path.mkdir(parents = True, exist_ok = True)

        output_name = script_directory + f"/results/{out_path}"
    # Ensure the output directory exists and is avaiable to write in. Create if it does not already exist.
    Path(output_name).mkdir(parents = True, exist_ok = True)
    args.output = str(Path(output_name + f"/{str(path_object.stem)}"))

    return args


def get_summary_output(args: object) -> str:
    """
    Returns the file name prefix for the tables that describe the whole input (every element together). \n
    They are named after the input fasta and written in the output directory, next to the per-element folders made by process_args_output. \n
    The directory is created here, before any element is processed, so the layout is the same whether or not it already existed.
    """
    script_directory: Path = Path(__file__).parent.resolve()

    if args.output == "":
        output_directory: Path = script_directory / "results"
    elif Path(args.output).is_dir() or str(Path(args.output).parent) != ".":
        output_directory = Path(args.output)
    else:
        output_directory = script_directory / "results" / args.output
    output_directory.mkdir(parents = True, exist_ok = True)

    return str(output_directory / Path(args.query).stem)


def safe_name(name: str) -> str:
    """
    Replaces characters that are unsafe in file names with underscores. \n
    Used for every file and directory name, so outputs can always be found again from the sequence id.
    """
    return re.sub(r"[/\\?%*:|\"<>\x7F\x00-\x1F ]", "_", name)


def reverse_complement(sequence: str) -> str:
    """
    Returns the reverse complement of a DNA string.
    """
    return str(Seq(sequence).reverse_complement())


def expand_multifasta(args: object, temp_fastas_path: Path) -> Iterator[tuple[str, str, bool]]:
    """
    Takes an input fasta file and writes each sequence in it to its own fasta file in a temporary directory. \n
    If --normalise_orientation is set, a sequence whose longest open reading frame is on the - strand is reverse complemented first. \n
    Yields the path to each fasta file, the sequence id, and whether the sequence was flipped.
    """
    seen_names: set = set()

    for record in SeqIO.parse(args.query, "fasta"):
        fasta_name: str = safe_name(record.id)
        if fasta_name in seen_names:
            raise ValueError(f"Two query sequences are both named {fasta_name} once unsafe characters are replaced. Rename one of them.")
        seen_names.add(fasta_name)

        flipped: bool = False
        if args.normalise_orientation and get_longest_orf_strand(str(record.seq)) == "-":
            record = SeqRecord(record.seq.reverse_complement(), id = record.id, description = record.description)
            flipped = True

        output_path: Path = temp_fastas_path / f"{fasta_name}.fasta"
        SeqIO.write(record, output_path, "fasta")

        if not output_path.exists() or output_path.stat().st_size == 0:
            raise FileNotFoundError(f"Temp FASTA was not written correctly: {output_path}")

        yield str(output_path), str(record.id), flipped


def get_longest_orf_strand(sequence: str) -> str:
    """
    Finds the longest stretch without a stop codon in all six reading frames of a sequence. \n
    Returns "+" or "-" for the strand it is on. For most insertion sequences this is the transposase.
    """
    longest: int = 0
    strand_of_longest: str = "+"

    for strand, strand_seq in (("+", Seq(sequence)), ("-", Seq(sequence).reverse_complement())):
        for frame in range(3):
            frame_seq = strand_seq[frame:]
            frame_seq = frame_seq[:len(frame_seq) - len(frame_seq) % 3]
            for orf in str(frame_seq.translate()).split("*"):
                if len(orf) > longest:
                    longest = len(orf)
                    strand_of_longest = strand

    return strand_of_longest


def make_repeat_database(args: object, temp_dir: Path) -> str:
    """
    Builds a temporary BLAST database of known insertion sequences for the repeat scan (scan_repeats). \n
    Uses --repeat_db if given, otherwise the query fasta itself. Returns the database path.
    """
    source: str = args.repeat_db if args.repeat_db else args.query
    database_path: Path = temp_dir / "repeat_db"
    subprocess.run(["makeblastdb", "-in", source, "-dbtype", "nucl", "-out", str(database_path)],
                   capture_output = True, text = True, check = True)

    return str(database_path)


def blast_insertion_sequence(args: object) -> str:
    """
    Takes an input of a fasta file containing an insertion sequence and uses blastn to blast it against a database. \n
    Runs a single search with xml output for downstream processing by this program. \n
    The human-readable csv is written from the same results by process_and_write_hits. \n
    Returns the location of the blast xml output file.
    """

    # The original script ran blastn twice, once for the csv and once for the xml. Writing the csv from the parsed xml
    # halves the search time and guarantees both files describe exactly the same alignments.
    # -max_target_seqs is raised from BLAST's default of 500, which silently dropped copies in large databases.
    # -evalue only trims alignments that filter_alignments would discard anyway.
    blast_output_path: str = f"{args.output}_insertion_seq_blast.xml"

    blastn_cmd: list[str] = ["blastn", "-query", args.query, "-out", blast_output_path, "-outfmt", "5",
                             "-evalue", str(args.evalue), "-max_target_seqs", str(args.max_target_seqs)] \
                            + blast_location_flags(args) + shlex.split(args.other_insertion_sequence)

    if args.use_remote:
        print("Submitting the insertion sequence to the NCBI BLAST server (this can take several minutes)")
    subprocess.run(blastn_cmd, check = True)
    print("Insertion sequence blasted")

    return blast_output_path


def read_blastn(blastn_output: str) -> Blast.Record:
    """
    Reads the blastn output xml file and returns the output data as an Bio.Blast.Record object
    """
    with open(blastn_output, "rb") as result_stream:
        blastn_results = Blast.read(result_stream)
    print("Blast results read")

    return blastn_results


def process_and_write_hits(blastn_record: object, args: object) -> list[object]:
    """
    Takes a Bio.Blast.Record object, flattens it into a list of alignments and filters them with filter_alignments. \n
    Unless --minimal is set, writes every alignment to a tab separated csv (blast -outfmt 6 columns plus a satisfactory column). \n
    Returns the list of satisfactory alignments.
    """
    alignments: list[object] = [alignment for hit in blastn_record for alignment in hit]

    filtered_alignments: list[object] = filter_alignments(alignments, args)
    print(f"Filtering {len(alignments)} alignments: resulting in {len(filtered_alignments)} satisfactory insertion sequence alignments.")

    if not args.minimal:
        satisfactory_ids: set = {id(alignment) for alignment in filtered_alignments}
        rows: list[dict] = []
        for alignment in alignments:
            row: dict = alignment_to_row(alignment, args)
            row["satisfactory"] = id(alignment) in satisfactory_ids
            rows.append(row)
        pd.DataFrame(rows, columns = CSV_COLUMNS).to_csv(f"{args.output}_insertion_seq_blast.csv", sep = "\t", index = False)

    return filtered_alignments


def filter_alignments(alignments: object, args: object) -> list[object]:
    """
    Takes a list of Biopython alignment objects and filters reads according to their evalue, bit score, and percent identity to the query. \n
    Returns a list object of Biopython alignment objects.
    """
    satisfactory_alignments: list[object] = []
    for alignment in alignments:
        if (alignment.annotations["evalue"] <= args.evalue
            and alignment.annotations["bit score"] > args.bitscore_insertion_sequence * len(alignment.query.seq)
            and alignment.annotations["identity"] / len(alignment.query.seq) >= args.identity):
            satisfactory_alignments.append(alignment)

    return satisfactory_alignments


def alignment_to_row(alignment: object, args: object) -> dict:
    """
    Converts one Biopython blast alignment into the columns of blast tabular output (-outfmt 6) used by the original script. \n
    As in blast tabular output, sstart > send for alignments to the - strand.
    """
    target_start, target_end = int(alignment.coordinates[0][0]), int(alignment.coordinates[0][-1])
    query_start, query_end = sorted((int(alignment.coordinates[1][0]), int(alignment.coordinates[1][-1])))
    if target_start < target_end:
        subject_start, subject_end = target_start + 1, target_end
    else:
        subject_start, subject_end = target_start, target_end + 1

    # Count gap openings from the alignment blocks: a block where only one of the two sequences advances is a gap.
    gap_openings: int = 0
    gap_bases: int = 0
    for n in range(len(alignment.coordinates[0]) - 1):
        target_step: int = abs(int(alignment.coordinates[0][n + 1]) - int(alignment.coordinates[0][n]))
        query_step: int = abs(int(alignment.coordinates[1][n + 1]) - int(alignment.coordinates[1][n]))
        if target_step == 0 or query_step == 0:
            gap_openings += 1
            gap_bases += target_step + query_step

    length: int = alignment.length
    identity: int = alignment.annotations["identity"]
    # BLAST xml gives the query an internal id (Query_1); its name is the first word of the query definition line.
    query_name: str = alignment.query.description.split()[0] if alignment.query.description else alignment.query.id

    return {"qseqid": query_name, "qlen": len(alignment.query.seq), "length": length,
            "qstart": query_start + 1, "qend": query_end, "sseqid": alignment.target.id,
            "stitle": alignment.target.description, "sacc": get_target_accession(alignment, args),
            "slen": len(alignment.target.seq), "sstart": subject_start, "send": subject_end,
            "pident": round(100 * identity / length, 3), "mismatch": length - identity - gap_bases,
            "gapopen": gap_openings, "evalue": alignment.annotations["evalue"],
            "bitscore": alignment.annotations["bit score"]}


def get_target_accession(alignment: object, args: object) -> str:
    """
    Returns the accession of an alignment's target sequence, used to fetch its sequence later. \n
    Local databases use the accession blast reports, as in the original script. \n
    For the NCBI server the versioned accession is taken from the hit id where possible, so the download matches the version that was searched.
    """
    accession: str = str(alignment.target.name)

    if args.use_remote:
        for part in str(alignment.target.id).split("|"):
            if "." in part and part.split(".")[0] == accession:
                return part

    return accession


def get_insertion_copies(filtered_alignments: list, element_id: str, args: object) -> list[dict]:
    """
    Takes the satisfactory insertion sequence alignments and turns each into a copy record (a dictionary). \n
    The element boundaries are projected from the query coordinates: if an alignment stops short of either end of the query,
    the unaligned query bases are assumed to be present and the boundary is moved outwards, so no element bases are left in the flanks. \n
    Copies with more than 2 unaligned bases at either end keep their projected boundaries but are marked ends_complete = False. \n
    Returns a list of copy records, one per unique copy.
    """
    copies: list[dict] = []
    seen: set = set()

    for alignment in filtered_alignments:
        target_start, target_end = int(alignment.coordinates[0][0]), int(alignment.coordinates[0][-1])
        query_start, query_end = sorted((int(alignment.coordinates[1][0]), int(alignment.coordinates[1][-1])))
        query_length: int = len(alignment.query.seq)

        strand: str = "+" if target_end > target_start else "-"
        target_lower: int = min(target_start, target_end) + 1    # 1-based inclusive
        target_upper: int = max(target_start, target_end)
        missing_start: int = query_start                         # query bases before the alignment
        missing_end: int = query_length - query_end              # query bases after the alignment

        # On the - strand the start of the query sits at the upper genome coordinate.
        if strand == "+":
            element_lower, element_upper = target_lower - missing_start, target_upper + missing_end
        else:
            element_lower, element_upper = target_lower - missing_end, target_upper + missing_start

        accession: str = get_target_accession(alignment, args)
        uniq_id: tuple = (accession, element_lower, element_upper)
        if uniq_id in seen:
            continue
        seen.add(uniq_id)

        copy: dict = {column: None for column in SITE_COLUMNS}
        copy.update({
            "copy_id": f"{accession}:{element_lower}-{element_upper}:{strand}", "element_id": element_id,
            "acc": accession, "slen": len(alignment.target.seq), "elem_lo": element_lower, "elem_hi": element_upper,
            "is_strand": strand, "pident": round(100 * alignment.annotations["identity"] / alignment.length, 2),
            "qstart": query_start + 1, "qend": query_end, "qlen": query_length,
            "ends_complete": missing_start <= 2 and missing_end <= 2,
            "L": "", "R": "", "E": None, "has_empty": False, "flags": [],
        })
        copies.append(copy)

    print(f"{len(copies)} unique insertion sequence copies "
          f"({sum(not copy['ends_complete'] for copy in copies)} with more than 2 unaligned bases at an end)")

    return copies


def get_flanking_coords(copy: dict, flank_length: int) -> tuple[int, int]:
    """
    Takes a copy record and returns the 1-based inclusive coordinates of the region to extract: \n
    the upstream flank, the element and the downstream flank, clamped to the ends of the target sequence. \n
    Clamping here, rather than leaving it to blastdbcmd, means every extracted region has a known length and the flanks can be cut from it exactly.
    """
    region_lower: int = max(1, copy["elem_lo"] - flank_length)
    region_upper: int = min(copy["slen"], copy["elem_hi"] + flank_length)

    return region_lower, region_upper


def extract_filtered_flanks(copies: list, args: object) -> str:
    """
    Takes the list of copy records and extracts, for each copy, the region spanning both flanks and the element. \n
    Uses blastdbcmd for a local database, or Entrez for the NCBI server. \n
    Writes the regions to a fasta file (one record per copy, in the same order) and returns its location.
    """
    regions: list[tuple[int, int]] = [get_flanking_coords(copy, args.flank_length) for copy in copies]

    if args.use_remote:
        sequences: list[str] = fetch_regions_remote(copies, regions, args)
    else:
        sequences = fetch_regions_local(copies, regions, args)

    records: list[SeqRecord] = [SeqRecord(Seq(sequence), id = copy["copy_id"], description = f"region={lower}-{upper}")
                                for copy, (lower, upper), sequence in zip(copies, regions, sequences)]
    extracted_output_filepath: str = f"{args.output}_flanking_regions.fasta"
    SeqIO.write(records, extracted_output_filepath, "fasta")
    print("Alignment flanking regions extracted")

    return extracted_output_filepath


def fetch_regions_local(copies: list, regions: list, args: object) -> list[str]:
    """
    Extracts every region from the local BLAST database with a single blastdbcmd call. \n
    blastdbcmd returns one sequence per entry_batch line, in order, so sequences are paired with copies by position.
    """
    coords_path: Path = Path(f"{args.output}_filtered_target_coords.txt")
    with coords_path.open("w") as f_out:
        for copy, (lower, upper) in zip(copies, regions):
            f_out.write(f"{copy['acc']} {lower}-{upper}\n")

    result = subprocess.run(["blastdbcmd", "-db", args.database, "-entry_batch", str(coords_path), "-outfmt", "%s"],
                            capture_output = True, text = True, check = True)
    sequences: list[str] = [line.strip() for line in result.stdout.splitlines() if line.strip()]

    if len(sequences) != len(copies):
        raise RuntimeError(
            f"blastdbcmd returned {len(sequences)} sequences for {len(copies)} requested "
            f"regions — cannot pair flanks reliably. Check {coords_path} and that the database was built with -parse_seqids."
        )

    return sequences


def fetch_regions_remote(copies: list, regions: list, args: object) -> list[str]:
    """
    Downloads every region from NCBI nuccore with Entrez efetch, one request per copy. \n
    Requests are spaced to stay under NCBI's rate limit (3 per second, or 10 with an API key) and retried up to 3 times. \n
    A region that cannot be downloaded is returned as an empty string; combine_flanks then skips that copy.
    """
    pause: float = 0.11 if args.api_key else 0.34
    sequences: list[str] = []

    for n, (copy, (lower, upper)) in enumerate(zip(copies, regions), start = 1):
        sequence: str = ""
        for attempt in range(3):
            try:
                with Entrez.efetch(db = "nuccore", id = copy["acc"], rettype = "fasta", retmode = "text",
                                   seq_start = lower, seq_stop = upper) as handle:
                    sequence = str(SeqIO.read(handle, "fasta").seq)
                break
            except Exception as error:
                if attempt == 2:
                    print(f"Could not download {copy['acc']}:{lower}-{upper} ({error}). Skipping this copy.")
                else:
                    time.sleep(2 ** (attempt + 1))
        sequences.append(sequence)
        time.sleep(pause)

        if n % 100 == 0:
            print(f"Downloaded {n} of {len(copies)} regions")

    return sequences


def orient_flanks(upstream: str, downstream: str, strand: str) -> tuple[str, str]:
    """
    Puts a copy's flanks into the orientation of the element (the query as searched). \n
    For a copy on the - strand, the reverse complement of the downstream flank becomes the left flank, and vice versa. \n
    Returns the left and right flanks.
    """
    if strand == "+":
        return upstream, downstream

    return reverse_complement(downstream), reverse_complement(upstream)


def combine_flanks(fasta_dir: str, copies: list, args: object) -> str:
    """
    Takes the extracted regions and cuts the upstream and downstream flanks out of each, using the element boundaries. \n
    The flanks are oriented to the element (orient_flanks) and joined to make the query for the empty-site search. \n
    Copies with a flank shorter than 50 nt are not searched, because the joined flanks could not be told apart from the copy's own genome. \n
    They stay in the sites table, flagged flank_short. Writes the joined flanks to a fasta file and returns its location.
    """
    with open(f"{fasta_dir}") as handle:
        records: list = list(SeqIO.parse(handle, "fasta"))

    if len(records) != len(copies):
        raise RuntimeError(f"{fasta_dir} has {len(records)} records for {len(copies)} copies — cannot pair flanks reliably.")

    flanking_regions: list[SeqRecord] = []
    region_errors: int = 0
    too_short: int = 0

    for copy, record in zip(copies, records):
        region_lower, region_upper = get_flanking_coords(copy, args.flank_length)
        region: str = str(record.seq).upper()

        # A failed download, or a different sequence version on the NCBI server, gives the wrong length.
        if len(region) != region_upper - region_lower + 1:
            region_errors += 1
            continue

        upstream_length: int = max(0, copy["elem_lo"] - region_lower)
        downstream_length: int = max(0, region_upper - copy["elem_hi"])
        upstream: str = region[:upstream_length]
        downstream: str = region[len(region) - downstream_length:] if downstream_length > 0 else ""

        copy["L"], copy["R"] = orient_flanks(upstream, downstream, copy["is_strand"])

        if len(copy["L"]) >= MIN_FLANK and len(copy["R"]) >= MIN_FLANK:
            copy["concat_index"] = len(flanking_regions)
            flanking_regions.append(SeqRecord(Seq(copy["L"] + copy["R"]), id = copy["copy_id"],
                                              description = f"junction={len(copy['L'])}"))
        else:
            too_short += 1

    # Write the combined flanks into a file
    output_path: str = f"{args.output}_concat_flanks.fasta"
    SeqIO.write(flanking_regions, output_path, "fasta")
    if region_errors > 0:
        print(f"Flanks combined: excluded {region_errors} copies whose region could not be extracted at the expected length")
    if too_short > 0:
        print(f"Flanks combined: {too_short} copies have a flank shorter than {MIN_FLANK} nt (contig end) and were not searched")
    if region_errors == 0 and too_short == 0:
        print("Flanks combined")

    print(f"Blasting {len(flanking_regions)} flanking regions")

    return output_path


def blastn_flanking_regions(args: object, flanking_regions_path: str) -> list[str]:
    """
    Parses and stores argparse variables and sends them to the blastn program. \n
    On the NCBI server the joined flanks are sent in batches of 50, which the server handles far more reliably than one large request. \n
    Returns the locations of the xml outputs, in query order, for further processing by process_target_hits.
    """

    """
    The reward/penalty and gapopen/gapextend values are optional, but by default are set to a balanced reward/penalty of 2/-3
    and a gapextend and gapopen penalty of 0/4
    """
    flanking_blast_output: str = f"{args.output}_blasted_flanks"
    records: list[SeqRecord] = list(SeqIO.parse(flanking_regions_path, "fasta"))
    if not records:
        print("No flanking regions to blast")
        return []

    batch_size: int = REMOTE_BATCH_SIZE if args.use_remote else len(records)
    batches: list[list] = [records[start:start + batch_size] for start in range(0, len(records), batch_size)]

    xml_paths: list[str] = []
    for n, batch in enumerate(batches, start = 1):
        if len(batches) == 1:
            query_path, xml_path = flanking_regions_path, f"{flanking_blast_output}.xml"
        else:
            query_path, xml_path = f"{flanking_blast_output}_batch{n}.fasta", f"{flanking_blast_output}_batch{n}.xml"
            SeqIO.write(batch, query_path, "fasta")
            print(f"Submitting batch {n} of {len(batches)} to the NCBI BLAST server")

        # Run the assembled blast command using the provided arguments
        blastn_cmd: list[str] = ["blastn", "-query", query_path, "-out", xml_path, "-outfmt", "5",
                                 "-max_hsps", str(args.alignments), "-reward", str(args.reward),
                                 "-penalty", str(args.penalty), "-gapopen", str(args.gapopen),
                                 "-gapextend", str(args.gapextend)] \
                                + blast_location_flags(args) + shlex.split(args.other_target)
        subprocess.run(blastn_cmd, check = True)
        xml_paths.append(xml_path)

        if query_path != flanking_regions_path:
            Path(query_path).unlink()

    print("Flanks blasted")

    return xml_paths


def process_target_hits(flanking_blast_output_dirs: list, copies: list, args: object) -> None:
    """
    Filters the top blast hit of each joined flank by its bit score. A hit above the threshold must cover both flanks, so it is an empty site. \n
    Writes satisfactory empty sites to _all_targets.fasta ([i] = joined-flank record i) and _unique_targets.fasta. \n
    Reverse-strand hits are written with their coordinates as upper-lower. Unique targets are de-duplicated on accession and
    coordinates regardless of strand, so one empty site found from copies assembled in opposite orientations is written once. \n
    The empty-site sequence (E, in the element's orientation because the joined flanks are) is stored on the copy record
    for junction validation (validate_junction).
    """
    searched_copies: list[dict] = sorted((copy for copy in copies if copy["concat_index"] is not None),
                                         key = lambda copy: copy["concat_index"])

    seen_targets: set = set()
    skipped_targets: int = 0
    total_targets: int = 0
    record_indexerror: int = 0
    alignment_text: list[str] = []

    unique_output_path: object = Path(f"{args.output}_unique_targets.fasta")
    all_output_path: object = Path(f"{args.output}_all_targets.fasta")

    with unique_output_path.open("w") as uniq_out, all_output_path.open("w") as all_out:
        for i, record in enumerate(record for path in flanking_blast_output_dirs for record in Blast.parse(path)):
            copy: dict = searched_copies[i]
            total_targets += 1
            try:
                alignment: object = record[0][0]
            except IndexError:
                record_indexerror += 1
                continue

            # Filter the alignment with the specified bit score multiplier
            passed: bool = alignment.annotations["bit score"] > args.bitscore_target * len(alignment.query.seq)
            if not args.minimal:
                status: str = "empty site" if passed else "below bit score threshold"
                alignment_text.append(f"# [{i}] {copy['copy_id']} -> {alignment.target.id} ({status})\n{alignment}\n")
            if not passed:
                skipped_targets += 1
                continue

            for result in extract_alignment_target_seq([alignment], "name", True):
                _, target_seq, low, high, is_reverse = result
                accession: str = get_target_accession(alignment, args)
                # Reverse-strand hits get coords reported as upper-lower to indicate orientation.
                coords: str = f"{high}-{low}" if is_reverse else f"{low}-{high}"
                all_id: str = f"{accession}:{coords}[{i}]"

                all_out.write(f">{all_id}\n{target_seq}\n")
                if (accession, low, high) not in seen_targets:
                    uniq_out.write(f">{accession}:{coords}\n{target_seq}\n")
                    seen_targets.add((accession, low, high))

                copy.update({"has_empty": True, "E": target_seq.upper(), "empty_acc": accession,
                             "empty_coords": coords, "empty_bitscore": alignment.annotations["bit score"]})

    if not args.minimal:
        write_file("".join(alignment_text), f"{args.output}_blasted_flanks.out", "w")
    if total_targets != len(searched_copies):
        print(f"Warning: {len(searched_copies)} joined flanks were searched but blast returned {total_targets} results")
    if record_indexerror > 0:
        print(f"Joined flanks with no blast hit:  {record_indexerror}")
    if total_targets > 0:
        print(f"Excluded {skipped_targets} of {total_targets} ({skipped_targets / total_targets * 100:.2f}%) ...")
    print(f"Total of {len(seen_targets)} unique targets written to: {unique_output_path}")
    print(f"All {total_targets - skipped_targets - record_indexerror} targets written to: {all_output_path}")


_ALIGNER = None


def get_aligner() -> PairwiseAligner:
    """
    Returns the local aligner used for junction validation (+2/-3, gap open -5, extend -2), created once.
    """
    global _ALIGNER
    if _ALIGNER is None:
        _ALIGNER = PairwiseAligner()
        _ALIGNER.mode = "local"
        _ALIGNER.match_score, _ALIGNER.mismatch_score = 2, -3
        _ALIGNER.open_gap_score, _ALIGNER.extend_gap_score = -5, -2

    return _ALIGNER


def validate_junction(left: str, right: str, k: int, empty_seq: str, win: int = JUNCTION_WIN) -> dict:
    """
    Aligns the joined flanks (left + right, so the TSD is present twice) against the empty-site sequence (same orientation). \n
    A clean empty site shows exactly k unaligned joined-flank bases at the junction (the duplicated TSD) and no extra empty-site bases there. Returns: \n
    junction_gap - joined-flank bases within k + 10 nt of the junction with no partner in the empty site (k for a clean insertion). \n
    subject_gap - empty-site bases between alignment blocks near the junction (e.g. bases deleted on insertion). \n
    aligned_L / aligned_R - flank bases outside the TSD aligned to the empty site. \n
    junction_pid - identity of the aligned bases within 50 nt of the TSD. aln_pid - identity of the whole alignment.
    """
    query: str = left + right
    junction: int = len(left)
    alignment = get_aligner().align(query, empty_seq)[0]
    query_blocks, empty_blocks = alignment.aligned
    lower, upper = junction - k - win, junction + k + win

    aligned: list[bool] = [False] * len(query)
    match: list[bool] = [False] * len(query)
    for (q0, q1), (e0, e1) in zip(query_blocks, empty_blocks):
        for offset in range(q1 - q0):
            aligned[q0 + offset] = True
            match[q0 + offset] = query[q0 + offset] == empty_seq[e0 + offset]

    first, last = query_blocks[0][0], query_blocks[-1][1]
    junction_gap: int = sum(1 for i in range(max(lower, first), min(upper, last)) if not aligned[i])
    subject_gap: int = 0
    for i in range(1, len(query_blocks)):
        previous_end, next_start = query_blocks[i - 1][1], query_blocks[i][0]
        if lower <= previous_end <= upper or lower <= next_start <= upper:
            subject_gap += int(empty_blocks[i][0] - empty_blocks[i - 1][1])

    near_junction: list[int] = [i for i in range(max(0, junction - k - 50), min(len(query), junction + k + 50)) if aligned[i]]
    n_aligned: int = sum(aligned)

    return {"junction_gap": junction_gap, "subject_gap": subject_gap,
            "aligned_L": sum(aligned[:max(0, junction - k)]), "aligned_R": sum(aligned[junction + k:]),
            "junction_pid": round(sum(match[i] for i in near_junction) / len(near_junction), 4) if near_junction else 0.0,
            "aln_pid": round(sum(match) / n_aligned, 4) if n_aligned else 0.0}


def extract_alignment_target_seq(alignments: list, id_type: str, process_reverse_comp: bool) -> Iterator[list]:
    """
    Takes a list of Biopython alignment objects and extracts the target sequence of the alignment. Yields a list of the target id, target sequence, target coordinates, and a reverse comp indicator.
    """

    """
    Thank you Michael Chai @https://github.com/trashmode for optimising this function for me and making it over 95% faster.
    This program would not be viable without your contributions.
    """

    for alignment in alignments:
        is_reverse: int = 0
        try:
            target_sequence: str = "".join(
                str(alignment.target.seq[ranges[0]:ranges[1]])
                for ranges in alignment.target.seq._data.defined_ranges
            )
        except AttributeError:
            target_sequence = extract_alignment_sequence_alternate(alignment)

        target_id: str = str(alignment.target.name) if id_type == "name" else str(alignment.target.id).split('|')[1]
        target_lower: int = alignment.coordinates[0][0]
        target_upper: int = alignment.coordinates[0][-1]

        if target_lower > target_upper:
            is_reverse = 1

        if is_reverse and process_reverse_comp:
            target_lower, target_upper = target_upper, target_lower
            target_sequence = str(Seq(target_sequence).reverse_complement())

        # Biopython reports alignment coords as 0-based half-open, but every
        # downstream consumer (blastdbcmd entry_batch, output FASTA IDs) expects
        # 1-based inclusive. The half-open upper bound numerically equals the
        # 1-based inclusive end, so only the smaller bound needs +1. The conditional
        # handles both the swapped case and the (caller-supplied) no-swap case.
        if target_lower <= target_upper:
            target_lower += 1
        else:
            target_upper += 1

        yield [target_id, target_sequence, int(target_lower), int(target_upper), is_reverse]


def extract_alignment_sequence_alternate(alignment: object) -> str:
    """
    An alternative and original method of extracting the target sequence from a Biopython alignment file. \n
    Handles some edge cases where the the alignment.target.seq._data doesn't have the defined_ranges property and the normal method errors out. \n
    Super inefficient because it checks if there is a base present for each coordinate of the target sequence range.
    """

    alignment_target_sequence = ""
    coords_sorted = sorted(alignment.coordinates[0])

    """
        From the lower coordinate, go basewise to the upper coordinate. If a base exists at the coordinate, append it to the sequence string. If the base does not
        exist, a Bio.Seq.UndefinedSequenceError will be parsed, in which case nothing is appended to the sequence string.
    """

    alignments_coordinates_lower = coords_sorted[0]
    alignments_coordinates_upper = coords_sorted[-1]
    j = alignments_coordinates_lower
    while j < alignments_coordinates_upper:
        try:
            alignment_target_sequence += alignment.target.seq[j]
        except Bio.Seq.UndefinedSequenceError:
            pass
        j += 1

    return alignment_target_sequence


def count_mismatches(first: str, second: str) -> int:
    """
    Counts the positions at which two equal-length strings differ.
    """
    return sum(a != b for a, b in zip(first, second))


def detect_tsd(left: str, right: str, kmax: int = TSD_MAX, mm_from: int = TSD_MM_FROM) -> tuple[int, int]:
    """
    Finds the TSD from a copy's own flanks: the longest k in 1..15 where the last k bases of the left flank equal the first k bases \n
    of the right flank, allowing 1 mismatch for k >= 6. Short TSDs are often found by chance, which is why the modal TSD across \n
    copies is used to anchor each site (anchor_k). Returns the TSD length (0 if none) and its mismatches.
    """
    best: tuple[int, int] = (0, 0)
    for k in range(1, min(kmax, len(left), len(right)) + 1):
        mismatches: int = count_mismatches(left[-k:], right[:k])
        if mismatches == 0 or (k >= mm_from and mismatches <= 1):
            best = (k, mismatches)

    return best


def tsd_ok(left: str, right: str, k: int, mm_from: int = TSD_MM_FROM) -> bool:
    """
    Checks whether a TSD of exactly length k fits these flanks (1 mismatch allowed for k >= 6). A TSD of 0 always fits.
    """
    if k == 0:
        return True
    if k > len(left) or k > len(right):
        return False
    mismatches: int = count_mismatches(left[-k:], right[:k])

    return mismatches == 0 or (k >= mm_from and mismatches <= 1)


def anchor_k(left: str, right: str, own_k: int, tsd_mode: int | None, slack: int = ANCHOR_SLACK) -> int:
    """
    Anchors a copy on the element's modal TSD length when its flanks support it. \n
    The longest-k rule overshoots by chance (e.g. a 2-bp TSD reads as 3 when the neighbouring bases repeat), which would shift +1 \n
    between copies of the same element. A copy whose own TSD exceeds the mode by more than 3 keeps its own k (flagged tsd_offmode later).
    """
    if tsd_mode is not None and tsd_ok(left, right, tsd_mode) and own_k - tsd_mode <= slack:
        return tsd_mode

    return own_k


def site_window(left: str, right: str, k: int, upstream: int, downstream: int) -> str | None:
    """
    Cuts positions -upstream..-1, +1..+downstream of the pre-insertion site: the host sequence left + right[k:] (TSD kept once), \n
    where +1 is the first TSD base (or the first right-flank base with no TSD) and there is no position 0. Returns None if a flank is too short.
    """
    host: str = left + right[k:]
    site: int = len(left) - k
    if site - upstream < 0 or site + downstream > len(host):
        return None

    return host[site - upstream:site + downstream]


def window_padded(left: str, right: str, k: int, upstream: int, downstream: int, pad: str = "N") -> str:
    """
    As site_window, but pads with N where a flank is too short, so every window has the same length.
    """
    host: str = left + right[k:]
    site: int = len(left) - k
    lower, upper = site - upstream, site + downstream

    return pad * max(0, -lower) + host[max(0, lower):min(len(host), upper)] + pad * max(0, upper - len(host))


def end_leak(site_m5_p5: str, element_seq: str, min_match: int = END_LEAK_MIN_MATCH) -> bool:
    """
    Checks whether the 10 nt around the insertion point (-5..+5) resemble an element terminus on either strand (>= 8 of 10 bases). \n
    That happens when the element boundary is wrong (element bases left in a flank) or when the copy sits next to another copy.
    """
    probes: list[str] = [element_seq[:10], element_seq[-10:], reverse_complement(element_seq[:10]),
                         reverse_complement(element_seq[-10:])]
    for probe in probes:
        if sum(a == b for a, b in zip(site_m5_p5, probe)) >= min_match:
            return True

    return False


def call_insertion_sites(copies: list, element_seq: str) -> int | None:
    """
    Reconstructs the insertion site of every copy (ported from process_copies in the rna-guided pipeline's s03_sites.py): \n
    1. finds the TSD in each copy's own flanks (detect_tsd), \n
    2. sets the element's modal TSD from clean empty-site junctions when there are at least 5, otherwise from the copies' own flanks, \n
    3. anchors each copy on the modal TSD where its flanks support it (anchor_k), \n
    4. validates the junction against the empty site and records QC flags, \n
    5. cuts the +/-50 and +/-100 nt site windows. \n
    Returns the modal TSD length.
    """
    own_validation: dict = {}
    for n, copy in enumerate(copies):
        copy["tsd_len_own"], copy["tsd_mm_own"] = detect_tsd(copy["L"], copy["R"])
        copy["len_L"], copy["len_R"] = len(copy["L"]), len(copy["R"])
        if copy["E"] is not None:
            own_validation[n] = validate_junction(copy["L"], copy["R"], copy["tsd_len_own"], copy["E"])

    # Prefer the junction gap measured against clean empty sites: copies inside composite transposons have a cargo
    # junction with no TSD and no empty site, and can outnumber true insertions (IS10A: 445 of 705 copies).
    clean_gaps: list[int] = [validation["junction_gap"] for validation in own_validation.values()
                             if validation["subject_gap"] == 0
                             and min(validation["aligned_L"], validation["aligned_R"]) >= MIN_FLANK]
    from_junctions: bool = len(clean_gaps) >= MODE_MIN_JUNCTIONS
    # Copies with a short flank are left out of the fallback: missing flank reads as "no TSD" and would pull the mode to 0.
    candidates: list[int] = clean_gaps if from_junctions else \
        [copy["tsd_len_own"] for copy in copies
         if copy["ends_complete"] and copy["len_L"] >= MIN_FLANK and copy["len_R"] >= MIN_FLANK]
    tsd_mode: int | None = Counter(candidates).most_common(1)[0][0] if candidates else None

    for n, copy in enumerate(copies):
        left, right = copy["L"], copy["R"]
        k: int = anchor_k(left, right, copy["tsd_len_own"], tsd_mode)
        copy["tsd_len"], copy["tsd_mode"] = k, tsd_mode
        copy["tsd_seq"] = left[-k:] if k else ""
        copy["tsd_mm"] = count_mismatches(left[-k:], right[:k]) if k else 0

        flags: list[str] = []
        if not copy["ends_complete"]:
            flags.append("ends_incomplete")
        if tsd_mode is not None and abs(k - tsd_mode) > 1:
            flags.append("tsd_offmode")
        if tsd_mode and k == 0:
            flags.append("tsd_absent")
        if len(left) < MIN_FLANK or len(right) < MIN_FLANK:
            flags.append("flank_short")

        copy["validated"] = False
        if copy["E"] is not None:
            # Re-align only when the anchored TSD differs from the copy's own.
            validation: dict = own_validation[n] if k == copy["tsd_len_own"] else \
                validate_junction(left, right, k, copy["E"])
            copy.update(validation)
            if validation["junction_gap"] != k:
                flags.append("junction_gap_ne_k")
            if validation["subject_gap"] > 0:
                flags.append("subject_gap")
            if validation["aligned_L"] < MIN_FLANK or validation["aligned_R"] < MIN_FLANK:
                flags.append("short_alignment")
            copy["validated"] = (validation["junction_gap"] == k and validation["subject_gap"] == 0
                                 and validation["aligned_L"] >= MIN_FLANK and validation["aligned_R"] >= MIN_FLANK)

        site_m5_p5: str | None = site_window(left, right, k, 5, 5)
        if site_m5_p5 and end_leak(site_m5_p5, element_seq):
            flags.append("end_leak")

        copy["site_m50_p50"] = window_padded(left, right, k, 50, 50)
        copy["win_m100_p100"] = window_padded(left, right, k, 100, 100)
        copy["flags"] = flags

    print(f"Modal TSD length: {tsd_mode} (from {'empty-site junctions' if from_junctions else 'flanks'})")

    return tsd_mode


def scan_repeats(copies: list, temp_dir: Path, args: object) -> None:
    """
    Flags sites whose +/-50 window carries >= 30 nt at >= 80 % identity to a sequence in the repeat database \n
    (an insertion into another IS, or element sequence left in a flank). Windows that are mostly N are not tested (in_repeat = NA).
    """
    query_path: Path = temp_dir / "sites_m50_p50.fasta"
    records: list[SeqRecord] = [SeqRecord(Seq(copy["site_m50_p50"]), id = f"s{n}", description = "")
                                for n, copy in enumerate(copies) if copy["site_m50_p50"].count("N") < 50]
    if not records:
        return
    SeqIO.write(records, query_path, "fasta")

    result = subprocess.run(
        ["blastn", "-task", "blastn", "-query", str(query_path), "-db", args.repeat_blastdb,
         "-num_threads", str(args.threads), "-outfmt", "6 qseqid sseqid pident length", "-evalue", "1e-3",
         "-dust", "no", "-max_target_seqs", "5"],
        capture_output = True, text = True, check = True)

    hit: set = set()
    for line in result.stdout.splitlines():
        fields: list[str] = line.split("\t")
        if float(fields[2]) >= 80 and int(fields[3]) >= 30:
            hit.add(int(fields[0][1:]))

    tested: set = {int(record.id[1:]) for record in records}
    for n, copy in enumerate(copies):
        copy["in_repeat"] = (n in hit) if n in tested else None


def scan_low_complexity(copies: list, temp_dir: Path) -> None:
    """
    Runs dustmasker (default level 20) on the +/-50 windows and flags a site as low complexity if >= 10 masked bases fall within -20..+20. \n
    Reported only; it does not affect whether a site is usable.
    """
    query_path: Path = temp_dir / "sites_dust.fasta"
    SeqIO.write([SeqRecord(Seq(copy["site_m50_p50"]), id = f"s{n}", description = "") for n, copy in enumerate(copies)],
                query_path, "fasta")
    result = subprocess.run(["dustmasker", "-in", str(query_path), "-outfmt", "interval"],
                            capture_output = True, text = True, check = True)

    masked: Counter = Counter()
    current: int = -1
    for line in result.stdout.splitlines():
        if line.startswith(">"):
            current = int(line[2:].split()[0])
        elif " - " in line:
            start, end = map(int, line.split(" - "))
            lower, upper = max(start, 30), min(end, 69)    # 0-based indices of -20..+20 in the 100-nt window
            if upper >= lower:
                masked[current] += upper - lower + 1

    for n, copy in enumerate(copies):
        copy["low_complexity"] = masked[n] >= 10


def set_usable(copy: dict) -> None:
    """
    Summarises a copy's flags in boundary_qc and decides whether it is usable as an insertion site: \n
    no bad flags, not inside a repeat, and its junction validated against an empty site.
    """
    copy["boundary_qc"] = ",".join(copy["flags"]) or "pass"
    copy["usable"] = (not (BAD_FLAGS & set(copy["flags"])) and copy["in_repeat"] is not True
                      and copy["validated"] is True)


def rep_rank(copy: dict) -> tuple:
    """
    Sort key for choosing an event's representative copy. Lower is better: usable, validated, modal TSD, longer flanks.
    """
    return (not copy["usable"], copy["validated"] is not True, "tsd_offmode" in copy["flags"],
            -(copy["len_L"] + copy["len_R"]))


def cdhit(records: list, temp_dir: Path, tag: str, threads: int = 1) -> dict:
    """
    Clusters (id, sequence) records with cd-hit-est -c 0.95 -aS 0.9 -r 0 (sites are already oriented, so only the + strand is compared). \n
    Returns a dictionary of {record id: cluster number}.
    """
    if not records:
        return {}

    fasta_path: Path = temp_dir / f"{tag}.fasta"
    output_path: Path = temp_dir / f"{tag}.cdhit"
    SeqIO.write([SeqRecord(Seq(sequence), id = record_id, description = "") for record_id, sequence in records],
                fasta_path, "fasta")
    subprocess.run(["cd-hit-est", "-i", str(fasta_path), "-o", str(output_path), "-c", str(CDHIT_IDENTITY),
                    "-aS", "0.9", "-n", "10", "-r", "0", "-d", "0", "-M", "0", "-T", str(threads)],
                   capture_output = True, text = True, check = True)

    membership: dict = {}
    cluster: int = -1
    with open(str(output_path) + ".clstr") as handle:
        for line in handle:
            if line.startswith(">Cluster"):
                cluster = int(line.split()[1])
            else:
                match = re.search(r">(.+?)\.\.\.", line)
                if match:
                    membership[match.group(1)] = cluster

    return membership


def group_events(copies: list, element_id: str, temp_dir: Path, args: object) -> list[dict]:
    """
    Collapses copies of the same insertion (e.g. one insertion inherited by many related genomes) into independent events, \n
    by clustering their +/-100 nt site windows with cd-hit-est. Windows that are mostly N stay as single-copy events. \n
    Sets event_id and is_event_rep on each copy and returns one row per event, described by its best copy (rep_rank).
    """
    records: list[tuple[str, str]] = [(f"c{n}", copy["win_m100_p100"]) for n, copy in enumerate(copies)
                                      if copy["win_m100_p100"].count("N") < 100]
    membership: dict = cdhit(records, temp_dir, f"events_{safe_name(element_id)}", args.threads)

    groups: dict = {}
    for n, copy in enumerate(copies):
        groups.setdefault(membership.get(f"c{n}", f"x{n}"), []).append(copy)

    events: list[dict] = []
    for n, members in enumerate(groups.values()):
        members.sort(key = rep_rank)
        event_id: str = f"{element_id}|e{n}"
        for j, copy in enumerate(members):
            copy["event_id"], copy["is_event_rep"] = event_id, j == 0
        representative: dict = members[0]
        events.append({
            "event_id": event_id, "element_id": element_id, "n_copies": len(members),
            "n_genomes": len({copy["acc"] for copy in members}),
            "n_validated": sum(copy["validated"] is True for copy in members),
            "usable": representative["usable"], "tsd_len": representative["tsd_len"],
            "low_complexity": representative["low_complexity"], "rep_copy": representative["copy_id"],
            "rep_site": representative["site_m50_p50"], "rep_window": representative["win_m100_p100"]})

    print(f"{len(copies)} copies collapse into {len(events)} insertion events "
          f"({sum(bool(event['usable']) for event in events)} usable)")

    return events


def cluster_events(all_events: list, temp_dir: Path, args: object) -> list[dict]:
    """
    Clusters the usable events of every element in the input together, so an insertion found by two related elements \n
    (e.g. two isoforms of the same IS) is counted once. Sets cluster_event_id on each event and returns one row per cluster event.
    """
    usable_events: list[dict] = [event for event in all_events if event["usable"]]
    records: list[tuple[str, str]] = [(f"v{n}", event["rep_window"]) for n, event in enumerate(usable_events)]
    membership: dict = cdhit(records, temp_dir, "cluster_events", args.threads)

    groups: dict = {}
    for n, event in enumerate(usable_events):
        groups.setdefault(membership.get(f"v{n}", f"x{n}"), []).append(event)

    cluster_rows: list[dict] = []
    for event in all_events:
        event["cluster_event_id"] = ""
    for n, members in enumerate(groups.values()):
        cluster_event_id: str = f"ce{n}"
        for event in members:
            event["cluster_event_id"] = cluster_event_id
        cluster_rows.append({"cluster_event_id": cluster_event_id, "n_events": len(members),
                             "elements": ",".join(sorted({event["element_id"] for event in members})),
                             "rep_event": members[0]["event_id"], "rep_site": members[0]["rep_site"]})

    return cluster_rows


def percent(count: int, total: int) -> float | str:
    """
    Returns count as a percentage of total, rounded to 1 decimal place, or NA when total is 0.
    """
    return round(100 * count / total, 1) if total else "NA"


def summarise_element(element_id: str, flipped: bool, filtered_alignments: list, copies: list, events: list,
                      tsd_mode: int | None) -> dict:
    """
    Makes the one-row QC summary of an element: how many copies were found, searched, validated and usable, and how many independent events they form.
    """
    n: int = len(copies)

    return {
        "element_id": element_id, "flipped": flipped, "is_alignments": len(filtered_alignments), "copies": n,
        "pct_ends_complete": percent(sum(bool(copy["ends_complete"]) for copy in copies), n),
        "copies_searched": sum(copy["concat_index"] is not None for copy in copies),
        "tsd_mode": tsd_mode, "pct_at_mode": percent(sum(copy["tsd_len"] == tsd_mode for copy in copies), n),
        "tsd_len_dist": ";".join(f"{k}:{v}" for k, v in sorted(Counter(copy["tsd_len"] for copy in copies).items())),
        "pct_has_empty": percent(sum(bool(copy["has_empty"]) for copy in copies), n),
        "pct_validated": percent(sum(copy["validated"] is True for copy in copies), n),
        "pct_boundary_fail": percent(sum(copy["boundary_qc"] != "pass" for copy in copies), n),
        "pct_in_repeat": percent(sum(copy["in_repeat"] is True for copy in copies), n),
        "pct_usable": percent(sum(bool(copy["usable"]) for copy in copies), n),
        "events": len(events), "events_usable": sum(bool(event["usable"]) for event in events),
        "flags": ";".join(f"{k}:{v}" for k, v in Counter(flag for copy in copies for flag in copy["flags"]).most_common()),
    }


def format_value(value: object) -> object:
    """
    Formats one table value the way the rna-guided pipeline does (rgt/io.py fmt): None/NaN -> NA, True/False -> yes/no, floats to 4 significant figures.
    """
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return "NA" if value != value else f"{value:.4g}"

    return value


def write_table(rows: list, columns: list, filename: str) -> None:
    """
    Writes a list of dictionaries as a tab separated table with the given columns, formatted with format_value.
    """
    formatted_rows: list[dict] = [{column: format_value(row.get(column)) for column in columns} for row in rows]
    pd.DataFrame(formatted_rows, columns = columns).to_csv(filename, sep = "\t", index = False)


def write_file(content: str, filename: str, mode: str) -> None:
    """
    Writes or appends any content parsed into this function into a plaintext file. \n
    Has two writing types: \n
    parse the string "w" into type to write(overwrites existing data). \n
    parse the string "a" or "append" into type to append (adds to any existing text in the file).
    """
    write_mode = "a" if mode in ("append", "a") else "w"
    with open(filename, write_mode) as f:
        f.write(content)


def main() -> None:
    args: object = parse_args()
    check_dependencies(args)
    args = resolve_database(args)

    target_dir = args.output
    temp_dir: Path = Path(tempfile.mkdtemp(prefix = f"identify_target_sites_{safe_name(Path(args.query).stem)}_"))

    # Files that describe the whole input (every element together) are named after the input fasta.
    summary_output: str = get_summary_output(args)
    all_events: list[dict] = []
    qc_rows: list[dict] = []

    try:
        if not args.skip_scans:
            args.repeat_blastdb = make_repeat_database(args, temp_dir)

        for fasta_path, element_id, flipped in expand_multifasta(args, temp_dir):
            print(f"\n=== {element_id}{' (reverse complemented to put its longest ORF on +)' if flipped else ''} ===")
            args.output = target_dir
            args.query = fasta_path
            args = process_args_output(args)
            element_seq: str = str(SeqIO.read(fasta_path, "fasta").seq).upper()

            insertion_seq_blastn_output: str = blast_insertion_sequence(args)
            blastn_results: Blast.Record = read_blastn(insertion_seq_blastn_output)
            filtered_alignments: list[object] = process_and_write_hits(blastn_results, args)
            copies: list[dict] = get_insertion_copies(filtered_alignments, element_id, args)
            if not copies:
                print("No satisfactory IS alignments found. Skipping.")
                qc_rows.append(summarise_element(element_id, flipped, filtered_alignments, [], [], None))
                continue

            flanks_output_location: str = extract_filtered_flanks(copies, args)
            flanking_regions_path: str = combine_flanks(flanks_output_location, copies, args)
            blasted_flanks_paths: list[str] = blastn_flanking_regions(args, flanking_regions_path)
            process_target_hits(blasted_flanks_paths, copies, args)

            tsd_mode: int | None = call_insertion_sites(copies, element_seq)
            if not args.skip_scans:
                scan_repeats(copies, temp_dir, args)
                scan_low_complexity(copies, temp_dir)
            for copy in copies:
                set_usable(copy)
            events: list[dict] = group_events(copies, element_id, temp_dir, args)

            write_table(copies, SITE_COLUMNS, f"{args.output}_sites.tsv")
            write_table(events, EVENT_COLUMNS, f"{args.output}_events.tsv")
            all_events += events
            qc_rows.append(summarise_element(element_id, flipped, filtered_alignments, copies, events, tsd_mode))

        cluster_rows: list[dict] = cluster_events(all_events, temp_dir, args)
        write_table(all_events, EVENT_COLUMNS + ["cluster_event_id"], f"{summary_output}_all_events.tsv")
        write_table(cluster_rows, CLUSTER_EVENT_COLUMNS, f"{summary_output}_cluster_events.tsv")
        write_table(qc_rows, QC_COLUMNS, f"{summary_output}_qc_summary.tsv")
        print(f"\n{len(qc_rows)} elements, {len(all_events)} insertion events, {len(cluster_rows)} usable events after "
              f"merging across elements. Summary tables written to: {summary_output}_*.tsv")
    finally:
        shutil.rmtree(temp_dir, ignore_errors = True)


if __name__ == "__main__":
    main()

import re
from io import StringIO
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio.Blast import NCBIWWW, NCBIXML


def read_fasta(file_input):
    """
    Reads a FASTA file or string input and parses sequences into a dictionary.

    Args:
        file_input (str | StringIO): File path, string content, or StringIO buffer.

    Returns:
        dict: A dictionary of {sequence_id: DNA_sequence}.
     """

    sequences = {}
    if isinstance(file_input, str) and not file_input.endswith(
        (".fasta", ".fa", ".txt")
    ):
        handle = StringIO(file_input)
    else: 
        handle = file_input

    for record in SeqIO.parse(handle, "fasta"):
        sequences[record.id] = str(record.seq).upper()

    return sequences

def len_of_seq(dna_seq):
    """
    Calculates the total length of a DNA sequence in base pairs (bp).

    Args:
        dna_seq (str): DNA sequence.

    Returns:
        int: Sequence length.
    """
    dna_lenght = len(dna_seq)
    return dna_lenght

def calculate_gc(dna_seq):
    """
    Calculates the GC content percentage of a DNA sequence.

    Args:
        dna_seq (str): DNA sequence.

    Returns:
        float: GC content percentage rounded to 2 decimal places.
    """
    gc_percent = gc_fraction(dna_seq) * 100

    return round(gc_percent, 2)

def revers_complement(dna_seq):
    """
    Generates the reverse complement of a DNA sequence.

    Args:
        dna_seq (str): Original DNA sequence.

    Returns:
        str: Reverse complemented DNA sequence.
    """
    bio_seq = Seq(dna_seq)
    return str(bio_seq.reverse_complement())

def translate_dna(dna_seq):
    """
    Translates a DNA sequence into an amino acid (protein) sequence.
    Trims any trailing bases that do not form a full codon triplet.

    Args:
        dna_seq (str): DNA sequence.

    Returns:
        str: Translated amino acid sequence.
    """
    tail = len(dna_seq) % 3
    if tail != 0:
        dna_seq = dna_seq[:-tail]
    
    return str(Seq(dna_seq).translate())

def find_orfs_and_preteins(dna_seq, min_aa_length = 10):
    """
    Identifies Open Reading Frames (ORFs) across all 6 reading frames.
    Searches for start codon ('M') and stop codon ('*').

    Args:
        dna_seq (str): DNA sequence.
        min_aa_length (int): Minimum required amino acid length (default: 10).

    Returns:
        list[str]: Unique set of identified protein sequences.
    """
    proteins = []
    strands = [dna_seq.upper(), revers_complement(dna_seq).upper()]

    for strand in strands: 
        for frame in range(3):
            translated = translate_dna(strand[frame:])

            for i, aa in enumerate(translated):
                if aa == "M":
                    stop_pos = translated.find("*", i)
                    if stop_pos != -1: 
                        protein = translated[i:stop_pos]
                        if len(protein) >= min_aa_length:
                            proteins.append(protein)
    return list(set(proteins))

def identify_protein(protein_seq):
    """
    Queries NCBI BLASTp (SwissProt database) with an amino acid sequence
    to identify the best matching protein description.

    Args:
        protein_seq (str): Amino acid sequence.

    Returns:
        str: Best matching protein title or a "no match" notification.
    """
    result_handle = NCBIWWW.qblast("blastp", "swissprot", protein_seq)
    blast_record = NCBIXML.read(result_handle)

    if blast_record.alignments:
        best_match = blast_record.alignments[0]
        return best_match.title  
    else:
        return "Neznámy proteín (žiadna zhoda v databáze)"

def find_motif(dna_seq: str, motif_str: str) -> list[int]:
    """
    Finds all 1-based start positions of a target motif in a DNA sequence.
    Uses regular expressions with lookahead to detect overlapping matches.

    Args:
        dna_seq (str): Target DNA sequence to search within.
        motif_str (str): Sequence pattern/motif to locate.

    Returns:
        list[int]: List of 1-based start positions where the motif occurs.
    """
    if not motif_str:
        return []
    
    seq_obj = Seq(dna_seq)
    pattern = f"(?=({re.escape(motif_str)}))"
    matches = re.finditer(pattern, str(seq_obj))

    return [match.start() + 1 for match in matches]


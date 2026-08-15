import csv
import DNA_Toolkit as toolkit

# 1. Inputs (FASTA file path and target motif)
fasta_file = "sample_sequences.fasta"
target_motif = "ATCG"
output_csv = "dna_analysis_report.csv"

def run_pipline(): 
    print("=== STARTING DNA SEQUENCE ANALYSIS ===\n")
    # Load sequences using the toolkit function
    sequence = toolkit.read_fasta(fasta_file)

    if not sequence:
        print(f"Error: File '{fasta_file}' contains no sequences or does not exist.")
        return

    report_data = []

    # Process each sequence from the file
    for seq_id, seq in sequence.items():
        seq_length = toolkit.len_of_seq(seq)
        gc_content = toolkit.calculate_gc(seq)
        rev_complement = toolkit.revers_complement(seq)
        motif_position = toolkit.find_motif(seq, target_motif)

        proteins = toolkit.find_orfs_and_preteins(seq, min_aa_length=10)
        protein_str = ", ".join(proteins) if proteins else "No ORF found"

        #Store data for this sequences
        row = {
            "Sequence ID": seq_id,
            "Length (bp)": seq_length,
            "GC Content (%)": gc_content,
            "Reverse Complement": rev_complement,
            "Motif Positions": str(motif_position) if motif_position else "Not found",
            "Encoded Proteins": protein_str
        }
        report_data.append(row)

        # Clean terminal output
        print(f"ID: {seq_id}")
        print(f"  ├─ Length: {seq_length} bp")
        print(f"  ├─ GC Content: {gc_content}%")
        print(f"  ├─ '{target_motif}' Motif Positions: {motif_position}")
        print(f"  ├─ ORF Proteins: {protein_str}")
        print(f"  └─ Rev. Comp. (first 20bp): {rev_complement[:20]}...")
        print("-" * 50)

    # 2. Export results to a CSV report file
    fieldnames = [
        "Sequence ID", 
        "Length (bp)", 
        "GC Content (%)", 
        "Reverse Complement", 
        "Motif Positions", 
        "Encoded Proteins"
    ]

    with open(output_csv, mode = "w", newline = "", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(report_data)

    print(f"\n✅ Analysis complete! Final report saved to: {output_csv}")

if __name__ == "__main__":
    run_pipline()
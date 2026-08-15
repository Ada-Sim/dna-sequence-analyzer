import io
import pandas as pd
import streamlit as st
import DNA_Toolkit as toolkit

# Web application page setup
st.set_page_config(page_title="DNA Sequence Analyzer", page_icon="🧬", layout="wide")
st.title("DNA Analyzer")
st.write("Upload a FASTA file, specify a custom search motif, and generate a complete sequence analysis.")

st.sidebar.header("Input Settings")

# 1. File uploader for FASTA input
uploded_file = st.sidebar.file_uploader("Upload FASTA File", type=["fasta", "fa", "txt"])

# 2. Dynamic user input for motif search
targe_motif = st.sidebar.text_input("Enter search motif:", value="ATCG").strip().upper()

# 3. Setting for minimum protein length
min_protein_len = st.sidebar.number_input("Min. Protein Length (AA):", min_value=1, value=10)

if uploded_file is not None:
    # Read the content of the uploaded file
    stringio = io.StringIO(uploded_file.getvalue().decode("utf-8"))
    sequences = toolkit.read_fasta(stringio)

    if not sequences:
        st.error("The uploaded file contains no valid DNA sequences.")
    else:
        st.success(f"Successfully loaded {len(sequences)} sequence(s)!")

    results = []

    for seq_id, seq in sequences.items():
        seq_length = toolkit.len_of_seq(seq)
        gc_content = toolkit.calculate_gc(seq)
        rev_comp = toolkit.revers_complement(seq)
        motif_pos = toolkit.find_motif(seq, targe_motif) if targe_motif else []
        proteins = toolkit.find_orfs_and_preteins(seq, min_aa_length=min_protein_len)


        results.append({
                "Sequence ID": seq_id,
                "Length (bp)": seq_length,
                "GC Content (%)": gc_content,
                "Motif Positions": str(motif_pos) if motif_pos else "Not found",
                "ORF Proteins": ", ".join(proteins) if proteins else "No ORF found",
                "Reverse Complement": rev_comp
            })

        # Display results in an interactive data table
    st.subheader("📊 Analysis Results Overview")
    st.dataframe(results, use_container_width=True)

    # Allow direct CSV download from the web interface
    df = pd.DataFrame(results)
    csv_data = df.to_csv(index=False).encode("utf-8")

    st.download_button(
        label="📥 Download Results as CSV",
        data=csv_data,
        file_name="dna_analysis_results.csv",
        mime="text/csv",
        key="unique_dna_download_button",
    )
else:
    st.info("👈 Please upload a FASTA file in the sidebar to start the analysis.")
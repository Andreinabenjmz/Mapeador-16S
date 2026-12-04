# 🧬 16S rRNA Coverage Mapper

A Streamlit web application designed to evaluate 16S rRNA sequence coverage and assist in phylogenetic dataset curation. It determines which sequences are suitable for a Maximum Likelihood backbone tree and which should be analyzed via phylogenetic placement (e.g., pplacer).

## 📋 What it does

1. Loads a **reference 16S rRNA sequence** (downloaded from NCBI by accession number, uploaded as a FASTA file, or pasted directly). Default reference: *Vibrio alginolyticus* NBRC 15630ᵀ (PQ443934.1).
2. Aligns each query sequence against the reference (Smith–Waterman local alignment) and extracts **start and end coordinates**.
3. Determines which **hypervariable regions (V1–V9)** are covered by each sequence (based on *E. coli* K-12 numbering).
4. Classifies each sequence based on its length and coverage:

   | Category | Default Criteria |
   |---|---|
   | Main tree (Backbone) | ≥ 1300 bp |
   | Main tree (verify coverage) | 1000–1299 bp |
   | Supplementary tree / pplacer | < 1000 bp but ≥ 3 V-regions |
   | Resequence | < 1000 bp and < 3 V-regions |

   *(Thresholds are adjustable in the sidebar).*

5. Calculates the **common region** across selected sequences to estimate the usable alignment length after trimming.

## 📊 Outputs

- **Numerical table**: Length, reference coordinates, % identity, V-regions covered, and a recommendation for each sequence (exportable to CSV).
- **Coverage figure**: Graphical map with shaded V-regions and colored bars based on phylogenetic utility (exportable to PNG, 300 dpi).
- **Pairwise overlap matrix**: Heatmap showing shared base pairs (bp) between sequences. Red cells indicate pairs below the minimum overlap threshold, which should not be compared in the same tree without declaring the limitation.
- **Problematic pairs**: Explicit list of sequences with insufficient overlap.
- **Maximal comparable sets**: Groups of sequences where all pairs overlap above the threshold, indicating viable compositions for a tree.
- **Warning**: If any sequence has < 90% identity against the reference (possible contamination or sequencing error).

## 🚀 Installation and Usage

To run this app locally, you need Python 3.8+ installed.

```bash
# 1. Clone this repository
git clone https://github.com/Andreinabenjmz/Mapeador-16S.git
cd Mapeador-16S

# 2. Install dependencies
pip install -r requirements.txt

# 3. Run the app
streamlit run app.py
Open your browser at http://localhost:8501.

Alternatively, use the live web version hosted on Streamlit Community Cloud: Mapeador-16S Live App

📁 Repository Files
app.py — Streamlit user interface.

mapper.py — Core logic for alignment, mapping, classification, and figure generation.

requirements.txt — Python dependencies.

CITATION.cff — Citation metadata for the software.

LICENSE — MIT License.

📝 Notes
V-region coordinates are standardized to E. coli K-12. In Vibrio (and most bacteria), the 16S rRNA gene has a nearly identical length (~1540 bp), so the offset is minimal.

The tool accepts DNA sequences (A, C, G, T, U, N); other characters are automatically removed.

Development Note: This application was conceptualized and designed by Andreina Bendayan. AI-assisted coding tools were utilized to translate the analytical workflow into Python/Streamlit. The author validated all scientific outputs and assumes full responsibility for the tool's functionality.

👩‍🔬 Author
Andreina Bendayan
Laboratorio de Bionanotecnología
Centro de Ingeniería de Materiales y Nanotecnología (CIMN)
Instituto Venezolano de Investigaciones Científicas (IVIC)

📜 License
This project is licensed under the MIT License - see the LICENSE file for details.

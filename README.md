# Visualization-of-CRISPR-Screen-Hit-Genes-in-Context-of-3D-Genome-Structure

## Project Overview:
- Visualize the distribution of CRISPR screen hits in the context of a 3D genome structure (running as an interactive 3D plot in browser)

- Use saved genome coordinate list from PASTIS output
- Convert CRISPR screened gene (Ensemble ID/symbol) -> chromosomal position (chromosome and TSS coordinate) -> bead number (row in PASTIS coordinate array) -> 3D plot coordinates (x, y, z)


## Required tools, libraries, and dependencies: (versions compatible with PASTIS)
- Windows operating system (Microsoft C++ build tools, "Desktop development with C++")

- python          (version 3.11.9)
- pip             (version 25.1.1)
- setup tools     (version 80.3.1)

- numpy           (version 1.26.4)
- pandas          (version 2.2.3)

- scipy           (version 1.13.1)
- scikit-learn    (version 1.5.2)
- autograd        (version 1.7.0)
- cython          (version 3.0.11)
- iced            (version 0.6.0)
- cooler          (version 0.10.2)
- h5py            (version 3.11.0)
- openpyxl        (version 3.1.5)
- matplotlib      (version 3.9.2)
- plotly          (version 5.24.1)

- PASTIS (install latest version from github)



## Required data components:
- Hi-C contact matrix       (program is compatible with .mcool files)
    - Provides contact counts to be turned into 3D coordinates
- CRISPR screen dataset     (program is compatible with .xlsx files)
    - Provides list of genes that have been screened and which genes are hits (given experiment parameters)
- Refseq data               (program is compatible with .txt files)
    - Provides description of each gene (with coordinates) to connect geneID into chromosomal position



## Project data components: (example files/datasets used in this project)
- Hi-C contact matrix       (file name: WTCI.10kb.mcool)
- CRISPR screen dataset     (file name: NIHMS2124740-supplement-3.xlsx)
- Refseq data               (file name: MANE.GRCh38.v1.5.summary.txt)



## Setup and usage guide:
 1. It is best to first set up a virtual environment for your project to install all dependencies of specific versions.
 2. Install all tools, datasets, and dependencies (use this README's required dependencies and reference sections to find and download dependencies of specific versions and dataset files from their original sources).
 3. Edit file paths in 3D-visualization.py where necessary.
 4. Make sure to use pre-plotted genome coordinates from Hi-C data file provided in this repository (in PASTIS output folder: (pastis_out_genome_<resolution>))
 5. Run!



## References:
[1] J. Sun, I. S. Atiş, S. L. L. Empke, M. K. Khokha, and D. K. Breslow, "A microscopy-based CRISPR screening platform enables organellar functional genomics and illuminates ciliary biology," Dev. Cell, vol. 61, no. 3, pp. 687–705.e9, 2025, doi: 10.1016/j.devcel.2025.10.015. Table S1, "CRISPR screen results, related to Figures 1–4" (NIHMS2124740-supplement-3.xlsx). [Online]. Available: https://pmc.ncbi.nlm.nih.gov/articles/PMC12662653/

[2] H. Lee, I.-M. Gkotinakou, M. S. Lawrence, and I. Sanidas, "RB is a cell cycle-regulated repressor of cohesin-dependent loop formation," BioStudies, EMBL-EBI, accession S-BSST1221, Nov. 1, 2023. File: WTCI.10kb.mcool (1.50 GB). License: CC0. [Online]. Available: https://www.ebi.ac.uk/biostudies/studies/S-BSST1221. Accessed: Nov. 18, 2026.

[3] National Center for Biotechnology Information and EMBL-EBI, "MANE.GRCh38.v1.5.summary.txt," Matched Annotation from NCBI and EMBL-EBI (MANE), release 1.5, GRCh38. [Online]. Available: https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/. Accessed: Nov. 18, 2026.

[4] J. Morales et al., "A joint NCBI and EMBL-EBI transcript set for clinical genomics and research," Nature, vol. 604, no. 7905, pp. 310–315, Apr. 2022.

[5] hiclib, "PASTIS: Poisson-based algorithm for stable inference of DNA structure," version 0.5.0. [Online]. Available: https://hiclib.github.io/pastis/. Accessed: Nov. 18, 2026.

[6] N. Varoquaux, F. Ay, W. S. Noble, and J.-P. Vert, "A statistical approach for inferring the 3D structure of the genome," Bioinformatics, vol. 30, no. 12, pp. i26–i33, 2014.

[7] A. G. Cauer, G. Yardimci, J.-P. Vert, N. Varoquaux, and W. S. Noble, "Inferring diploid 3D chromatin structures from Hi-C data," WABI 2019, LIPIcs vol. 143, pp. 11:1–11:13.

[8] O. Shalem, N. E. Sanjana, and F. Zhang, "High-throughput functional genomics using CRISPR–Cas9," Nat. Rev. Genet., vol. 16, no. 5, pp. 299–311, May 2015, doi: 10.1038/nrg3899.

[9] B. R. Lajoie, J. Dekker, and N. Kaplan, "The Hitchhiker's guide to Hi-C analysis: Practical guidelines," Methods, vol. 72, pp. 65–75, Jan. 2015, doi: 10.1016/j.ymeth.2014.10.031.

### PASTIS CITATION:
@InProceedings{cauer:inferring,
  author =  {A. G. Cauer and G. Yardimci and J.-P. Vert and N. Varoquaux and W. S. Noble},
  title = {Inferring Diploid {3D} Chromatin Structures from {Hi-C} Data},
  booktitle = {19th International Workshop on Algorithms in Bioinformatics (WABI 2019)},
  pages = {11:1--11:13},
  series =  {Leibniz International Proceedings in Informatics (LIPIcs)},
  ISBN =  {978-3-95977-123-8},
  ISSN =  {1868-8969},
  year =  {2019},
  volume =  {143},
  editor =  {Katharina T. Huber and Dan Gusfield},
  publisher = {Schloss Dagstuhl--Leibniz-Zentrum fuer Informatik},
  address = {Dagstuhl, Germany},
  URL =   {http://drops.dagstuhl.de/opus/volltexte/2019/11041},
  URN =   {urn:nbn:de:0030-drops-110418},
  doi =   {10.4230/LIPIcs.WABI.2019.11},
  annote =  {Keywords: Genome 3D architecture, chromatin structure, Hi-C, 3D modeling}
}

@article{Varoquaux15062014,
  author = {Varoquaux, Nelle and Ay, Ferhat and Noble, William Stafford and
	    Vert, Jean-Philippe},
  title = {A statistical approach for inferring the 3D structure of the genome},
  volume = {30},
  number = {12},
  pages = {i26-i33},
  year = {2014},
  doi = {10.1093/bioinformatics/btu268},
  URL = {http://bioinformatics.oxfordjournals.org/content/30/12/i26.abstract},
  journal = {Bioinformatics}
}



## Licenses and disclaimers:
- Hi-C data [2]: Obtained from EMBL-EBI BioStudies (S-BSST1221), released by depositors under CC0 1.0 (public domain dedication).
- MANE [3], [4]: MANE is a joint NCBI/EMBL-EBI public annotation release.

### PASTIS BSD license:
    - Copyright (c) 2014 the Pastis authors.
    - All rights reserved.

    - Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

    a. Redistributions of source code must retain the above copyright notice,
     this list of conditions and the following disclaimer.
    b. Redistributions in binary form must reproduce the above copyright
     notice, this list of conditions and the following disclaimer in the
     documentation and/or other materials provided with the distribution.
    c. Neither the name of the Pastis Developers  nor the names of
     its contributors may be used to endorse or promote products
     derived from this software without specific prior written
     permission.

    - THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
      AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
      IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
      ARE DISCLAIMED. IN NO EVENT SHALL THE REGENTS OR CONTRIBUTORS BE LIABLE FOR
      ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
      DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
      SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
      CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
      LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
      OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
      DAMAGE.



Third-party source modifications:
- This project's environment contains one type of local modification to PASTIS, made for compatibility with pandas 2.x (pandas removed the squeeze argument of read_csv):
- Change: removed squeeze=True from pd.read_csv(...) and appended .squeeze("columns") to the result where applicable/referenced. Behavior is unchanged.

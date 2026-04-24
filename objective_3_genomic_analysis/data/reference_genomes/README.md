# Reference Genomes

Reference genome files (*.fa, *.fasta) are excluded from this repository due to size.

## Sources

| Species | Strain | Database | Accession | URL |
|---------|--------|----------|-----------|-----|
| *C. parapsilosis* | CDC317 | NCBI | GCA_000182765.2 | https://www.ncbi.nlm.nih.gov/assembly/GCA_000182765.2 |
| *C. sake* | CBS 159 | NCBI/MYCOCOSM | TBD | TBD |
| *C. railenensis* | — | NCBI | TBD | TBD |
| *C. boleticola* | — | NCBI | TBD | TBD |

## Download Script

```bash
# C. parapsilosis CDC317
wget -q "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/182/765/GCA_000182765.2_ASM18276v2/GCA_000182765.2_ASM18276v2_genomic.fna.gz" \
     -O C_parapsilosis_CDC317.fa.gz
gunzip C_parapsilosis_CDC317.fa.gz
bwa index C_parapsilosis_CDC317.fa
samtools faidx C_parapsilosis_CDC317.fa
```

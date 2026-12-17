"""GC content and DNA-to-protein translation. Install: pip install biopython"""
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction  # Biopython 1.80 or newer


def analyse(dna):
    dna = "".join(dna.split()).upper()  # remove spaces and line breaks
    if not dna or set(dna) - set("ATGCN"):
        raise ValueError("Enter a DNA sequence using only A, T, G, C or N.")

    seq = Seq(dna)
    coding = seq[: len(seq) - len(seq) % 3]  # keep complete codons only

    print(f"Length     : {len(seq)} bp")
    print(f"GC content : {gc_fraction(seq) * 100:.2f}%")
    print(f"Protein    : {coding.translate()}   (* = stop codon)")
    if len(seq) % 3:
        print(f"Note       : {len(seq) % 3} extra base(s) at the end were not translated.")


if __name__ == "__main__":
    try:
        analyse(input("DNA sequence: "))
    except ValueError as error:
        print(error)

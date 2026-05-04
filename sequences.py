import numpy as np
import matplotlib.pyplot as plt

class Sequence:
    def __init__(self, name, sequence):
        self.name = name
        self.sequence = sequence.upper()   # vždy uložíme velkými písmeny

    def length(self):
        return len(self.sequence)

    def __str__(self):
        return f"[{self.name}] délka={self.length()} nt, začátek: {self.sequence[:8]}..."

class DNASequence(Sequence):
    def __init__(self, name, sequence):
        super().__init__(name, sequence)
        self.name = name
        self.sequence = sequence

    def gc_content(self):
        gc = self.sequence.count("g") + self.sequence.count("c") + self.sequence.count("G") + self.sequence.count("C")
        return round(gc / len(self.sequence), 2)

    def base_counts(self):
        result = {}
        result["A"] = self.sequence.count("a") + self.sequence.count("A")
        result["C"] = self.sequence.count("c") + self.sequence.count("C")
        result["G"] = self.sequence.count("g") + self.sequence.count("G")
        result["T"] = self.sequence.count("t") + self.sequence.count("T")
        return result

    def plot_composition(self):
        counts = self.base_counts()
        bases = ["A", "C", "G", "T"]
        values = [counts[b] for b in bases]
        colors = ["tab:green", "tab:blue", "tab:orange", "tab:red"]

        plt.figure(figsize=(5, 3))
        plt.bar(bases, values, color=colors, edgecolor="black")
        plt.title(f"Složení bází: {self.name}")
        plt.ylabel("Počet")
        plt.tight_layout()
        plt.show()

    def is_valid(self):
        seque = self.sequence
        validity = True
        normal = "aAcCgGtT"
        for nk in seque:
            if nk in normal:
                continue
            else:
                validity = False
                break
        return validity

    def to_rna(self):
        return RNASequence(self.name, self.sequence.replace("T", "U"))

class RNASequence(Sequence):
    def __init__(self, name, sequence):
        super().__init__(name, sequence)
        self.name = name
        self.sequence = sequence

    def is_valid(self):
        return set(self.sequence) <= {"A", "C", "G", "U"}

    def codons(self):
        codons_list = []
        i = 0
        for i in range(0, len(self.sequence) - 2, 3):
            codons_list.append(self.sequence[i:i+3])
        return codons_list

    def find_start_codon(self):
        sekv = self.sequence
        return (sekv.find("AUG"))

"""
seq1 = DNASequence("testovací 1", "acgtgtgcatgcatgcatgcatgcatcg")
print(f"Délka: {seq1.length()}, GC content: {seq1.gc_content()}, Počet bazí: {seq1.base_counts()}")
seq1.plot_composition()

seq2 = DNASequence("testovací 2", "tgcccccggggcgcgcgtgaagcgcatacgc")
print(f"Délka: {seq2.length()}, GC content: {seq2.gc_content()}, Počet bazí: {seq2.base_counts()}")

seq3 = DNASequence("testovací 3", "aatttgcgctatatatagcgcatatatcgcgcgatatatttgtgtca")
print(f"Délka: {seq3.length()}, GC content: {seq3.gc_content()}, Počet bazí: {seq3.base_counts()}")

dna1 = DNASequence("platná",   "ACGCTAGCTAGC")
dna2 = DNASequence("neplatná", "ACGCNTAGCTAGC")   # N = neznámá báze

print(dna1.is_valid())   # True
print(dna2.is_valid())   # False
"""
"""
print(
RNASequence("správná",   "ACGUACGU").is_valid(),   # True
RNASequence("s thyminem","ACGTACGU").is_valid()   # False — T v RNA být nemá
)

rna = RNASequence("mini", "AUGGCUUAA")
print(rna.codons())   # ["AUG", "GCU", "UAA"]
print(rna.find_start_codon())

rna2 = RNASequence("zbytek", "AUGGCUUA")
print(rna2.codons())  # ["AUG", "GCU"]   — poslední dvě písmena netvoří celý kodon
"""

dna = DNASequence("gen_01", "GUGUGCACACGUACGUACGAUG")

print(f"{dna.base_counts()}\n")

rna = dna.to_rna()
print(rna)                          # __str__ zděděné ze Sequence
print(rna.is_valid())               # True
print(rna.find_start_codon())       # pozice prvního AUG
print(rna.codons())                 # seznam kodonů




# -*- coding: utf-8 -*-
"""
Created on Tue May  5 17:11:18 2026

@author: abhay
"""

filename = "brca1.fasta"

file = open(filename, "r")

dna = ""

for line in file:
    if line.startswith(">"):
        continue
    dna = dna + line.strip() 

file.close()

dna = dna.upper()
dna = dna.replace(" ", "") #Removes all spaces from DNA
print("========================================================================")
print("DNA Sequence Loaded:")
print(dna[:100])   # first 100 bases only
from Bio import SeqIO

file_path = "C:/Users/abhay/Desktop/pythonforb/brca1.fasta"
print("========================================================================")
for record in SeqIO.parse(file_path, "fasta"):
    print("Sequence ID:", record.id)
    print("Length:", len(record.seq))
    print("First 100 bases:", record.seq[:100])
print("========================================================================")
# ----- DNA ANALYSIS -----
print("----- DNA ANALYSIS -----")

# Length
length = len(dna)
print("Length:", length)

# Base counters
A = 0
T = 0
G = 0
C = 0

# Loop through DNA
for base in dna:
    if base == "A":
        A = A + 1
    elif base == "T":
        T = T + 1
    elif base == "G":
        G = G + 1
    elif base == "C":
        C = C + 1

# Print counts
print("A:", A, "T:", T, "G:", G, "C:", C)

# GC Content
gc = G + C
gc_content = (gc / length) * 100

print("GC Content:", gc_content)
print("========================================================================")
# ----- REVERSE COMPLEMENT -----

print("----- REVERSE COMPLEMENT -----")
print("")
# Step 1: Complement
complement = ""

for base in dna:
    if base == "A":
        complement = complement + "T"
    elif base == "T":
        complement = complement + "A"
    elif base == "G":
        complement = complement + "C"
    elif base == "C":
        complement = complement + "G"

print("Complement:", complement)
print("")
# Step 2: Reverse
reverse_complement = complement[::-1]

print("Reverse Complement:", reverse_complement)
print("========================================================================")
# ----- TRANSLATION -----

print("----- TRANSLATION -----")
print("")
# Step 1: DNA → RNA
rna = dna.replace("T", "U")

print("RNA:", rna[:60])   # preview
print("")
# Step 2: FULL CODON TABLE
codon_table = {

    # Phenylalanine
    "UUU": "F", "UUC": "F",

    # Leucine
    "UUA": "L", "UUG": "L",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",

    # Isoleucine
    "AUU": "I", "AUC": "I", "AUA": "I",

    # Methionine (Start)
    "AUG": "M",

    # Valine
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",

    # Serine
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "AGU": "S", "AGC": "S",

    # Proline
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",

    # Threonine
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",

    # Alanine
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",

    # Tyrosine
    "UAU": "Y", "UAC": "Y",

    # Histidine
    "CAU": "H", "CAC": "H",

    # Glutamine
    "CAA": "Q", "CAG": "Q",

    # Asparagine
    "AAU": "N", "AAC": "N",

    # Lysine
    "AAA": "K", "AAG": "K",

    # Aspartic Acid
    "GAU": "D", "GAC": "D",

    # Glutamic Acid
    "GAA": "E", "GAG": "E",

    # Cysteine
    "UGU": "C", "UGC": "C",

    # Tryptophan
    "UGG": "W",

    # Arginine
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGA": "R", "AGG": "R",

    # Glycine
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",

    # STOP codons
    "UAA": "STOP", "UAG": "STOP", "UGA": "STOP"
}

# Step 3: Translation
protein = ""

for i in range(0, len(rna), 3):
    codon = rna[i:i+3]

    if len(codon) < 3:
        break

    if codon in codon_table:
        amino_acid = codon_table[codon]

        if amino_acid == "STOP":
            break

        protein = protein + amino_acid
    else:
        protein = protein + "X"

print("Protein:", protein)
print("========================================================================")
# ----- TRANSLATION -----

# ----- MOTIF FINDER -----

print("----- MOTIF FINDER -----")
print("")
motif = input("Enter motif: ")
motif = motif.upper()

positions = []

# Loop through DNA
for i in range(len(dna) - len(motif) + 1):
    if dna[i:i+len(motif)] == motif:
        positions.append(i)

# Output
print("Motif found", len(positions), "times")
print("Positions:", positions)
print("========================================================================")
# ----- MUTATION DETECTION -----
print("")
print("----- MUTATION DETECTION -----")

dna2 = input("Enter second DNA sequence: ")
dna2 = dna2.upper()
dna2 = dna2.replace(" ", "")

mutations = []

# Check minimum length (to avoid error)
min_length = len(dna)
if len(dna2) < min_length:
    min_length = len(dna2)

# Compare sequences
for i in range(min_length):
    if dna[i] != dna2[i]:
        mutations.append((i, dna[i], dna2[i]))

# Output
print("Total mutations:", len(mutations))

for m in mutations:
    print("Position:", m[0], "|", m[1], "→", m[2])
    
# ----- SAVE RESULTS -----

with open("C:/Users/abhay/Desktop/pythonforb/result.txt", "w") as file:

    file.write("----- DNA ANALYSIS -----\n")
    file.write("Length: " + str(length) + "\n")
    file.write("A: " + str(A) + " T: " + str(T) + " G: " + str(G) + " C: " + str(C) + "\n")
    file.write("GC Content: " + str(gc_content) + "\n\n")

    file.write("----- REVERSE COMPLEMENT -----\n")
    file.write(reverse_complement + "\n\n")

    file.write("----- TRANSLATION -----\n")
    file.write("Protein: " + protein + "\n\n")

    file.write("----- MOTIF FINDER -----\n")
    file.write("Motif positions: " + str(positions) + "\n\n")

    file.write("----- MUTATION DETECTION -----\n")
    file.write("Total mutations: " + str(len(mutations)) + "\n")

    for m in mutations:
        file.write("Position: " + str(m[0]) + " | " + m[1] + " → " + m[2] + "\n")

print("Results saved to file successfully!")
print("========================================================================")

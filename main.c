#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#define MAX_SEQ_LEN 1000

//  DNA Validation
int is_valid_dna(const char *seq) {
    for (int i = 0; seq[i] != '\0'; i++) {
        char c = toupper(seq[i]);
        if (c != 'A' && c != 'T' && c != 'G' && c != 'C') {
            return 0;
        }
    }
    return 1;
}

//  GC Content 
double calculate_gc_content(const char *seq) {
    int gc = 0, total = 0;
    for (int i = 0; seq[i] != '\0'; i++) {
        char c = toupper(seq[i]);
        if (c == 'G' || c == 'C') gc++;
        total++;
    }
    return total > 0 ? (gc * 100.0 / total) : 0.0;
}

//  Reverse Complement Palindrome 
char complement(char base) {
    switch (toupper(base)) {
        case 'A': return 'T';
        case 'T': return 'A';
        case 'G': return 'C';
        case 'C': return 'G';
        default: return 'N';
    }
}
int is_reverse_complement_palindrome(const char *seq) {
    int len = strlen(seq);
    for (int i = 0; i < len; i++) {
        if (toupper(seq[i]) != complement(seq[len - 1 - i])) {
            return 0;
        }
    }
    return 1;
}

//  Hamming Distance 
int hamming_distance(const char *seq1, const char *seq2) {
    if (strlen(seq1) != strlen(seq2)) return -1;
    int diff = 0;
    for (int i = 0; seq1[i] != '\0'; i++) {
        if (toupper(seq1[i]) != toupper(seq2[i])) diff++;
    }
    return diff;
}

//  ORF Detection
void find_orf(const char *seq) {
    int len = strlen(seq);
    for (int i = 0; i < len - 2; i++) {
        if (toupper(seq[i])=='A' && toupper(seq[i+1])=='T' && toupper(seq[i+2])=='G') {
            printf("Start codon found at position %d\n", i+1);
            for (int j = i; j < len-2; j+=3) {
                char codon[4] = {toupper(seq[j]), toupper(seq[j+1]), toupper(seq[j+2]), '\0'};
                if (strcmp(codon,"TAA")==0 || strcmp(codon,"TAG")==0 || strcmp(codon,"TGA")==0) {
                    printf("Stop codon at position %d\n", j+1);
                    printf("ORF length: %d bases\n", j+3 - i);
                    return;
                }
            }
        }
    }
    printf("No complete ORF found.\n");
}

//  Translation 
char translate_codon(const char *codon) {
    if (strcmp(codon,"ATG")==0) return 'M'; // Methionine
    if (strcmp(codon,"GCT")==0) return 'A'; // Alanine
    if (strcmp(codon,"GGT")==0) return 'G'; // Glycine
    if (strcmp(codon,"TTT")==0) return 'F'; // Phenylalanine
    if (strcmp(codon,"TAA")==0 || strcmp(codon,"TAG")==0 || strcmp(codon,"TGA")==0) return '*'; // Stop
    return 'X'; // Unknown
}
void translate_sequence(const char *seq) {
    int len = strlen(seq);
    printf("Protein: ");
    for (int i = 0; i < len-2; i+=3) {
        char codon[4] = {toupper(seq[i]), toupper(seq[i+1]), toupper(seq[i+2]), '\0'};
        char aa = translate_codon(codon);
        if (aa == '*') { printf("* (stop)\n"); return; }
        printf("%c", aa);
    }
    printf("\n");
}

//  Info Mode 
void explain(const char *topic) {
    if (strcmp(topic,"gc")==0) {
        printf("GC Content: Percentage of G and C bases. High GC = more stable DNA.\n");
    } else if (strcmp(topic,"hamming")==0) {
        printf("Hamming Distance: Counts mismatches between equal-length sequences. Models point mutations.\n");
    } else if (strcmp(topic,"palindrome")==0) {
        printf("DNA Palindrome: Sequence equals its reverse complement. Restriction enzymes recognize these sites.\n");
    } else if (strcmp(topic,"orf")==0) {
        printf("Open Reading Frame (ORF): DNA stretch starting with ATG and ending with a stop codon.\n");
    } else if (strcmp(topic,"translation")==0) {
        printf("Translation: DNA codons are read in triplets to produce amino acids (proteins).\n");
    } else {
        printf("Unknown topic. Try: gc, hamming, palindrome, orf, translation.\n");
    }
}

//  File Mode 
void compare_sequences_in_file(const char *filename) {
    FILE *fp = fopen(filename, "r");
    if (!fp) { printf("Error opening %s\n", filename); return; }

    char seqs[50][MAX_SEQ_LEN+1];
    int count = 0;

    while (fgets(seqs[count], sizeof(seqs[count]), fp) && count < 50) {
        seqs[count][strcspn(seqs[count], "\n")] = '\0';
        if (is_valid_dna(seqs[count])) count++;
    }
    fclose(fp);

    for (int i = 0; i < count; i++) {
        for (int j = i+1; j < count; j++) {
            int hd = hamming_distance(seqs[i], seqs[j]);
            if (hd >= 0) {
                int len = strlen(seqs[i]);
                double similarity = 100.0 * (len - hd) / len;
                printf("Seq%d vs Seq%d: %d mismatches (%.1f%% similarity)\n",
                       i+1, j+1, hd, similarity);
            } else {
                printf("Seq%d vs Seq%d: different lengths, skipped\n", i+1, j+1);
            }
        }
    }
}

// Main 
int main() {
    char mode[20];
    printf("Choose mode: info / dna / file: ");
    scanf("%s", mode);

    if (strcmp(mode,"info")==0) {
        char topic[20];
        printf("Enter topic (gc, hamming, palindrome, orf, translation): ");
        scanf("%s", topic);
        explain(topic);

    } else if (strcmp(mode,"dna")==0) {
        char seq1[MAX_SEQ_LEN+1], seq2[MAX_SEQ_LEN+1];
        printf("Enter DNA sequence 1: ");
        scanf("%1000s", seq1);
        if (!is_valid_dna(seq1)) { printf("Invalid DNA sequence!\n"); return 1; }

        printf("GC Content: %.2f%%\n", calculate_gc_content(seq1));
        printf("Palindrome: %s\n", is_reverse_complement_palindrome(seq1) ? "YES" : "NO");
        find_orf(seq1);
        translate_sequence(seq1);

        printf("Enter DNA sequence 2 (optional, for comparison): ");
        scanf("%1000s", seq2);
        if (is_valid_dna(seq2)) {
            int hd = hamming_distance(seq1, seq2);
            if (hd >= 0) {
                printf("Hamming Distance: %d mismatches\n", hd);
            } else {
                printf("Sequences are different lengths, cannot compute Hamming distance.\n");
            }
        }

    } else if (strcmp(mode,"file")==0) {
        char filename[100];
        printf("Enter filename containing DNA sequences: ");
        scanf("%s", filename);
        compare_sequences_in_file(filename);
    }

    return 0;
}

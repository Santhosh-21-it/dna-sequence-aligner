/*
 * DNA Sequence Alignment & Mutation Detector
 * ------------------------------------------
 * 1. Reads two FASTA nucleotide sequences (A, T, G, C) from files.
 * 2. Finds the longest common conserved motif (longest common substring).
 * 3. Computes the global alignment score using dynamic programming
 *    (Needleman-Wunsch algorithm).
 * 4. Detects point mutations (substitutions, insertions, deletions)
 *    from the alignment.
 * 5. Prints the report on screen and saves it to an output file.
 *
 * Usage:   ./dna_aligner [file1.fasta] [file2.fasta] [output.txt]
 * Default: seq1.fasta seq2.fasta output.txt
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

/* ---------- Symbolic constants (scoring scheme) ---------- */
#define MATCH     1      /* score when two letters are equal       */
#define MISMATCH -1      /* score when two letters differ          */
#define GAP      -2      /* score for a gap (insertion / deletion) */
#define LINE_SIZE 1024   /* size of the line buffer for fgets      */
#define BLOCK     60     /* alignment letters printed per row      */

/* ---------- Macro: maximum of three numbers ---------- */
#define MAX3(a, b, c) (((a) > (b)) ? (((a) > (c)) ? (a) : (c)) \
                                   : (((b) > (c)) ? (b) : (c)))

/* ---------- Enumeration: kinds of mutation ---------- */
typedef enum { SUBSTITUTION, INSERTION, DELETION } MutType;

/* ---------- Structure: one detected mutation ---------- */
typedef struct {
    MutType type;   /* substitution, insertion or deletion              */
    int pos1;       /* position in sequence 1 (1-based)                 */
    int pos2;       /* position in sequence 2 (1-based)                 */
    char base1;     /* letter in sequence 1 ('-' if none)               */
    char base2;     /* letter in sequence 2 ('-' if none)               */
} Mutation;

/* ======================================================================
 * readFasta: reads a FASTA file and returns the DNA as a string.
 *  - Lines starting with '>' are labels and are skipped.
 *  - Only the letters A, T, G, C are kept (lower case is converted).
 *  - Memory grows automatically, so any length of sequence works.
 * Returns NULL if the file cannot be opened.
 * The caller must free() the returned string.
 * ====================================================================== */
char *readFasta(const char *filename)
{
    FILE *fp = fopen(filename, "r");
    if (fp == NULL) {
        printf("Error: cannot open file '%s'\n", filename);
        return NULL;
    }

    size_t cap = 1024, len = 0;
    char *seq = (char *)malloc(cap);
    if (seq == NULL) {
        fclose(fp);
        return NULL;
    }

    char line[LINE_SIZE];
    while (fgets(line, LINE_SIZE, fp) != NULL) {
        if (line[0] == '>')              /* label line: skip it */
            continue;

        for (int i = 0; line[i] != '\0'; i++) {
            char c = (char)toupper((unsigned char)line[i]);
            if (c == 'A' || c == 'T' || c == 'G' || c == 'C') {
                if (len + 1 >= cap) {    /* array full: double its size */
                    cap *= 2;
                    char *tmp = (char *)realloc(seq, cap);
                    if (tmp == NULL) {
                        free(seq);
                        fclose(fp);
                        return NULL;
                    }
                    seq = tmp;
                }
                seq[len++] = c;
            }
        }
    }
    seq[len] = '\0';
    fclose(fp);
    return seq;
}

/* ======================================================================
 * findMotif: longest common substring of s1 and s2.
 * Idea: curr[j] = length of the common run that ENDS at s1[i-1], s2[j-1].
 *   - if letters match:  curr[j] = prev[j-1] + 1
 *   - otherwise:         curr[j] = 0
 * The biggest value seen is the longest motif.
 * Results go back through pointers (call by reference).
 * ====================================================================== */
void findMotif(const char *s1, const char *s2,
               int *bestLen, int *start1, int *start2)
{
    int n = (int)strlen(s1);
    int m = (int)strlen(s2);
    int *prev = (int *)calloc(m + 1, sizeof(int));
    int *curr = (int *)calloc(m + 1, sizeof(int));

    *bestLen = 0;
    *start1 = 0;
    *start2 = 0;
    if (prev == NULL || curr == NULL) {
        free(prev);
        free(curr);
        return;
    }

    for (int i = 1; i <= n; i++) {
        curr[0] = 0;
        for (int j = 1; j <= m; j++) {
            if (s1[i - 1] == s2[j - 1])
                curr[j] = prev[j - 1] + 1;
            else
                curr[j] = 0;

            if (curr[j] > *bestLen) {        /* new best motif found */
                *bestLen = curr[j];
                *start1 = i - curr[j];       /* 0-based start in s1  */
                *start2 = j - curr[j];       /* 0-based start in s2  */
            }
        }
        int *tmp = prev;                     /* current row becomes previous */
        prev = curr;
        curr = tmp;
    }
    free(prev);
    free(curr);
}

/* ======================================================================
 * alignSequences: global alignment (Needleman-Wunsch).
 * dp[i][j] = best score for aligning the first i letters of s1
 *            with the first j letters of s2.
 *   dp[i][j] = max( dp[i-1][j-1] + (match ? MATCH : MISMATCH),
 *                   dp[i-1][j]   + GAP,     (gap in s2 -> deletion)
 *                   dp[i][j-1]   + GAP )    (gap in s1 -> insertion)
 * Then we trace back from dp[n][m] to dp[0][0] to build the alignment.
 * The aligned strings are returned in *al1 and *al2 ('-' marks a gap).
 * Returns the alignment score (or 0 on memory error, with *al1 = NULL).
 * ====================================================================== */
#define IDX(i, j) ((size_t)(i) * (size_t)(m + 1) + (size_t)(j))

int alignSequences(const char *s1, const char *s2, char **al1, char **al2)
{
    int n = (int)strlen(s1);
    int m = (int)strlen(s2);
    *al1 = NULL;
    *al2 = NULL;

    /* The 2D table is stored in one block, allocated dynamically */
    int *dp = (int *)malloc((size_t)(n + 1) * (size_t)(m + 1) * sizeof(int));
    if (dp == NULL) {
        printf("Error: sequences too long, not enough memory for DP table\n");
        return 0;
    }

    /* First row and column: aligning with only gaps */
    for (int i = 0; i <= n; i++) dp[IDX(i, 0)] = i * GAP;
    for (int j = 0; j <= m; j++) dp[IDX(0, j)] = j * GAP;

    /* Fill the rest of the table */
    for (int i = 1; i <= n; i++) {
        for (int j = 1; j <= m; j++) {
            int diag = dp[IDX(i - 1, j - 1)] +
                       ((s1[i - 1] == s2[j - 1]) ? MATCH : MISMATCH);
            int up   = dp[IDX(i - 1, j)] + GAP;
            int left = dp[IDX(i, j - 1)] + GAP;
            dp[IDX(i, j)] = MAX3(diag, up, left);
        }
    }
    int score = dp[IDX(n, m)];

    /* Traceback: walk from the bottom-right corner to the top-left */
    char *r1 = (char *)malloc((size_t)(n + m + 1));
    char *r2 = (char *)malloc((size_t)(n + m + 1));
    if (r1 == NULL || r2 == NULL) {
        free(r1);
        free(r2);
        free(dp);
        return 0;
    }

    int i = n, j = m, k = 0;
    while (i > 0 || j > 0) {
        if (i > 0 && j > 0 &&
            dp[IDX(i, j)] == dp[IDX(i - 1, j - 1)] +
                             ((s1[i - 1] == s2[j - 1]) ? MATCH : MISMATCH)) {
            r1[k] = s1[i - 1];          /* letters aligned together */
            r2[k] = s2[j - 1];
            i--; j--;
        } else if (i > 0 && dp[IDX(i, j)] == dp[IDX(i - 1, j)] + GAP) {
            r1[k] = s1[i - 1];          /* letter in s1, gap in s2  */
            r2[k] = '-';
            i--;
        } else {
            r1[k] = '-';                /* gap in s1, letter in s2  */
            r2[k] = s2[j - 1];
            j--;
        }
        k++;
    }
    r1[k] = '\0';
    r2[k] = '\0';

    /* The traceback built the strings backwards, so reverse them */
    for (int a = 0, b = k - 1; a < b; a++, b--) {
        char t1 = r1[a]; r1[a] = r1[b]; r1[b] = t1;
        char t2 = r2[a]; r2[a] = r2[b]; r2[b] = t2;
    }

    *al1 = r1;
    *al2 = r2;
    free(dp);
    return score;
}

/* ======================================================================
 * detectMutations: scans the aligned strings column by column.
 *   both letters, different -> substitution
 *   '-' in sequence 1       -> insertion (extra letter in sequence 2)
 *   '-' in sequence 2       -> deletion  (letter missing in sequence 2)
 * Returns the number of mutations; the array is stored in *list.
 * ====================================================================== */
int detectMutations(const char *a1, const char *a2, Mutation **list)
{
    int len = (int)strlen(a1);
    *list = (Mutation *)malloc((size_t)(len > 0 ? len : 1) * sizeof(Mutation));
    if (*list == NULL)
        return 0;

    int count = 0;
    int p1 = 0, p2 = 0;      /* letters consumed so far in each sequence */

    for (int k = 0; k < len; k++) {
        if (a1[k] != '-' && a2[k] != '-') {
            p1++; p2++;
            if (a1[k] != a2[k]) {
                (*list)[count].type = SUBSTITUTION;
                (*list)[count].pos1 = p1;
                (*list)[count].pos2 = p2;
                (*list)[count].base1 = a1[k];
                (*list)[count].base2 = a2[k];
                count++;
            }
        } else if (a1[k] == '-') {            /* extra letter in seq 2 */
            p2++;
            (*list)[count].type = INSERTION;
            (*list)[count].pos1 = p1;         /* inserted after this one */
            (*list)[count].pos2 = p2;
            (*list)[count].base1 = '-';
            (*list)[count].base2 = a2[k];
            count++;
        } else {                              /* letter missing in seq 2 */
            p1++;
            (*list)[count].type = DELETION;
            (*list)[count].pos1 = p1;
            (*list)[count].pos2 = p2;         /* deleted after this one  */
            (*list)[count].base1 = a1[k];
            (*list)[count].base2 = '-';
            count++;
        }
    }
    return count;
}

/* ======================================================================
 * printReport: writes the full report to any stream (screen or file).
 * ====================================================================== */
void printReport(FILE *out, const char *s1, const char *s2,
                 int bestLen, int start1, int start2,
                 const char *a1, const char *a2, int score,
                 const Mutation *muts, int mutCount)
{
    int subs = 0, ins = 0, dels = 0, matches = 0;
    int alLen = (int)strlen(a1);

    fprintf(out, "===== DNA Sequence Alignment & Mutation Detector =====\n\n");
    fprintf(out, "Sequence 1 length: %d\n", (int)strlen(s1));
    fprintf(out, "Sequence 2 length: %d\n\n", (int)strlen(s2));

    /* --- longest common motif --- */
    fprintf(out, "--- Longest Common Conserved Motif ---\n");
    if (bestLen > 0) {
        fprintf(out, "Motif  : %.*s\n", bestLen, s1 + start1);
        fprintf(out, "Length : %d\n", bestLen);
        fprintf(out, "Found at position %d in Seq1 and position %d in Seq2\n\n",
                start1 + 1, start2 + 1);
    } else {
        fprintf(out, "No common motif found.\n\n");
    }

    /* --- alignment, printed in blocks so long lines do not wrap --- */
    fprintf(out, "--- Global Alignment (Match=%+d, Mismatch=%+d, Gap=%+d) ---\n",
            MATCH, MISMATCH, GAP);
    for (int start = 0; start < alLen; start += BLOCK) {
        int end = start + BLOCK;
        if (end > alLen) end = alLen;

        fprintf(out, "Seq1: ");
        for (int k = start; k < end; k++) fputc(a1[k], out);
        fprintf(out, "\n      ");
        for (int k = start; k < end; k++)
            fputc((a1[k] == a2[k] && a1[k] != '-') ? '|' : ' ', out);
        fprintf(out, "\nSeq2: ");
        for (int k = start; k < end; k++) fputc(a2[k], out);
        fprintf(out, "\n\n");
    }
    for (int k = 0; k < alLen; k++)
        if (a1[k] == a2[k] && a1[k] != '-') matches++;

    fprintf(out, "Alignment Score: %d\n\n", score);

    /* --- mutations --- */
    fprintf(out, "--- Mutations Detected ---\n");
    if (mutCount == 0)
        fprintf(out, "None. The sequences are identical.\n");

    for (int k = 0; k < mutCount; k++) {
        switch (muts[k].type) {
            case SUBSTITUTION:
                subs++;
                fprintf(out, "%d. Substitution at position %d: %c -> %c\n",
                        k + 1, muts[k].pos1, muts[k].base1, muts[k].base2);
                break;
            case INSERTION:
                ins++;
                fprintf(out, "%d. Insertion in Seq2 at position %d (after Seq1 position %d): %c\n",
                        k + 1, muts[k].pos2, muts[k].pos1, muts[k].base2);
                break;
            case DELETION:
                dels++;
                fprintf(out, "%d. Deletion of Seq1 position %d: %c\n",
                        k + 1, muts[k].pos1, muts[k].base1);
                break;
        }
    }

    fprintf(out, "\nSummary: %d substitution(s), %d insertion(s), %d deletion(s)\n",
            subs, ins, dels);
    if (alLen > 0)
        fprintf(out, "Similarity: %.2f%%\n", 100.0 * matches / alLen);
    fprintf(out, "======================================================\n");
}

/* ======================================================================
 * main: file names come from the command line (or defaults are used).
 * ====================================================================== */
int main(int argc, char *argv[])
{
    const char *file1  = (argc > 1) ? argv[1] : "seq1.fasta";
    const char *file2  = (argc > 2) ? argv[2] : "seq2.fasta";
    const char *outName = (argc > 3) ? argv[3] : "output.txt";

    /* Step 1: read both sequences */
    char *seq1 = readFasta(file1);
    char *seq2 = readFasta(file2);
    if (seq1 == NULL || seq2 == NULL) {
        free(seq1);
        free(seq2);
        return 1;
    }
    if (strlen(seq1) == 0 || strlen(seq2) == 0) {
        printf("Error: a sequence file contains no A/T/G/C letters\n");
        free(seq1);
        free(seq2);
        return 1;
    }

    /* Step 2: longest common motif */
    int bestLen, start1, start2;
    findMotif(seq1, seq2, &bestLen, &start1, &start2);

    /* Step 3: global alignment score */
    char *al1, *al2;
    int score = alignSequences(seq1, seq2, &al1, &al2);
    if (al1 == NULL || al2 == NULL) {
        free(seq1);
        free(seq2);
        return 1;
    }

    /* Step 4: mutations from the alignment */
    Mutation *muts;
    int mutCount = detectMutations(al1, al2, &muts);

    /* Step 5: print on screen and save to a file */
    printReport(stdout, seq1, seq2, bestLen, start1, start2,
                al1, al2, score, muts, mutCount);

    FILE *fout = fopen(outName, "w");
    if (fout != NULL) {
        printReport(fout, seq1, seq2, bestLen, start1, start2,
                    al1, al2, score, muts, mutCount);
        fclose(fout);
        printf("\nReport saved to %s\n", outName);
    } else {
        printf("\nWarning: could not create %s\n", outName);
    }

    /* Release all dynamic memory */
    free(seq1);
    free(seq2);
    free(al1);
    free(al2);
    free(muts);
    return 0;
}

/* Read a gzipped ENA FASTQ and count exact selected barcodes upstream of the
   expected right flank. No reads or ambiguous assignments are emitted. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>
#include <zlib.h>

#define TABLE_SIZE (1u << 18)
#define ANCHOR "TCTAGATGCT"
#define INVALID UINT64_MAX

static struct barcode {
    uint64_t key, count;
    char name[160];
} table[TABLE_SIZE];

static uint64_t encode(const char *bases, int length) {
    uint64_t key = 1;
    for (int i = 0; i < length; i++) {
        int code;
        switch (bases[i]) {
            case 'A': code = 0; break;
            case 'C': code = 1; break;
            case 'G': code = 2; break;
            case 'T': code = 3; break;
            default: return INVALID;
        }
        key = (key << 2) | code;
    }
    return key;
}

static struct barcode *slot(uint64_t key) {
    uint64_t hash = (key ^ (key >> 23)) * UINT64_C(0x9e3779b97f4a7c15);
    unsigned int idx = hash >> 46;
    while (table[idx].key && table[idx].key != key)
        idx = (idx + 1) & (TABLE_SIZE - 1);
    return &table[idx];
}

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    FILE *ref = fopen(argv[1], "r");
    gzFile fastq = gzopen(argv[2], "rb");
    if (!ref || !fastq) return 1;
    gzbuffer(fastq, 1 << 20);
    char label[160], sequence[2048], line[2048];
    unsigned int loaded = 0;
    while (fgets(label, sizeof label, ref)) {
        if (label[0] != '>' || !fgets(sequence, sizeof sequence, ref) ||
            ++loaded >= TABLE_SIZE / 2) return 2;
        label[strcspn(label, "\r\n")] = 0;
        int length = (int)strcspn(sequence, "\r\n");
        if (length < 15 || length > 20) return 2;
        uint64_t key = encode(sequence, length);
        if (key == INVALID) return 2;
        struct barcode *entry = slot(key);
        if (entry->key) return 2;
        entry->key = key;
        strcpy(entry->name, label + 1);
    }
    fclose(ref);

    uint64_t total = 0, matched = 0;
    while (gzgets(fastq, line, sizeof line)) {
        if (line[0] != '@' || !gzgets(fastq, sequence, sizeof sequence) ||
            !gzgets(fastq, line, sizeof line) || line[0] != '+' ||
            !gzgets(fastq, line, sizeof line) ||
            strcspn(sequence, "\r\n") != strcspn(line, "\r\n")) return 3;
        total++;
        struct barcode *match = NULL;
        for (char *p = sequence; (p = strstr(p, ANCHOR)); p++) {
            for (int length = 15; length <= 20 && length <= p - sequence; length++) {
                uint64_t key = encode(p - length, length);
                if (key == INVALID) continue;
                struct barcode *entry = slot(key);
                if (!entry->key) continue;
                if (match && match != entry) goto ambiguous;
                match = entry;
            }
        }
        if (match) {
            match->count++;
            matched++;
        }
        ambiguous: ;
    }
    if (gzclose(fastq) != Z_OK || !total || !matched) return 3;
    printf("#reads\t%" PRIu64 "\t%" PRIu64 "\n", total, matched);
    for (unsigned int i = 0; i < TABLE_SIZE; i++)
        if (table[i].key && table[i].count)
            printf("%s\t%" PRIu64 "\n", table[i].name, table[i].count);
    return ferror(stdout) ? 4 : 0;
}

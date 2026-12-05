#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "htslib/sam.h"

static int fail_parser_allocation;
static int fault_hits;

void *sam_parser_test_calloc(size_t count, size_t size, const char *function)
{
    if (count == 1 && strcmp(function, "sam_parse_worker") == 0 &&
        fail_parser_allocation) {
        fail_parser_allocation = 0;
        fault_hits++;
        errno = ENOMEM;
        return NULL;
    }
    return calloc(count, size);
}

static int check(const char *path, int fault)
{
    htsFile *fp = hts_open(path, "r");
    if (!fp || hts_set_threads(fp, 2) < 0) return -1;

    sam_hdr_t *header = sam_hdr_read(fp);
    bam1_t *record = bam_init1();
    if (!header || !record) return -1;

    fail_parser_allocation = fault;
    errno = 0;
    int first = sam_read1(fp, header, record);
    int read_errno = errno;
    int valid = first >= 0 &&
        strcmp(bam_get_qname(record), "SRR065390.14978392") == 0 &&
        record->core.flag == 16 && record->core.tid == 0 &&
        record->core.pos == 1 && record->core.l_qseq == 100;
    int eof = valid ? sam_read1(fp, header, record) : 0;
    errno = 0;
    int closed = hts_close(fp);
    int close_errno = errno;
    bam_destroy1(record);
    sam_hdr_destroy(header);

    int passed = fault
        ? fault_hits == 1 && first == -2 && read_errno == ENOMEM &&
          closed < 0 && close_errno == ENOMEM
        : fault_hits == 0 && valid && eof == -1 && closed == 0;
    if (!passed)
        fprintf(stderr, "parser fault=%d hits=%d first=%d read_errno=%d valid=%d eof=%d close=%d close_errno=%d\n",
                fault, fault_hits, first, read_errno, valid, eof, closed, close_errno);
    return passed ? 0 : -1;
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    if (check(argv[1], 0) < 0) return 1;
    if (check(argv[1], 1) < 0) return 1;
    return 0;
}

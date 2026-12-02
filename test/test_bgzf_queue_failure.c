/* test/test_bgzf_queue_failure.c -- threaded BGZF index regression test

   Copyright (C) 2026 Alexander Ivantchev

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
 */

/* A private bgzf.o redirects allocation and dispatch to the one-shot hooks
 * below; the production library contains no test fault hook. */
#include <config.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../cram/pooled_alloc.h"
#include "../htslib/bgzf.h"
#include "../htslib/sam.h"
#include "../htslib/thread_pool.h"

enum { NO_FAULT, FAIL_ALLOC, FAIL_DISPATCH };
static int fault;

void *bgzf_test_pool_alloc(pool_alloc_t *p)
{
    if (fault == FAIL_ALLOC) {
        fault = NO_FAULT;
        errno = ENOMEM;
        return NULL;
    }
    return pool_alloc(p);
}

int bgzf_test_dispatch3(hts_tpool *p, hts_tpool_process *q,
                        void *(*exec_func)(void *), void *arg,
                        void (*job_cleanup)(void *),
                        void (*result_cleanup)(void *), int nonblock)
{
    if (fault == FAIL_DISPATCH) {
        fault = NO_FAULT;
        errno = ENOMEM;
        return -1;
    }
    return hts_tpool_dispatch3(p, q, exec_func, arg, job_cleanup,
                               result_cleanup, nonblock);
}

static int run_case(const char *path, int failure)
{
    samFile *out = NULL, *in = NULL;
    sam_hdr_t *hdr = NULL, *read_hdr = NULL;
    bam1_t *rec = NULL;
    hts_idx_t *idx = NULL;
    hts_itr_t *itr = NULL;
    kstring_t line = { 0, 0, NULL };
    const char *index_path = "test/test_bgzf_queue_failure.tmp.bam.bai";
    char sam_line[128];
    int i, ret = -1, status = -1, count = 0;
    uint64_t mapped = 0, unmapped = 0;

    hdr = sam_hdr_init();
    rec = bam_init1();
    out = sam_open(path, "wb");
    if (!hdr || !rec || !out
        || sam_hdr_add_line(hdr, "HD", "VN", "1.6", "SO", "coordinate", NULL) < 0
        || sam_hdr_add_line(hdr, "SQ", "SN", "chr1", "LN", "2000000", NULL) < 0
        || bgzf_mt(out->fp.bgzf, 2, 64) < 0
        || sam_hdr_write(out, hdr) < 0
        || sam_idx_init(out, hdr, 0, index_path) < 0) goto done;

    for (i = 0; i < 6; i++) {
        snprintf(sam_line, sizeof sam_line,
                 "r%d\t0\tchr1\t%d\t60\t1M\t*\t0\t0\tA\tI", i, 101 + i * 200000);
        if (kputs(sam_line, &line) < 0 || sam_parse1(&line, hdr, rec) < 0
            || sam_write1(out, hdr, rec) < 0) goto done;
        line.l = 0;
        if (i == 2 && failure != NO_FAULT) {
            fault = failure;
            if (bgzf_flush(out->fp.bgzf) != -1 || fault != NO_FAULT)
                goto done;
        }
        if (bgzf_flush(out->fp.bgzf) < 0) goto done;
    }
    if (sam_idx_save(out) < 0) goto done;
    ret = sam_close(out);
    out = NULL;
    if (ret < 0) goto done;

    in = sam_open(path, "rb");
    if (!in || !(read_hdr = sam_hdr_read(in))) goto done;
    while ((ret = sam_read1(in, read_hdr, rec)) >= 0) count++;
    if (ret != -1 || count != 6) goto done;
    ret = sam_close(in);
    in = NULL;
    if (ret < 0) goto done;
    sam_hdr_destroy(read_hdr);
    read_hdr = NULL;

    in = sam_open(path, "rb");
    if (!in || !(read_hdr = sam_hdr_read(in))) goto done;
    idx = sam_index_load2(in, path, index_path);
    if (!idx || hts_idx_get_stat(idx, 0, &mapped, &unmapped) < 0
        || mapped != 6 || unmapped != 0) goto done;
    for (i = 0; i < 6; i++) {
        itr = sam_itr_queryi(idx, 0, 100 + i * 200000, 101 + i * 200000);
        if (!itr || sam_itr_next(in, itr, rec) < 0
            || rec->core.pos != 100 + i * 200000
            || sam_itr_next(in, itr, rec) != -1) goto done;
        hts_itr_destroy(itr);
        itr = NULL;
    }
    status = 0;

done:
    if (status != 0) fprintf(stderr, "BGZF queue failure case %d failed\n", failure);
    fault = NO_FAULT;
    hts_itr_destroy(itr);
    hts_idx_destroy(idx);
    if (in) sam_close(in);
    if (out) sam_close(out);
    bam_destroy1(rec);
    sam_hdr_destroy(read_hdr);
    sam_hdr_destroy(hdr);
    free(line.s);
    remove(index_path);
    remove(path);
    return status;
}

int main(void)
{
    const char *path = "test/test_bgzf_queue_failure.tmp.bam";
    int ret = 0, i;
    for (i = NO_FAULT; i <= FAIL_DISPATCH; i++)
        if (run_case(path, i) != 0) ret = 1;
    return ret;
}

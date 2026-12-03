/* test/test_sam_idx_retry.c -- on-the-fly SAM index error regression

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
THE SOFTWARE. */

#include <config.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "../htslib/bgzf.h"
#include "../htslib/kstring.h"
#include "../htslib/sam.h"

static int run_case(const char *path, int reject, int retry_after_error)
{
    char index_path[4096];
    if (snprintf(index_path, sizeof index_path, "%s.csi", path)
        >= sizeof index_path) return -1;
    // Remove only this test's own leftovers so a stale CSI cannot pass as
    // the output of the current run or invalidate the failed-save assertion.
    if ((remove(path) < 0 && errno != ENOENT) ||
        (remove(index_path) < 0 && errno != ENOENT)) return -1;

    samFile *out = sam_open(path, "wz");
    sam_hdr_t *h = sam_hdr_init();
    bam1_t *b = bam_init1();
    kstring_t line = {0, 0, NULL};
    int ok = out && h && b;
    if (ok && (sam_hdr_add_line(h, "HD", "VN", "1.6", NULL) < 0 ||
               sam_hdr_add_line(h, "SQ", "SN", "chr1", "LN", "25000000", NULL) < 0 ||
               sam_hdr_write(out, h) < 0 ||
               hts_set_threads(out, 2) < 0 ||
               sam_idx_init(out, h, 14, index_path) < 0 ||
               kputs("record\t0\tchr1\t101\t60\t1M\t*\t0\t0\tA\tI", &line) < 0 ||
               sam_parse1(&line, h, b) < 0)) ok = 0;
    if (ok && reject) b->core.pos = 600000000;
    if (ok && sam_write1(out, h, b) < 0) ok = 0;

    errno = 0;
    int first = ok ? sam_idx_save(out) : -2;
    int first_errno = errno;
    int bgzf_result = ok ? bgzf_flush(out->fp.bgzf) : -2;
    errno = 0;
    int retry = ok && retry_after_error ? sam_idx_save(out) : 0;
    int retry_errno = errno;
    errno = 0;
    int close_result = out ? sam_close(out) : -2;
    int close_errno = errno;
    out = NULL;

    if (reject) {
        if (first >= 0 || first_errno != ERANGE || bgzf_result < 0 ||
            (retry_after_error && (retry >= 0 || retry_errno != ERANGE)) ||
            close_result >= 0 || close_errno != ERANGE ||
            access(index_path, F_OK) == 0) ok = 0;
    } else if (first < 0 || bgzf_result < 0 || retry < 0 ||
               close_result < 0 || access(index_path, F_OK) < 0) ok = 0;

    samFile *in = sam_open(path, "r");
    sam_hdr_t *read_h = in ? sam_hdr_read(in) : NULL;
    bam1_t *read_b = bam_init1();
    if (!in || !read_h || !read_b || sam_read1(in, read_h, read_b) < 0 ||
        read_b->core.pos != (reject ? 600000000 : 100) ||
        sam_read1(in, read_h, read_b) != -1) ok = 0;
    if (in && sam_close(in) < 0) ok = 0;
    sam_hdr_destroy(read_h);
    bam_destroy1(read_b);

    if (!reject) {
        in = sam_open(path, "r");
        read_h = in ? sam_hdr_read(in) : NULL;
        hts_idx_t *idx = read_h ? sam_index_load2(in, path, index_path) : NULL;
        hts_itr_t *itr = idx ? sam_itr_querys(idx, read_h, "chr1:101-101") : NULL;
        read_b = bam_init1();
        if (!itr || !read_b || sam_itr_next(in, itr, read_b) < 0 ||
            read_b->core.pos != 100 || sam_itr_next(in, itr, read_b) != -1)
            ok = 0;
        hts_itr_destroy(itr);
        hts_idx_destroy(idx);
        bam_destroy1(read_b);
        sam_hdr_destroy(read_h);
        if (in && sam_close(in) < 0) ok = 0;
    }

    bam_destroy1(b);
    sam_hdr_destroy(h);
    free(line.s);
    if (remove(index_path) < 0 && errno != ENOENT) ok = 0;
    if (remove(path) < 0 && errno != ENOENT) ok = 0;
    if (!ok) fprintf(stderr, "SAM index %s failed: first=%d/%d retry=%d/%d close=%d/%d bgzf=%d\n",
                     reject ? "rejection" : "control", first, first_errno,
                     retry, retry_errno, close_result, close_errno, bgzf_result);
    return ok ? 0 : -1;
}

int main(void)
{
    if (run_case("test/test_sam_idx_retry.tmp.control.sam.gz", 0, 0) < 0) return 1;
    if (run_case("test/test_sam_idx_retry.tmp.reject.sam.gz", 1, 1) < 0) return 1;
    if (run_case("test/test_sam_idx_retry.tmp.close.sam.gz", 1, 0) < 0) return 1;
    return 0;
}

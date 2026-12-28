/* test/test_bgzf_encode_failure.c -- threaded BGZF compression error test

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

/* A private bgzf.o calls these hooks only in the regression binary. */
#include <config.h>
#include <errno.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <time.h>

#include "../htslib/bgzf.h"
#include "../htslib/hfile.h"
#include "../htslib/hts.h"
#include "../htslib/kstring.h"
#include "../htslib/tbx.h"
#include "../htslib/vcf.h"

enum { BLOCK = 65280, TOTAL = 3 * BLOCK };
static pthread_mutex_t fault_m = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t fault_c = PTHREAD_COND_INITIALIZER;
static int armed, fired, release_fault, vcf_target, writer_shutdown;

void bgzf_test_writer_shutdown(void)
{
    pthread_mutex_lock(&fault_m);
    writer_shutdown = 1;
    pthread_cond_broadcast(&fault_c);
    pthread_mutex_unlock(&fault_m);
}

static int wait_writer_shutdown(void)
{
    struct timeval now;
    struct timespec deadline;
    if (gettimeofday(&now, NULL) != 0) return 0;
    deadline.tv_sec = now.tv_sec + 5;
    deadline.tv_nsec = now.tv_usec * 1000;
    pthread_mutex_lock(&fault_m);
    while (!writer_shutdown) {
        if (pthread_cond_timedwait(&fault_c, &fault_m, &deadline) != 0)
            break;
    }
    int seen = writer_shutdown;
    pthread_mutex_unlock(&fault_m);
    return seen;
}

int bgzf_test_compress(void *dst, size_t *dlen, const void *src,
                       size_t slen, int level)
{
    int fail = 0;
    pthread_mutex_lock(&fault_m);
    if (armed && slen == BLOCK &&
        (vcf_target ? memcmp(src, "chr1\t200000\t", 12) == 0
                    : ((const char *)src)[0] == 'B')) {
        armed = 0;
        fired++;
        while (!release_fault)
            pthread_cond_wait(&fault_c, &fault_m);
        fail = 1;
    }
    pthread_mutex_unlock(&fault_m);
    return fail ? -1 : bgzf_compress(dst, dlen, src, slen, level);
}

static int run_case(const char *prefix, int workers, int inject)
{
    char path[4096], idx_path[4100];
    char expected[TOTAL], actual[TOTAL], middle[BLOCK];
    BGZF *out = NULL, *in = NULL;
    int status = -1, mt = -2, init = -2, first_flush = -2;
    int final_flush = -2, save = -2, close_ret = -2;
    int eof = -2, loaded = -2, seek = -2, hits = -1, errcode = -2;
    ssize_t first_write = -2, later_write = -2, read_len = -2, middle_len = -2;
    size_t total = 0;
    int n;
    const char *phase = "open";

    n = snprintf(path, sizeof path, "%s.%d.%d.bgz", prefix, workers, inject);
    if (n < 0 || (size_t)n >= sizeof path) return -1;
    n = snprintf(idx_path, sizeof idx_path, "%s.gzi", path);
    if (n < 0 || (size_t)n >= sizeof idx_path) return -1;
    memset(expected, 'A', BLOCK);
    memset(expected + BLOCK, 'B', BLOCK);
    memset(expected + 2 * BLOCK, 'C', BLOCK);

    pthread_mutex_lock(&fault_m);
    armed = fired = release_fault = vcf_target = writer_shutdown = 0;
    pthread_mutex_unlock(&fault_m);
    out = bgzf_open(path, "w");
    if (!out) goto done;
    phase = "setup";
    init = bgzf_index_build_init(out);
    mt = bgzf_mt(out, workers, 64);
    if (mt != 0 || init != 0) goto done;
    first_write = bgzf_write(out, expected, BLOCK);
    first_flush = bgzf_flush(out);
    if (first_write != BLOCK || first_flush != 0) goto done;
    // Persist A so the failed close cannot discard this known good prefix.
    if (hflush(out->fp) != 0) goto done;

    phase = "fault";
    if (inject) {
        pthread_mutex_lock(&fault_m);
        armed = 1;
        pthread_mutex_unlock(&fault_m);
    }
    later_write = bgzf_write(out, expected + BLOCK, 2 * BLOCK);
    pthread_mutex_lock(&fault_m);
    release_fault = 1;
    pthread_cond_broadcast(&fault_c);
    pthread_mutex_unlock(&fault_m);
    final_flush = bgzf_flush(out);
    errcode = out->errcode;
    save = bgzf_index_dump(out, path, ".gzi");
    close_ret = bgzf_close(out);
    out = NULL;
    pthread_mutex_lock(&fault_m);
    hits = fired;
    pthread_mutex_unlock(&fault_m);

    if (inject) {
        if (later_write != 2 * BLOCK || hits != 1 || final_flush != -1
            || save != -1 || close_ret != -1
            || !(errcode & BGZF_ERR_ZLIB) || (errcode & BGZF_ERR_IO))
            goto done;
    } else if (later_write != 2 * BLOCK || hits != 0 || final_flush != 0
               || save != 0 || close_ret != 0) goto done;

    phase = "readback";
    in = bgzf_open(path, "r");
    if (!in) goto done;
    eof = bgzf_check_EOF(in);
    while (total < TOTAL) {
        read_len = bgzf_read(in, actual + total, TOTAL - total);
        if (read_len <= 0) break;
        total += read_len;
    }
    int read_close = bgzf_close(in);
    in = NULL;
    if (read_close < 0) goto done;

    if (inject) {
        if (eof != 0 || total != BLOCK || read_len != 0
            || memcmp(actual, expected, BLOCK) != 0) goto done;
    } else {
        if (eof != 1 || total != TOTAL
            || memcmp(actual, expected, TOTAL) != 0) goto done;
        phase = "indexed readback";
        in = bgzf_open(path, "r");
        if (!in) goto done;
        loaded = bgzf_index_load(in, path, ".gzi");
        if (loaded == 0) seek = bgzf_useek(in, BLOCK, SEEK_SET);
        if (seek == 0) middle_len = bgzf_read(in, middle, BLOCK);
        if (loaded != 0 || seek != 0 || middle_len != BLOCK
            || memcmp(middle, expected + BLOCK, BLOCK) != 0) goto done;
    }
    status = 0;

done:
    if (status != 0)
        fprintf(stderr, "BGZF encoder case failed: workers=%d inject=%d phase=%s "
                "mt=%d init=%d writes=%zd,%zd flushes=%d,%d err=%d "
                "save=%d close=%d hits=%d eof=%d bytes=%zu read=%zd\n",
                workers, inject, phase, mt, init, first_write, later_write,
                first_flush, final_flush, errcode, save, close_ret, hits,
                eof, total, read_len);
    if (in && bgzf_close(in) < 0) {
        fprintf(stderr, "BGZF indexed reader close failed\n");
        status = -1;
    }
    if (out) bgzf_close(out);
    if (remove(idx_path) != 0 && errno != ENOENT) {
        perror(idx_path);
        status = -1;
    }
    if (remove(path) != 0 && errno != ENOENT) {
        perror(path);
        status = -1;
    }
    return status;
}

static const int vcf_positions[] = {100, 200000, 300000};
static const char *vcf_ids[] = {"A", "B", "C"};
static const char *vcf_pad_chars[] = {"A", "B", "C"};

static bcf1_t *vcf_record(bcf_hdr_t *hdr, int which, const char *pad)
{
    bcf1_t *rec = bcf_init();
    int32_t depth = 11 * (which + 1);
    int32_t gt[] = {bcf_gt_unphased(0), bcf_gt_unphased(1)};
    int pass = bcf_hdr_id2int(hdr, BCF_DT_ID, "PASS");
    if (!rec) return NULL;
    rec->rid = bcf_hdr_name2id(hdr, "chr1");
    rec->pos = vcf_positions[which] - 1;
    rec->qual = 31 + which;
    if (rec->rid < 0 || pass < 0 ||
        bcf_update_id(hdr, rec, vcf_ids[which]) < 0 ||
        bcf_update_alleles_str(hdr, rec, "A,C") < 0 ||
        bcf_update_filter(hdr, rec, &pass, 1) < 0 ||
        bcf_update_info_int32(hdr, rec, "DP", &depth, 1) < 0 ||
        bcf_update_info_string(hdr, rec, "PAD", pad) < 0 ||
        bcf_update_genotypes(hdr, rec, gt, 2) < 0) {
        bcf_destroy(rec);
        return NULL;
    }
    return rec;
}

static int vcf_line_length(bcf_hdr_t *hdr, bcf1_t *rec)
{
    kstring_t line = {0, 0, NULL};
    int len = vcf_format1(hdr, rec, &line) < 0 ? -1 : (int)line.l;
    free(line.s);
    return len;
}

static int vcf_check_record(bcf_hdr_t *hdr, bcf1_t *rec, int which,
                            int large_pad_len)
{
    char *pad = NULL;
    int32_t *depth = NULL, *gt = NULL;
    int pad_cap = 0, depth_cap = 0, gt_cap = 0;
    int pad_len = which == 0 ? 1 : which == 2 ? large_pad_len + 1 : large_pad_len;
    int ok = 1;
    if (bcf_unpack(rec, BCF_UN_ALL) < 0 ||
        rec->errcode != 0 || rec->n_info != 2 || rec->n_fmt != 1 ||
        rec->n_sample != 1 || rec->d.n_flt != 1 ||
        rec->rid != bcf_hdr_name2id(hdr, "chr1") ||
        rec->pos + 1 != vcf_positions[which] ||
        !rec->d.id || strcmp(rec->d.id, vcf_ids[which]) ||
        rec->n_allele != 2 || !rec->d.allele ||
        !rec->d.allele[0] || !rec->d.allele[1] ||
        strcmp(rec->d.allele[0], "A") || strcmp(rec->d.allele[1], "C") ||
        rec->qual != 31 + which || bcf_has_filter(hdr, rec, "PASS") != 1 ||
        bcf_hdr_nsamples(hdr) != 1) ok = 0;
    if (ok && (bcf_get_info_int32(hdr, rec, "DP", &depth, &depth_cap) != 1 ||
               !depth || depth[0] != 11 * (which + 1) ||
               bcf_get_genotypes(hdr, rec, &gt, &gt_cap) != 2 || !gt ||
               gt[0] != bcf_gt_unphased(0) ||
               gt[1] != bcf_gt_unphased(1) ||
               bcf_get_info_string(hdr, rec, "PAD", &pad, &pad_cap) != pad_len ||
               !pad || strspn(pad, vcf_pad_chars[which]) != (size_t)pad_len))
        ok = 0;
    free(pad);
    free(depth);
    free(gt);
    return ok ? 0 : -1;
}

static int vcf_readback(const char *path, int expected, int large_pad_len)
{
    htsFile *in = hts_open(path, "r");
    bcf_hdr_t *hdr = in ? bcf_hdr_read(in) : NULL;
    bcf1_t *rec = bcf_init();
    int count = 0, read_ret = -2, ok = in && hdr && rec;
    if (ok) {
        while ((read_ret = bcf_read(in, hdr, rec)) >= 0) {
            if (count >= expected) { ok = 0; break; }
            if (vcf_check_record(hdr, rec, count, large_pad_len) < 0) ok = 0;
            count++;
        }
        if (read_ret != -1 || count != expected) ok = 0;
    }
    if (rec) bcf_destroy(rec);
    if (hdr) bcf_hdr_destroy(hdr);
    if (in && hts_close(in) < 0) ok = 0;
    return ok ? 0 : -1;
}

static int vcf_query(const char *path, tbx_t *tbx, int which,
                     int large_pad_len)
{
    char region[64];
    htsFile *in = NULL;
    bcf_hdr_t *hdr = NULL;
    bcf1_t *rec = NULL;
    hts_itr_t *itr = NULL;
    kstring_t line = {0, 0, NULL};
    int found = -2, count = 0, ok = 1;
    int n = snprintf(region, sizeof region, "chr1:%d-%d",
                     vcf_positions[which], vcf_positions[which]);
    if (n < 0 || (size_t)n >= sizeof region)
        return -1;
    in = hts_open(path, "r");
    hdr = in ? bcf_hdr_read(in) : NULL;
    rec = bcf_init();
    itr = tbx_itr_querys(tbx, region);
    if (!in || !hdr || !rec || !itr) ok = 0;
    if (ok) {
        while ((found = tbx_itr_next(in, tbx, itr, &line)) >= 0) {
            if (vcf_parse1(&line, hdr, rec) < 0 ||
                vcf_check_record(hdr, rec, which, large_pad_len) < 0)
                ok = 0;
            count++;
        }
        if (found != -1 || count != 1) ok = 0;
    }
    free(line.s);
    if (itr) tbx_itr_destroy(itr);
    if (rec) bcf_destroy(rec);
    if (hdr) bcf_hdr_destroy(hdr);
    if (in && hts_close(in) < 0) ok = 0;
    return ok ? 0 : -1;
}

static int run_vcf_case(const char *prefix, int workers, int inject)
{
    char path[4096], idx_path[4100];
    htsFile *out = NULL;
    bcf_hdr_t *hdr = NULL;
    bcf1_t *a = NULL, *b = NULL, *c = NULL;
    tbx_t *tbx = NULL;
    BGZF *eof_reader = NULL;
    char *padding_b = NULL, *padding_c = NULL;
    struct stat st;
    int status = -1, n, base, pad_len = -1, write_b = -2, write_c = -2;
    int flush = -2, save = -2, close_ret = -2, eof = -2, hits = -1;
    int errcode = -2, shutdown_seen = 0, tail_offset = -1;
    const char *phase = "setup";

    n = snprintf(path, sizeof path, "%s.vcf.%d.%d.vcf.gz", prefix, workers, inject);
    if (n < 0 || (size_t)n >= sizeof path) return -1;
    n = snprintf(idx_path, sizeof idx_path, "%s.tbi", path);
    if (n < 0 || (size_t)n >= sizeof idx_path) return -1;

    pthread_mutex_lock(&fault_m);
    armed = fired = release_fault = writer_shutdown = 0;
    vcf_target = 1;
    pthread_mutex_unlock(&fault_m);
    hdr = bcf_hdr_init("w");
    if (!hdr ||
        bcf_hdr_append(hdr, "##contig=<ID=chr1,length=1000000>") < 0 ||
        bcf_hdr_append(hdr, "##INFO=<ID=PAD,Number=1,Type=String,Description=\"Padding\">") < 0 ||
        bcf_hdr_append(hdr, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">") < 0 ||
        bcf_hdr_append(hdr, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">") < 0 ||
        bcf_hdr_add_sample(hdr, "SAMPLE") < 0 ||
        bcf_hdr_add_sample(hdr, NULL) < 0 ||
        bcf_hdr_sync(hdr) < 0) goto done;
    out = hts_open(path, "wz");
    if (!out || hts_set_threads(out, workers) < 0 ||
        bcf_hdr_write(out, hdr) < 0 ||
        bcf_idx_init(out, hdr, 0, idx_path) < 0) goto done;
    a = vcf_record(hdr, 0, "A");
    b = vcf_record(hdr, 1, "B");
    c = vcf_record(hdr, 2, "C");
    if (!a || !b || !c || vcf_write(out, hdr, a) < 0 ||
        hts_flush(out) < 0 || hflush(out->fp.bgzf->fp) < 0) goto done;

    base = vcf_line_length(hdr, b);
    pad_len = BLOCK - base + 1;
    if (base < 1 || pad_len < 1 || pad_len >= BLOCK) goto done;
    padding_b = malloc((size_t)pad_len + 1);
    padding_c = malloc((size_t)pad_len + 2);
    if (!padding_b || !padding_c) goto done;
    memset(padding_b, 'B', pad_len);
    padding_b[pad_len] = 0;
    memset(padding_c, 'C', pad_len + 1);
    padding_c[pad_len + 1] = 0;
    if (bcf_update_info_string(hdr, b, "PAD", padding_b) < 0 ||
        bcf_update_info_string(hdr, c, "PAD", padding_c) < 0 ||
        vcf_line_length(hdr, b) != BLOCK ||
        vcf_line_length(hdr, c) != BLOCK + 1) goto done;

    phase = "fault and status";
    pthread_mutex_lock(&fault_m);
    armed = inject;
    pthread_mutex_unlock(&fault_m);
    write_b = vcf_write(out, hdr, b);
    if (write_b == 0) write_c = vcf_write(out, hdr, c);
    tail_offset = out->fp.bgzf->block_offset;
    pthread_mutex_lock(&fault_m);
    release_fault = 1;
    pthread_cond_broadcast(&fault_c);
    pthread_mutex_unlock(&fault_m);
    if (inject && write_b == 0 && write_c == 0)
        shutdown_seen = wait_writer_shutdown();
    flush = hts_flush(out);
    errcode = out->fp.bgzf->errcode;
    save = bcf_idx_save(out);
    close_ret = hts_close(out);
    out = NULL;
    pthread_mutex_lock(&fault_m);
    hits = fired;
    pthread_mutex_unlock(&fault_m);

    if (write_b != 0 || write_c != 0 || tail_offset != 1) goto done;
    if (inject) {
        if (!shutdown_seen || hits != 1 || flush >= 0 || save >= 0 ||
            close_ret >= 0 || !(errcode & BGZF_ERR_ZLIB) ||
            (errcode & BGZF_ERR_IO) ||
            stat(idx_path, &st) == 0 || errno != ENOENT) goto done;
    } else if (hits != 0 || flush < 0 || save < 0 || close_ret < 0)
        goto done;

    phase = "readback";
    eof_reader = bgzf_open(path, "r");
    if (!eof_reader) goto done;
    eof = bgzf_check_EOF(eof_reader);
    if (bgzf_close(eof_reader) < 0) { eof_reader = NULL; goto done; }
    eof_reader = NULL;
    if (eof != (inject ? 0 : 1) ||
        vcf_readback(path, inject ? 1 : 3, pad_len) < 0) goto done;
    if (!inject) {
        phase = "indexed readback";
        tbx = tbx_index_load2(path, idx_path);
        if (!tbx || vcf_query(path, tbx, 0, pad_len) < 0 ||
            vcf_query(path, tbx, 1, pad_len) < 0 ||
            vcf_query(path, tbx, 2, pad_len) < 0) goto done;
    }
    status = 0;

done:
    pthread_mutex_lock(&fault_m);
    release_fault = 1;
    pthread_cond_broadcast(&fault_c);
    pthread_mutex_unlock(&fault_m);
    if (status != 0)
        fprintf(stderr, "VCF encoder case failed: workers=%d inject=%d phase=%s "
                "writes=%d,%d tail=%d shutdown=%d flush=%d save=%d close=%d hits=%d err=%d eof=%d\n",
                workers, inject, phase, write_b, write_c, tail_offset,
                shutdown_seen, flush, save, close_ret, hits, errcode, eof);
    if (tbx) tbx_destroy(tbx);
    if (eof_reader) bgzf_close(eof_reader);
    if (out) hts_close(out);
    if (a) bcf_destroy(a);
    if (b) bcf_destroy(b);
    if (c) bcf_destroy(c);
    if (hdr) bcf_hdr_destroy(hdr);
    free(padding_b);
    free(padding_c);
    if (remove(idx_path) != 0 && errno != ENOENT) {
        perror(idx_path);
        status = -1;
    }
    if (remove(path) != 0 && errno != ENOENT) {
        perror(path);
        status = -1;
    }
    return status;
}

int main(int argc, char **argv)
{
    int workers, ret = 0;
    if (argc != 2) return 2;
    for (workers = 1; workers <= 2; workers++) {
        if (run_case(argv[1], workers, 0) != 0) ret = 1;
        if (run_case(argv[1], workers, 1) != 0) ret = 1;
    }
    for (workers = 1; workers <= 2; workers++) {
        if (run_vcf_case(argv[1], workers, 0) != 0) ret = 1;
        if (run_vcf_case(argv[1], workers, 1) != 0) ret = 1;
    }
    return ret;
}

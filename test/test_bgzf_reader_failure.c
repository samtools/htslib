/* test/test_bgzf_reader_failure.c -- threaded BGZF reader regression test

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

#include <config.h>
#include <errno.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
#include <time.h>
#include <zlib.h>

#ifdef _WIN32
#include <windows.h>
#endif

#include "../cram/pooled_alloc.h"
#include "../htslib/bgzf.h"
#include "../htslib/kstring.h"
#include "../htslib/sam.h"
#include "../htslib/tbx.h"
#include "../htslib/thread_pool.h"
#include "../htslib/vcf.h"

enum { BLOCKS = 8, BLOCK_SIZE = 32000, RECORDS = 5000,
       RECORDS_PER_BLOCK = 250 };
enum { NO_FAULT, FAIL_ALLOC, FAIL_DISPATCH, HOLD_DISPATCH,
       FAIL_ALLOC_AFTER_PREFIX, FAIL_ALLOC_AFTER_RESULTS };

static pthread_mutex_t fault_lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t fault_cond = PTHREAD_COND_INITIALIZER;
static int fault_kind, fault_call, alloc_calls, dispatch_calls, fault_fired;
static int result_calls, results_at_fault;
static int pause_fault, close_woke, reader_closed, barrier_timed_out;

/* Bound the BGZF calls as well as the fault injection barriers. */
static void *test_watchdog(void *unused)
{
    (void)unused;
#ifdef _WIN32
    Sleep(60000);
#else
    struct timespec remaining = {60, 0};
    while (nanosleep(&remaining, &remaining) < 0 && errno == EINTR) {}
#endif
    // Use timeout(1)'s status and avoid stdio locks in a stalled process.
    _Exit(124);
}

static void set_fault(int kind, int call)
{
    pthread_mutex_lock(&fault_lock);
    fault_kind = kind;
    fault_call = call;
    alloc_calls = dispatch_calls = fault_fired = 0;
    result_calls = results_at_fault = 0;
    pause_fault = close_woke = reader_closed = barrier_timed_out = 0;
    pthread_mutex_unlock(&fault_lock);
}

static int was_fired(void)
{
    int fired;
    pthread_mutex_lock(&fault_lock);
    fired = fault_fired;
    pthread_mutex_unlock(&fault_lock);
    return fired;
}

static int results_before_fault(void)
{
    int count;
    pthread_mutex_lock(&fault_lock);
    count = results_at_fault;
    pthread_mutex_unlock(&fault_lock);
    return count;
}

static int wait_for_flag(const int *flag)
{
    struct timeval now;
    struct timespec deadline;
    int ok = 1;
    if (gettimeofday(&now, NULL) != 0) return 0;
    deadline.tv_sec = now.tv_sec + 5;
    deadline.tv_nsec = now.tv_usec * 1000;
    pthread_mutex_lock(&fault_lock);
    while (!*flag) {
        if (pthread_cond_timedwait(&fault_cond, &fault_lock, &deadline) != 0) {
            ok = 0;
            break;
        }
    }
    pthread_mutex_unlock(&fault_lock);
    return ok;
}

/* Called with fault_lock held.  A broken wake hook must fail, not hang. */
static void wait_for_close_wake(void)
{
    struct timeval now;
    struct timespec deadline;
    if (gettimeofday(&now, NULL) != 0) {
        barrier_timed_out = 1;
        return;
    }
    deadline.tv_sec = now.tv_sec + 5;
    deadline.tv_nsec = now.tv_usec * 1000;
    while (pause_fault && !close_woke) {
        if (pthread_cond_timedwait(&fault_cond, &fault_lock, &deadline) != 0) {
            barrier_timed_out = 1;
            break;
        }
    }
}

/* Only the private bgzf.o used by this test calls these wrappers. */
void *bgzf_reader_test_pool_alloc(pool_alloc_t *p)
{
    int fail;
    pthread_mutex_lock(&fault_lock);
    alloc_calls++;
    fail = (fault_kind == FAIL_ALLOC && alloc_calls == fault_call)
        || (fault_kind == FAIL_ALLOC_AFTER_RESULTS
            && result_calls >= fault_call && !fault_fired);
    if (fail) {
        results_at_fault = result_calls;
        fault_fired++;
        pthread_cond_signal(&fault_cond);
        wait_for_close_wake();
    }
    pthread_mutex_unlock(&fault_lock);
    if (fail) {
        errno = ENOMEM;
        return NULL;
    }
    return pool_alloc(p);
}

hts_tpool_result *bgzf_reader_test_next_result_wait(hts_tpool_process *q)
{
    hts_tpool_result *result = hts_tpool_next_result_wait(q);
    if (result && hts_tpool_result_data(result)) {
        pthread_mutex_lock(&fault_lock);
        if (fault_kind == FAIL_ALLOC_AFTER_RESULTS) result_calls++;
        pthread_mutex_unlock(&fault_lock);
    }
    return result;
}

int bgzf_reader_test_dispatch3(hts_tpool *p, hts_tpool_process *q,
                               void *(*exec_func)(void *), void *arg,
                               void (*job_cleanup)(void *),
                               void (*result_cleanup)(void *), int nonblock)
{
    int selected, fail;
    pthread_mutex_lock(&fault_lock);
    selected = (fault_kind == FAIL_DISPATCH || fault_kind == HOLD_DISPATCH)
        && ++dispatch_calls == fault_call;
    fail = selected && fault_kind == FAIL_DISPATCH;
    if (selected) {
        fault_fired++;
        pthread_cond_signal(&fault_cond);
        wait_for_close_wake();
    }
    pthread_mutex_unlock(&fault_lock);
    if (fail) {
        errno = ENOMEM;
        return -1;
    }
    return hts_tpool_dispatch3(p, q, exec_func, arg, job_cleanup,
                               result_cleanup, nonblock);
}

void bgzf_reader_test_wake_dispatch(hts_tpool_process *q)
{
    pthread_mutex_lock(&fault_lock);
    if (pause_fault && fault_fired) {
        close_woke = 1;
        pthread_cond_signal(&fault_cond);
    }
    pthread_mutex_unlock(&fault_lock);
    hts_tpool_wake_dispatch(q);
}

void bgzf_reader_test_process_destroy(hts_tpool_process *q)
{
    pthread_mutex_lock(&fault_lock);
    if (fault_fired && !pause_fault) {
        reader_closed = 1;
        pthread_cond_signal(&fault_cond);
    }
    pthread_mutex_unlock(&fault_lock);
    hts_tpool_process_destroy(q);
}

static int make_input(const char *path)
{
    BGZF *fp = bgzf_open(path, "w");
    char block[BLOCK_SIZE];
    int i, ok = fp != NULL;

    for (i = 0; ok && i < BLOCKS; i++) {
        memset(block, 'A' + i, sizeof block);
        if (bgzf_write(fp, block, sizeof block) != sizeof block
            || bgzf_flush(fp) != 0) ok = 0;
    }
    if (fp && bgzf_close(fp) != 0) ok = 0;
    return ok ? 0 : -1;
}

static int make_bad_header_input(const char *path)
{
    FILE *out;
    char bad_header[18] = { 0 };
    if (make_input(path) != 0) return -1;
    out = fopen(path, "ab");
    if (!out) return -1;
    if (fwrite(bad_header, 1, sizeof bad_header, out) != sizeof bad_header) {
        fclose(out);
        return -1;
    }
    return fclose(out) == 0 ? 0 : -1;
}

/* A raw gzip member after BGZF blocks exercises the late handoff marker. */
static int make_mixed_input(const char *path, const char *prefix, const char *tail)
{
    BGZF *out = bgzf_open(path, "w");
    gzFile gzip;
    size_t len = strlen(prefix);
    int ok = out != NULL;
    if (ok && bgzf_write(out, prefix, len) != (ssize_t)len) ok = 0;
    if (out && bgzf_close(out) != 0) ok = 0;
    if (!ok) return -1;
    gzip = gzopen(path, "ab");
    if (!gzip) return -1;
    if (gzputs(gzip, tail) != (int)strlen(tail)) ok = 0;
    if (gzclose(gzip) != Z_OK) ok = 0;
    return ok ? 0 : -1;
}

static int read_mixed_input(const char *path, int threads)
{
    BGZF *fp = bgzf_open(path, "r");
    hts_tpool *pool = threads ? hts_tpool_init(2) : NULL;
    char data[8];
    ssize_t n = -2;
    int ok = fp && (!threads || pool), close_result;

    set_fault(NO_FAULT, 0);
    if (ok && threads && bgzf_thread_pool(fp, pool, 1) != 0) ok = 0;
    if (ok && bgzf_read(fp, data, 4) != 4) ok = 0;
    if (ok && memcmp(data, "ABCD", 4) != 0) ok = 0;
    if (ok) {
        errno = 0;
        n = bgzf_read(fp, data, 4);
        if (threads) {
            if (n != -1 || errno != EIO || !(fp->errcode & BGZF_ERR_IO)
                || bgzf_read(fp, data, 1) != -1) ok = 0;
        } else if (n != 4 || memcmp(data, "TAIL", 4) != 0
                   || bgzf_read(fp, data, 1) != 0) ok = 0;
    }
    close_result = fp ? bgzf_close(fp) : -1;
    if (pool) hts_tpool_destroy(pool);
    if (close_result != (threads ? -1 : 0)) ok = 0;
    if (!ok) fprintf(stderr, "late gzip marker: threaded %d, status %zd, close %d\n",
                     threads, n, close_result);
    return ok ? 0 : -1;
}

static int run_case(const char *path, const char *name, int kind, int call)
{
    BGZF *fp = NULL;
    hts_tpool *pool = NULL;
    char block[BLOCK_SIZE];
    int i = 0, j, ok = 1, saw_error = 0, close_result;
    ssize_t n;

    set_fault(kind, call);
    fp = bgzf_open(path, "r");
    pool = hts_tpool_init(2);
    if (!fp || !pool || bgzf_thread_pool(fp, pool, 1) != 0) {
        ok = 0;
        goto done;
    }

    for (i = 0; i < BLOCKS; i++) {
        n = bgzf_read(fp, block, sizeof block);
        if (n < 0) {
            saw_error = 1;
            break;
        }
        if (n != sizeof block) {
            ok = 0;
            break;
        }
        for (j = 0; j < BLOCK_SIZE; j++) {
            if (block[j] != 'A' + i) {
                ok = 0;
                break;
            }
        }
        if (!ok) break;
    }

    if (kind == NO_FAULT) {
        if (i != BLOCKS || bgzf_read(fp, block, 1) != 0
            || bgzf_check_EOF(fp) != 1
            || bgzf_seek(fp, 0, SEEK_SET) != 0
            || bgzf_read(fp, block, sizeof block) != sizeof block
            || block[0] != 'A') ok = 0;
    } else {
        if (!was_fired() || !saw_error || i >= BLOCKS
            || bgzf_read(fp, block, 1) != -1
            || bgzf_check_EOF(fp) != -1
            || bgzf_seek(fp, 0, SEEK_SET) != -1) ok = 0;
    }

done:
    close_result = fp ? bgzf_close(fp) : -1;
    if (pool) hts_tpool_destroy(pool);
    if (close_result != (kind == NO_FAULT ? 0 : -1)) ok = 0;
    if (!ok)
        fprintf(stderr, "%s: failure (accepted blocks %d, read error %d, "
                "injection %d, close %d)\n", name, i, saw_error,
                was_fired(), close_result);
    return ok ? 0 : -1;
}

/* Test commands sent after the reader publishes CLOSE but before a read. */
static int run_pre_read_case(const char *path, const char *name,
                             int kind, int call, int qsize, int seek_first)
{
    BGZF *fp = NULL;
    hts_tpool *pool = NULL;
    char byte;
    int ok = 1, close_result;

    set_fault(kind, call);
    fp = bgzf_open(path, "r");
    pool = hts_tpool_init(2);
    if (!fp || !pool || bgzf_thread_pool(fp, pool, qsize) != 0
        || !wait_for_flag(&fault_fired) || !wait_for_flag(&reader_closed)) {
        ok = 0;
        goto done;
    }
    if (seek_first) {
        if (bgzf_seek(fp, 0, SEEK_SET) != -1
            || bgzf_check_EOF(fp) != -1
            || bgzf_read(fp, &byte, 1) != -1) ok = 0;
    } else {
        if (bgzf_check_EOF(fp) != -1
            || bgzf_seek(fp, 0, SEEK_SET) != -1
            || bgzf_read(fp, &byte, 1) != -1) ok = 0;
    }

done:
    close_result = fp ? bgzf_close(fp) : -1;
    if (pool) hts_tpool_destroy(pool);
    if (close_result != -1) ok = 0;
    if (!ok)
        fprintf(stderr, "%s: failure (injection %d, close %d)\n",
                name, was_fired(), close_result);
    return ok ? 0 : -1;
}

/* A real failure must survive close. A healthy saturated queue must wake. */
static int run_close_race_case(const char *path, const char *name, int kind, int qsize)
{
    BGZF *fp;
    hts_tpool *pool;
    int ok = 1, close_result, wake_observed;

    set_fault(kind, kind == HOLD_DISPATCH ? 3 : 1);
    pthread_mutex_lock(&fault_lock);
    pause_fault = 1;
    pthread_mutex_unlock(&fault_lock);
    fp = bgzf_open(path, "r");
    pool = hts_tpool_init(2);
    if (!fp || !pool || bgzf_thread_pool(fp, pool, qsize) != 0
        || !wait_for_flag(&fault_fired)) ok = 0;
    close_result = fp ? bgzf_close(fp) : -1;
    if (pool) hts_tpool_destroy(pool);
    pthread_mutex_lock(&fault_lock);
    wake_observed = close_woke && !barrier_timed_out;
    pthread_mutex_unlock(&fault_lock);
    if (close_result != (kind == HOLD_DISPATCH ? 0 : -1)
        || !wake_observed || !was_fired()) ok = 0;
    if (!ok)
        fprintf(stderr, "%s: failure (injection %d, wake %d, close %d)\n",
                name, was_fired(), wake_observed, close_result);

    return ok ? 0 : -1;
}

/* Preserve an error found before the terminal marker meets a command wake. */
static int run_terminal_error_wake_case(const char *path, const char *name,
                                        int command)
{
    BGZF *fp;
    hts_tpool *pool;
    int ok = 1, close_result, wake_observed;

    set_fault(HOLD_DISPATCH, BLOCKS + 2);
    pthread_mutex_lock(&fault_lock);
    pause_fault = 1;
    pthread_mutex_unlock(&fault_lock);
    fp = bgzf_open(path, "r");
    pool = hts_tpool_init(2);
    if (!fp || !pool || bgzf_thread_pool(fp, pool, 16) != 0
        || !wait_for_flag(&fault_fired)) ok = 0;
    if (ok && command == 1 && bgzf_seek(fp, 0, SEEK_SET) != -1) ok = 0;
    if (ok && command == 2 && bgzf_check_EOF(fp) != -1) ok = 0;
    close_result = fp ? bgzf_close(fp) : -1;
    if (pool) hts_tpool_destroy(pool);
    pthread_mutex_lock(&fault_lock);
    wake_observed = close_woke && !barrier_timed_out;
    pthread_mutex_unlock(&fault_lock);
    if (close_result != -1 || !wake_observed || !was_fired()) ok = 0;
    if (!ok)
        fprintf(stderr, "%s: failure (injection %d, wake %d, close %d)\n",
                name, was_fired(), wake_observed, close_result);
    return ok ? 0 : -1;
}

static int make_bam(const char *path)
{
    samFile *out = sam_open(path, "wb");
    sam_hdr_t *hdr = sam_hdr_init();
    bam1_t *rec = bam_init1();
    kstring_t line = { 0, 0, NULL };
    int i, ok = out && hdr && rec;

    if (ok && (sam_hdr_add_line(hdr, "HD", "VN", "1.6", NULL) < 0
               || sam_hdr_add_line(hdr, "SQ", "SN", "chr1", "LN", "100000", NULL) < 0
               || sam_hdr_write(out, hdr) < 0)) ok = 0;
    for (i = 0; ok && i < RECORDS; i++) {
        line.l = 0;
        if (ksprintf(&line, "r%05d\t0\tchr1\t%d\t60\t1M\t*\t0\t0\tA\tI", i, i * 17 + 1) < 0
            || sam_parse1(&line, hdr, rec) < 0
            || sam_write1(out, hdr, rec) < 0
            || ((i + 1) % RECORDS_PER_BLOCK == 0
                && bgzf_flush(out->fp.bgzf) != 0)) ok = 0;
    }
    free(line.s);
    bam_destroy1(rec);
    sam_hdr_destroy(hdr);
    if (out && sam_close(out) != 0) ok = 0;
    return ok ? 0 : -1;
}

static int bam_record_ok(bam1_t *rec, int count)
{
    int ordinal;
    return sscanf(bam_get_qname(rec), "r%d", &ordinal) == 1
        && ordinal == count
        && rec->core.tid == 0 && rec->core.pos == count * 17
        && rec->core.qual == 60 && rec->core.l_qseq == 1
        && rec->core.n_cigar == 1
        && bam_get_cigar(rec)[0] == bam_cigar_gen(1, BAM_CMATCH)
        && bam_seqi(bam_get_seq(rec), 0) == 1
        && bam_get_qual(rec)[0] == 40;
}

static int read_bam(const char *path, const char *name, int indexed, int kind,
                    int fail_record_setup)
{
    samFile *in = sam_open(path, "rb");
    sam_hdr_t *hdr = in ? sam_hdr_read(in) : NULL;
    hts_idx_t *idx = indexed && hdr ? sam_index_load(in, path) : NULL;
    hts_itr_t *itr = idx ? sam_itr_querys(idx, hdr, "chr1:1-100000") : NULL;
    bam1_t *rec = fail_record_setup ? NULL : bam_init1();
    hts_tpool *pool = hts_tpool_init(2);
    int count = 0, status = -2, ok = in && hdr && (!indexed || itr) && rec && pool;
    int setup_ok = fail_record_setup && in && hdr && idx && itr && !rec && pool;
    int retry_attempted = 0;
    int close_result;

    set_fault(kind == FAIL_ALLOC_AFTER_PREFIX ? NO_FAULT : kind, 3);
    if (ok && bgzf_thread_pool(in->fp.bgzf, pool, 1) != 0) ok = 0;
    while (ok && count < RECORDS) {
        status = indexed ? sam_itr_next(in, itr, rec) : sam_read1(in, hdr, rec);
        if (status < 0) break;
        if (!bam_record_ok(rec, count)) {
            ok = 0;
            break;
        }
        count++;
        if (kind == FAIL_ALLOC_AFTER_PREFIX && count == 1)
            set_fault(FAIL_ALLOC, 3);
    }
    if (ok && count == RECORDS)
        status = indexed ? sam_itr_next(in, itr, rec) : sam_read1(in, hdr, rec);
    if (kind == NO_FAULT) {
        if (count != RECORDS || status != -1) ok = 0;
    } else if (ok) {
        retry_attempted = indexed;
        if (!was_fired() || status >= -1 || count >= RECORDS
            || (kind == FAIL_ALLOC_AFTER_PREFIX
                && (count == 0 || !itr || !itr->finished))) ok = 0;
        if (ok && indexed && bgzf_seek(in->fp.bgzf, 0, SEEK_SET) != -1) ok = 0;
        if (ok && indexed) {
            hts_itr_destroy(itr);
            itr = idx ? sam_itr_querys(idx, hdr, "chr1:1-100000") : NULL;
            if (!itr || sam_itr_next(in, itr, rec) >= -1) ok = 0;
        }
    }

    hts_itr_destroy(itr);
    hts_idx_destroy(idx);
    bam_destroy1(rec);
    sam_hdr_destroy(hdr);
    close_result = in ? sam_close(in) : -1;
    if (pool) hts_tpool_destroy(pool);
    if (fail_record_setup) {
        if (!setup_ok || retry_attempted || was_fired() || count != 0
            || status != -2 || close_result != 0) {
            fprintf(stderr, "%s: setup control failed (setup %d, retry %d, "
                    "injection %d, close %d)\n", name, setup_ok,
                    retry_attempted, was_fired(), close_result);
            return -1;
        }
        return 0;
    }
    if (close_result != (kind == NO_FAULT ? 0 : -1)) ok = 0;
    if (!ok)
        fprintf(stderr, "%s: failure (ordered records %d, status %d, "
                "injection %d, close %d)\n", name, count, status,
                was_fired(), close_result);
    return ok ? 0 : -1;
}

static int make_vcf(const char *path, int binary)
{
    htsFile *out = bcf_open(path, binary ? "wb" : "wz");
    bcf_hdr_t *hdr = bcf_hdr_init("w");
    bcf1_t *rec = bcf_init();
    int i, rid, dp, gt[2] = { bcf_gt_unphased(0), bcf_gt_unphased(1) };
    int ok = out && hdr && rec;

    if (ok && (bcf_hdr_append(hdr, "##contig=<ID=chr1,length=100000>") < 0
               || bcf_hdr_append(hdr, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">") < 0
               || bcf_hdr_append(hdr, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">") < 0
               || bcf_hdr_add_sample(hdr, "sample") < 0
               || bcf_hdr_add_sample(hdr, NULL) < 0
               || bcf_hdr_sync(hdr) < 0
               || bcf_hdr_write(out, hdr) < 0)) ok = 0;
    rid = ok ? bcf_hdr_name2id(hdr, "chr1") : -1;
    if (rid < 0) ok = 0;
    for (i = 0; ok && i < RECORDS; i++) {
        bcf_clear(rec);
        rec->rid = rid;
        rec->pos = i * 17 + 1;
        dp = 40 + i;
        if (bcf_update_alleles_str(hdr, rec, "A,C") < 0
            || bcf_update_info_int32(hdr, rec, "DP", &dp, 1) < 0
            || bcf_update_genotypes(hdr, rec, gt, 2) < 0
            || bcf_write(out, hdr, rec) < 0
            || ((i + 1) % RECORDS_PER_BLOCK == 0
                && bgzf_flush(out->fp.bgzf) != 0)) ok = 0;
    }
    bcf_destroy(rec);
    bcf_hdr_destroy(hdr);
    if (out && bcf_close(out) != 0) ok = 0;
    return ok ? 0 : -1;
}

static int variant_ok(bcf_hdr_t *hdr, bcf1_t *rec, int count,
                      int32_t **dp, int *ndp, int32_t **gt, int *ngt)
{
    return rec->rid == bcf_hdr_name2id(hdr, "chr1")
        && rec->pos == count * 17 + 1
        && bcf_unpack(rec, BCF_UN_STR) == 0
        && rec->n_allele == 2
        && strcmp(rec->d.allele[0], "A") == 0
        && strcmp(rec->d.allele[1], "C") == 0
        && bcf_get_info_int32(hdr, rec, "DP", dp, ndp) == 1
        && (*dp)[0] == 40 + count
        && bcf_get_genotypes(hdr, rec, gt, ngt) == 2
        && (*gt)[0] == bcf_gt_unphased(0)
        && (*gt)[1] == bcf_gt_unphased(1);
}

static int read_variant(const char *path, const char *name, int binary,
                        int indexed, int kind, int fail_record_setup)
{
    htsFile *in = bcf_open(path, "r");
    bcf_hdr_t *hdr = in ? bcf_hdr_read(in) : NULL;
    hts_idx_t *idx = indexed && binary && hdr ? bcf_index_load(path) : NULL;
    tbx_t *tbx = indexed && !binary && hdr ? tbx_index_load(path) : NULL;
    hts_itr_t *itr = binary && idx ? bcf_itr_querys(idx, hdr, "chr1:1-100000")
                   : tbx ? tbx_itr_querys(tbx, "chr1:1-100000") : NULL;
    bcf1_t *rec = fail_record_setup ? NULL : bcf_init();
    kstring_t line = { 0, 0, NULL };
    int32_t *dp = NULL, *gt = NULL;
    int ndp = 0, ngt = 0;
    hts_tpool *pool = hts_tpool_init(2);
    int count = 0, status = -2;
    int ok = in && hdr && (!indexed || itr) && rec && pool, close_result;
    int setup_ok = fail_record_setup && in && hdr
                   && (binary ? idx != NULL : tbx != NULL)
                   && itr && !rec && pool;
    int retry_attempted = 0;

    set_fault(kind == FAIL_ALLOC_AFTER_PREFIX ? NO_FAULT : kind, 3);
    if (ok && bgzf_thread_pool(in->fp.bgzf, pool, 1) != 0) ok = 0;
    while (ok && count < RECORDS) {
        status = !indexed ? bcf_read(in, hdr, rec)
               : binary ? bcf_itr_next(in, itr, rec)
                        : tbx_itr_next(in, tbx, itr, &line);
        if (status < 0) break;
        if ((indexed && !binary && vcf_parse1(&line, hdr, rec) < 0)
            || !variant_ok(hdr, rec, count, &dp, &ndp, &gt, &ngt)) {
            ok = 0;
            break;
        }
        count++;
        if (kind == FAIL_ALLOC_AFTER_PREFIX && count == 1)
            set_fault(FAIL_ALLOC, 3);
    }
    if (ok && count == RECORDS)
        status = !indexed ? bcf_read(in, hdr, rec)
               : binary ? bcf_itr_next(in, itr, rec)
                        : tbx_itr_next(in, tbx, itr, &line);
    if (kind == NO_FAULT) {
        if (count != RECORDS || status != -1) ok = 0;
    } else if (ok) {
        retry_attempted = indexed;
        if (!was_fired() || status >= -1 || count >= RECORDS
            || (kind == FAIL_ALLOC_AFTER_PREFIX
                && (count == 0 || !itr || !itr->finished))) ok = 0;
        if (ok && indexed && bgzf_seek(in->fp.bgzf, 0, SEEK_SET) != -1) ok = 0;
        if (ok && indexed) {
            hts_itr_destroy(itr);
            itr = binary && idx ? bcf_itr_querys(idx, hdr, "chr1:1-100000")
                  : tbx ? tbx_itr_querys(tbx, "chr1:1-100000") : NULL;
            if (!itr || (binary ? bcf_itr_next(in, itr, rec)
                                : tbx_itr_next(in, tbx, itr, &line)) >= -1) ok = 0;
        }
    }

    hts_itr_destroy(itr);
    hts_idx_destroy(idx);
    if (tbx) tbx_destroy(tbx);
    free(dp);
    free(gt);
    free(line.s);
    bcf_destroy(rec);
    bcf_hdr_destroy(hdr);
    close_result = in ? bcf_close(in) : -1;
    if (pool) hts_tpool_destroy(pool);
    if (fail_record_setup) {
        if (!setup_ok || retry_attempted || was_fired() || count != 0
            || status != -2 || close_result != 0) {
            fprintf(stderr, "%s: setup control failed (setup %d, retry %d, "
                    "injection %d, close %d)\n", name, setup_ok,
                    retry_attempted, was_fired(), close_result);
            return -1;
        }
        return 0;
    }
    if (close_result != (kind == NO_FAULT ? 0 : -1)) ok = 0;
    if (!ok)
        fprintf(stderr, "%s: failure (ordered records %d, status %d, "
                "injection %d, close %d)\n", name, count, status,
                was_fired(), close_result);
    return ok ? 0 : -1;
}

static int remove_index(const char *path, const char *suffix)
{
    char *name = malloc(strlen(path) + strlen(suffix) + 1);
    int ret;
    if (!name) return -1;
    sprintf(name, "%s%s", path, suffix);
    ret = remove(name);
    free(name);
    return ret == 0 || errno == ENOENT ? 0 : -1;
}

static int reject_mixed_vcf_index(const char *path)
{
    const char prefix[] = "##fileformat=VCFv4.3\n"
        "##contig=<ID=chr1,length=100000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1\t.\tA\tC\t.\tPASS\t.\n";
    const char tail[] = "chr1\t2\t.\tA\tG\t.\tPASS\t.\n";
    kstring_t index = { 0, 0, NULL };
    FILE *sidecar;
    int status, ok;

    if (make_mixed_input(path, prefix, tail) != 0) return -1;
    if (ksprintf(&index, "%s.tbi", path) < 0) {
        free(index.s);
        return -1;
    }
    set_fault(NO_FAULT, 0);
    status = tbx_index_build3(path, index.s, 0, 2, &tbx_conf_vcf);
    sidecar = fopen(index.s, "rb");
    ok = status == -1 && !sidecar && errno == ENOENT;
    if (!ok) fprintf(stderr, "late gzip index: status %d, sidecar %s\n",
                     status, sidecar ? "present" : "absent");
    if (sidecar) fclose(sidecar);
    free(index.s);
    return ok ? 0 : -1;
}

static int build_index(const char *path, int format)
{
    if (format == 0) return sam_index_build3(path, NULL, 0, 2);
    if (format == 1) return tbx_index_build3(path, NULL, 0, 2, &tbx_conf_vcf);
    return bcf_index_build3(path, NULL, 14, 2);
}

/* A failed threaded build must not publish a partial sidecar. */
static int build_threaded_index(const char *path, const char *suffix,
                                const char *name, int format)
{
    char *index_path = malloc(strlen(path) + strlen(suffix) + 1);
    FILE *sidecar;
    int status, fired, results, pass, ok = index_path != NULL;
    if (!ok) return -1;
    sprintf(index_path, "%s%s", path, suffix);
    for (pass = 0; pass < 2; pass++) {
        set_fault(pass ? FAIL_ALLOC_AFTER_RESULTS : FAIL_ALLOC, 3);
        status = build_index(path, format);
        fired = was_fired();
        results = results_before_fault();
        sidecar = fopen(index_path, "rb");
        if (status == 0 || !fired || sidecar || errno != ENOENT
            || (pass && results < 3)) {
            fprintf(stderr, "%s: %s index failure (fault %d, results %d, "
                    "build %d, sidecar %s)\n", name,
                    pass ? "after prefix" : "early", fired, results,
                    status, sidecar ? "present" : "absent");
            ok = 0;
        }
        if (sidecar) fclose(sidecar);
    }
    set_fault(NO_FAULT, 0);
    status = build_index(path, format);
    sidecar = fopen(index_path, "rb");
    if (status != 0 || !sidecar) {
        ok = 0;
        fprintf(stderr, "%s: healthy index build failed (%d)\n", name,
                status);
    }
    if (sidecar) fclose(sidecar);
    free(index_path);
    return ok ? 0 : -1;
}

int main(int argc, char **argv)
{
    int ret = 0;
    char *bam_path, *vcf_path, *bcf_path;
    char *mixed_path, *bad_header_path;
    pthread_t watchdog;
    if (argc != 2) {
        fprintf(stderr, "Usage: %s <temporary BGZF path>\n", argv[0]);
        return 2;
    }
    if (pthread_create(&watchdog, NULL, test_watchdog, NULL) != 0
        || pthread_detach(watchdog) != 0) {
        fputs("Could not start the BGZF reader test watchdog\n", stderr);
        return 1;
    }
    bam_path = malloc(strlen(argv[1]) + 5);
    vcf_path = malloc(strlen(argv[1]) + 8);
    bcf_path = malloc(strlen(argv[1]) + 5);
    mixed_path = malloc(strlen(argv[1]) + 11);
    bad_header_path = malloc(strlen(argv[1]) + 12);
    if (!bam_path || !vcf_path || !bcf_path || !mixed_path || !bad_header_path) {
        free(bam_path);
        free(vcf_path);
        free(bcf_path);
        free(mixed_path); free(bad_header_path);
        return 1;
    }
    sprintf(bam_path, "%s.bam", argv[1]);
    sprintf(vcf_path, "%s.vcf.gz", argv[1]);
    sprintf(bcf_path, "%s.bcf", argv[1]);
    sprintf(mixed_path, "%s.mixed.bgz", argv[1]);
    sprintf(bad_header_path, "%s.bad-header", argv[1]);
    if (make_input(argv[1]) != 0) ret = 1;
    if (!ret) {
        ret |= run_case(argv[1], "control", NO_FAULT, 0) != 0;
        ret |= run_case(argv[1], "next allocation", FAIL_ALLOC, 3) != 0;
        ret |= run_case(argv[1], "next dispatch", FAIL_DISPATCH, 3) != 0;
        ret |= run_pre_read_case(argv[1], "early allocation", FAIL_ALLOC, 1, 1, 0) != 0;
        ret |= run_pre_read_case(argv[1], "early dispatch", FAIL_DISPATCH, 1, 1, 1) != 0;
        ret |= run_pre_read_case(argv[1], "terminal dispatch", FAIL_DISPATCH,
                                 BLOCKS + 2, 16, 0) != 0;
        ret |= run_close_race_case(argv[1], "allocation close race",
                                   FAIL_ALLOC, 1) != 0;
        ret |= run_close_race_case(argv[1], "dispatch close race",
                                   FAIL_DISPATCH, 1) != 0;
        ret |= run_close_race_case(argv[1], "healthy full queue close",
                                   HOLD_DISPATCH, 1) != 0;
    }
    if (make_bad_header_input(bad_header_path) != 0) ret = 1;
    else {
        ret |= run_terminal_error_wake_case(bad_header_path,
                    "terminal error close wake", 0) != 0;
        ret |= run_terminal_error_wake_case(bad_header_path,
                    "terminal error seek wake", 1) != 0;
        ret |= run_terminal_error_wake_case(bad_header_path,
                    "terminal error EOF wake", 2) != 0;
    }
    if (make_mixed_input(mixed_path, "ABCD", "TAIL") != 0) ret = 1;
    else {
        ret |= read_mixed_input(mixed_path, 0) != 0;
        ret |= read_mixed_input(mixed_path, 1) != 0;
        ret |= run_close_race_case(mixed_path, "late gzip early close", HOLD_DISPATCH, 16) != 0;
        ret |= reject_mixed_vcf_index(mixed_path) != 0;
    }
    for (int format = 0; format < 3; format++) {
        const char *path = format == 0 ? bam_path : format == 1 ? vcf_path : bcf_path;
        const char *name = format == 0 ? "BAM" : format == 1 ? "VCF" : "BCF";
        const char *suffix = format == 0 ? ".bai" : format == 1 ? ".tbi" : ".csi";
        if ((format == 0 ? make_bam(path) : make_vcf(path, format == 2)) != 0) {
            ret = 1;
            continue;
        }
        for (int indexed = 0; indexed <= 1; indexed++) {
            static const struct { const char *name; int kind, fail_setup; } cases[] = {
                { "healthy", NO_FAULT, 0 }, { "early failure", FAIL_ALLOC, 0 },
                { "after prefix", FAIL_ALLOC_AFTER_PREFIX, 0 },
                { "setup failure", FAIL_ALLOC, 1 },
            };
            if (indexed && build_threaded_index(path, suffix, name, format) != 0) {
                ret = 1;
                break;
            }
            for (int i = 0; i < (indexed ? 4 : 2); i++) {
                int fail_setup = cases[i].fail_setup;
                int rc = format == 0
                    ? read_bam(path, name, indexed, cases[i].kind, fail_setup)
                    : read_variant(path, name, format == 2, indexed, cases[i].kind, fail_setup);
                if (rc != 0) {
                    fprintf(stderr, "%s %s %s failed\n", name,
                            indexed ? "indexed" : "sequential", cases[i].name);
                    ret = 1;
                }
            }
        }
    }
    if (remove(argv[1]) != 0 && errno != ENOENT) ret = 1;
    if (remove(bam_path) != 0 && errno != ENOENT) ret = 1;
    if (remove(vcf_path) != 0 && errno != ENOENT) ret = 1;
    if (remove(bcf_path) != 0 && errno != ENOENT) ret = 1;
    if (remove_index(bam_path, ".bai") != 0) ret = 1;
    if (remove_index(vcf_path, ".tbi") != 0) ret = 1;
    if (remove_index(bcf_path, ".csi") != 0) ret = 1;
    if (remove_index(mixed_path, ".tbi") != 0) ret = 1;
    if (remove(mixed_path) != 0 && errno != ENOENT) ret = 1;
    if (remove(bad_header_path) != 0 && errno != ENOENT) ret = 1;
    free(bam_path);
    free(vcf_path);
    free(bcf_path);
    free(mixed_path); free(bad_header_path);
    return ret;
}

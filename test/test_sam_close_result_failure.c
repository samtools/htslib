/* Test reporting of a failed threaded SAM result allocation.
 *
 * Copyright (C) 2026 Alexander Ivantchev
 *
 * Permission is hereby granted, free of charge, to any person obtaining
 * a copy of this software and associated documentation files (the
 * "Software"), to deal in the Software without restriction, including
 * without limitation the rights to use, copy, modify, merge, publish,
 * distribute, sublicense, and/or sell copies of the Software, and to
 * permit persons to whom the Software is furnished to do so, subject to
 * the following conditions:
 *
 * The above copyright notice and this permission notice shall be included
 * in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 * MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
 * IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
 * CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
 * TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
 * SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
 */

#include <config.h>
#include <errno.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../htslib/kstring.h"
#include "../htslib/sam.h"
#include "../thread_pool_internal.h"

/* Only the test's private thread_pool.o redirects malloc and free here. */
static pthread_mutex_t fault_m = PTHREAD_MUTEX_INITIALIZER;
static int fail_result, fail_formatter, result_faults, formatter_faults;
static hts_tpool_process *reentry_q;
static int reentry_called, reentry_ok;
static int reentry_watchdog_done;

static void *reentry_watchdog(void *arg)
{
    (void)arg;
    for (int i = 0; i < 200; i++) {
        struct timespec delay = {0, 100000000};
        nanosleep(&delay, NULL);
        pthread_mutex_lock(&fault_m);
        int done = reentry_watchdog_done;
        pthread_mutex_unlock(&fault_m);
        if (done) return NULL;
    }
    fprintf(stderr, "same-queue cleanup timed out\n");
    fflush(stderr);
    _Exit(1);
}

void *sam_close_test_malloc(size_t size)
{
    int fail = 0;
    pthread_mutex_lock(&fault_m);
    if (fail_result && size == sizeof(hts_tpool_result)) {
        fail_result = 0;
        result_faults++;
        fail = 1;
    }
    pthread_mutex_unlock(&fault_m);
    if (fail) {
        errno = ENOMEM;
        return NULL;
    }
    return malloc(size);
}

void sam_close_test_free(void *ptr) { free(ptr); }

void *sam_close_test_calloc(size_t count, size_t size)
{
    int fail = 0;
    pthread_mutex_lock(&fault_m);
    if (fail_formatter) {
        fail_formatter = 0;
        formatter_faults++;
        fail = 1;
    }
    pthread_mutex_unlock(&fault_m);
    if (fail) {
        errno = ENOMEM;
        return NULL;
    }
    return calloc(count, size);
}

static int readback(const char *path, int expected)
{
    samFile *in = sam_open(path, "r");
    sam_hdr_t *h = in ? sam_hdr_read(in) : NULL;
    bam1_t *b = bam_init1();
    int count = 0, read_result = -2;
    int ok = in && h && b && sam_hdr_nref(h) == 1;
    while (ok && (read_result = sam_read1(in, h, b)) >= 0) {
        if (strcmp(bam_get_qname(b), "r0") != 0 ||
            b->core.tid != 0 || b->core.pos != 100) ok = 0;
        count++;
    }
    if (count != expected || (ok && read_result != -1)) ok = 0;
    if (in && sam_close(in) < 0) ok = 0;
    bam_destroy1(b);
    sam_hdr_destroy(h);
    return ok ? 0 : -1;
}

static int run_case(const char *prefix, int fault)
{
    char path[4096];
    if (snprintf(path, sizeof path, "%s-%s.sam", prefix,
                 fault == 1 ? "result-fault" :
                 fault == 2 ? "formatter-fault" : "control") >= sizeof path)
        return -1;
    pthread_mutex_lock(&fault_m);
    fail_result = fail_formatter = result_faults = formatter_faults = 0;
    pthread_mutex_unlock(&fault_m);
    samFile *out = sam_open(path, "w");
    sam_hdr_t *h = sam_hdr_init();
    bam1_t *b = bam_init1();
    kstring_t line = {0, 0, NULL};
    int ok = out && h && b;
    if (ok && (sam_hdr_add_line(h, "HD", "VN", "1.6", NULL) < 0 ||
               sam_hdr_add_line(h, "SQ", "SN", "chr1", "LN", "1000", NULL) < 0 ||
               sam_hdr_write(out, h) < 0 || hts_set_threads(out, 2) < 0 ||
               kputs("r0\t0\tchr1\t101\t60\t1M\t*\t0\t0\tA\tI", &line) < 0 ||
               sam_parse1(&line, h, b) < 0 || sam_write1(out, h, b) < 0))
        ok = 0;
    if (ok && fault) {
        pthread_mutex_lock(&fault_m);
        if (fault == 1) fail_result = 1;
        else fail_formatter = 1;
        pthread_mutex_unlock(&fault_m);
    }
    int close_result = out ? sam_close(out) : -1;
    if (!ok || (fault ? close_result >= 0 : close_result != 0) ||
        result_faults != (fault == 1) ||
        formatter_faults != (fault == 2) ||
        readback(path, fault ? 0 : 1) < 0) ok = 0;
    bam_destroy1(b);
    sam_hdr_destroy(h);
    free(line.s);
    if (remove(path) < 0) ok = 0;
    if (!ok)
        fprintf(stderr, "threaded SAM fault=%d: close=%d, result=%d, formatter=%d\n",
                fault, close_result, result_faults, formatter_faults);
    return ok ? 0 : -1;
}

static void *reentry_work(void *arg)
{
    (void)arg;
    return malloc(32);
}

static void reentry_cleanup(void *data)
{
    int ok = hts_tpool_process_flush(reentry_q) == 0;
    free(data);
    pthread_mutex_lock(&fault_m);
    reentry_called++;
    reentry_ok = ok;
    pthread_mutex_unlock(&fault_m);
}

static int run_reentry(void)
{
    hts_tpool *pool = hts_tpool_init(1);
    hts_tpool_process *q = pool ? hts_tpool_process_init(pool, 2, 0) : NULL;
    int ok = pool && q;
    pthread_t watchdog;
    int watchdog_started = 0;
    if (ok) {
        if (pthread_create(&watchdog, NULL, reentry_watchdog, NULL) == 0)
            watchdog_started = 1;
        else ok = 0;
    }
    if (ok) {
        reentry_q = q;
        pthread_mutex_lock(&fault_m);
        fail_result = 1;
        result_faults = 0;
        reentry_called = reentry_ok = 0;
        reentry_watchdog_done = 0;
        pthread_mutex_unlock(&fault_m);
        if (hts_tpool_dispatch3(pool, q, reentry_work, NULL, NULL,
                                reentry_cleanup, 0) < 0 ||
            hts_tpool_process_flush(q) < 0) ok = 0;
        pthread_mutex_lock(&fault_m);
        if (result_faults != 1 || reentry_called != 1 || !reentry_ok) ok = 0;
        pthread_mutex_unlock(&fault_m);
    }
    if (q) hts_tpool_process_destroy(q);
    if (pool) hts_tpool_destroy(pool);
    pthread_mutex_lock(&fault_m);
    reentry_watchdog_done = 1;
    pthread_mutex_unlock(&fault_m);
    if (watchdog_started) pthread_join(watchdog, NULL);
    if (!ok) fprintf(stderr, "same-queue cleanup flush failed\n");
    return ok ? 0 : -1;
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    if (run_case(argv[1], 0) < 0) return 1;
    if (run_case(argv[1], 1) < 0) return 1;
    if (run_case(argv[1], 2) < 0) return 1;
    if (run_reentry() < 0) return 1;
    return 0;
}

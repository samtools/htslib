/* test/test_vcf_index_boundary.c -- VCF index boundary regression test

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

/* Regression test for threaded on-the-fly VCF indexes at BGZF block edges. */
#include <config.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include "htslib/bgzf.h"
#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"

static bcf1_t *make_record(bcf_hdr_t *hdr, int pos, const char *pad)
{
    bcf1_t *rec = bcf_init();
    if (!rec) return NULL;
    rec->rid = bcf_hdr_name2id(hdr, "chr1");
    rec->pos = pos - 1;
    if (bcf_update_alleles_str(hdr, rec, "A,C") < 0 ||
        bcf_update_info_string(hdr, rec, "PAD", pad) < 0) {
        bcf_destroy(rec);
        return NULL;
    }
    return rec;
}

static int line_length(bcf_hdr_t *hdr, bcf1_t *rec)
{
    kstring_t str = {0, 0, NULL};
    int ret = vcf_format1(hdr, rec, &str) < 0 ? -1 : (int) str.l;
    free(str.s);
    return ret;
}

static int write_record(htsFile *out, bcf_hdr_t *hdr, int pos, const char *pad)
{
    bcf1_t *rec = make_record(hdr, pos, pad);
    int ret = rec ? vcf_write(out, hdr, rec) : -1;
    if (rec) bcf_destroy(rec);
    return ret;
}

static int region_count(const char *data, tbx_t *tbx, int pos,
                        char expected_pad, int expected_len)
{
    char region[64];
    snprintf(region, sizeof(region), "chr1:%d-%d", pos, pos);
    htsFile *in = hts_open(data, "r");
    hts_itr_t *itr = tbx_itr_querys(tbx, region);
    kstring_t line = {0, 0, NULL};
    int count = 0, found, actual;
    if (!in || !itr) {
        if (itr) tbx_itr_destroy(itr);
        if (in) hts_close(in);
        return -1;
    }
    while ((found = tbx_itr_next(in, tbx, itr, &line)) >= 0) {
        char *info = line.s ? strrchr(line.s, '\t') : NULL;
        if (!line.s || sscanf(line.s, "chr1\t%d", &actual) != 1 || actual != pos ||
            !strstr(line.s, "\tA\tC\t") || !info ||
            strncmp(info + 1, "PAD=", 4) != 0 ||
            (int) strlen(info + 5) != expected_len ||
            strspn(info + 5, expected_pad == 'A' ? "A" :
                   expected_pad == 'X' ? "X" : "Z") != (size_t) expected_len)
            count = -100;
        else if (count >= 0) count++;
    }
    if (found != -1) count = -1;
    free(line.s);
    tbx_itr_destroy(itr);
    if (hts_close(in) < 0) count = -1;
    return count;
}
static int verify(const char *data, const char *original, const char *fresh,
                  int expected_count, int final_pos, int final_pad,
                  int filler_pad, int append)
{
    htsFile *in = hts_open(data, "r");
    bcf_hdr_t *hdr = in ? bcf_hdr_read(in) : NULL;
    bcf1_t *rec = bcf_init();
    char *pad = NULL;
    int cap = 0, read_ret, count = 0, saw_final = 0, ok = 1;
    if (!in || !hdr || !rec) {
        if (rec) bcf_destroy(rec);
        if (hdr) bcf_hdr_destroy(hdr);
        if (in) hts_close(in);
        return -1;
    }
    while ((read_ret = bcf_read(in, hdr, rec)) >= 0) {
        count++;
        if (rec->pos + 1 == final_pos) {
            int len = bcf_get_info_string(hdr, rec, "PAD", &pad, &cap);
            if (len != final_pad) ok = 0;
            saw_final++;
        }
    }
    if (read_ret != -1 || count != expected_count || saw_final != 1) ok = 0;
    free(pad); bcf_destroy(rec); bcf_hdr_destroy(hdr);
    if (hts_close(in) < 0 || tbx_index_build2(data, fresh, 0, &tbx_conf_vcf) < 0)
        return -1;
    tbx_t *otf = tbx_index_load2(data, original);
    tbx_t *post = tbx_index_load2(data, fresh);
    uint64_t om = 0, ou = 0, pm = 0, pu = 0;
    if (!otf || !post ||
        hts_idx_get_stat(otf->idx, 0, &om, &ou) < 0 ||
        hts_idx_get_stat(post->idx, 0, &pm, &pu) < 0) ok = 0;
    int oq = otf ? region_count(data, otf, final_pos, 'A', final_pad) : -1;
    int pq = post ? region_count(data, post, final_pos, 'A', final_pad) : -1;
    int early = otf ? region_count(data, otf, 100, 'X', 1) : -1;
    int early_post = post ? region_count(data, post, 100, 'X', 1) : -1;
    int middle = filler_pad && otf ? region_count(data, otf, 100000, 'A', filler_pad) : 1;
    int middle_post = filler_pad && post ? region_count(data, post, 100000, 'A', filler_pad) : 1;
    int late = append && otf ? region_count(data, otf, 400000, 'Z', 1) : 1;
    int late_post = append && post ? region_count(data, post, 400000, 'Z', 1) : 1;
    printf("records=%d original=%llu fresh=%llu query=%d/%d final=%d\n",
           count, (unsigned long long) om, (unsigned long long) pm,
           oq, pq, final_pos);
    if (om != (uint64_t) expected_count || pm != (uint64_t) expected_count ||
        ou != 0 || pu != 0 ||
        oq != 1 || pq != 1 || early != 1 || early_post != 1 ||
        middle != 1 || middle_post != 1 || late != 1 || late_post != 1) ok = 0;
    if (otf) tbx_destroy(otf);
    if (post) tbx_destroy(post);
    return ok ? 0 : -1;
}

static int run_case(const char *prefix, const char *name, int threads,
                    int large_blocks, int adjust, int append, int midflush,
                    int level0)
{
    char data[4096], original[sizeof data + sizeof ".tbi"],
         fresh[sizeof data + sizeof ".fresh.tbi"];
    int n = snprintf(data, sizeof(data), "%s-%s.vcf.gz", prefix, name);
    if (n < 0 || (size_t) n >= sizeof(data)) return -1;
    n = snprintf(original, sizeof(original), "%s.tbi", data);
    if (n < 0 || (size_t) n >= sizeof(original)) return -1;
    n = snprintf(fresh, sizeof(fresh), "%s.fresh.tbi", data);
    if (n < 0 || (size_t) n >= sizeof(fresh)) return -1;
    int ok = 1, count = 0, final_pos = 200000, final_pad = 0, filler_pad = 0;
    bcf_hdr_t *hdr = bcf_hdr_init("w");
    if (!hdr ||
        bcf_hdr_append(hdr, "##contig=<ID=chr1,length=1000000>") < 0 ||
        bcf_hdr_append(hdr, "##INFO=<ID=PAD,Number=1,Type=String,Description=\"Padding\">") < 0 ||
        bcf_hdr_sync(hdr) < 0) {
        if (hdr) bcf_hdr_destroy(hdr);
        return -1;
    }
    htsFile *out = hts_open(data, level0 ? "wz0" : "wz");
    if (!out) {
        bcf_hdr_destroy(hdr);
        remove(data);
        return -1;
    }
    if ((threads && hts_set_threads(out, threads) < 0) ||
        bcf_hdr_write(out, hdr) < 0 || bcf_idx_init(out, hdr, 0, original) < 0)
        ok = 0;
    if (ok && write_record(out, hdr, 100, "X") == 0) count++;
    else ok = 0;
    bcf1_t *final = make_record(hdr, final_pos, "A");
    int base = final ? line_length(hdr, final) : -1;
    char *padding = malloc(BGZF_BLOCK_SIZE * 3);
    if (!padding || base < 0) ok = 0;
    if (ok && large_blocks) {
        int target = large_blocks * BGZF_BLOCK_SIZE + adjust;
        final_pad = target - base + 1;
        if (final_pad < 1 || final_pad >= BGZF_BLOCK_SIZE * 3) ok = 0;
        if (ok) {
            memset(padding, 'A', final_pad); padding[final_pad] = 0;
            if (bcf_update_info_string(hdr, final, "PAD", padding) < 0 ||
                line_length(hdr, final) != target || vcf_write(out, hdr, final) < 0)
                ok = 0;
            else count++;
        }
    } else if (ok) {
        int pos = 200;
        while ((bgzf_tell(out->fp.bgzf) & 0xffff) < 60000 && pos < 10000) {
            if (write_record(out, hdr, pos++, "X") < 0) { ok = 0; break; }
            count++;
        }
        int current = bgzf_tell(out->fp.bgzf) & 0xffff;
        int fill = BGZF_BLOCK_SIZE - base - current + adjust;
        bcf1_t *filler = make_record(hdr, 100000, "A");
        int filler_base = filler ? line_length(hdr, filler) : -1;
        int fill_pad = fill - filler_base + 1;
        filler_pad = fill_pad;
        if (!filler || fill_pad < 1 || fill_pad >= BGZF_BLOCK_SIZE) ok = 0;
        if (ok) {
            memset(padding, 'A', fill_pad); padding[fill_pad] = 0;
            if (bcf_update_info_string(hdr, filler, "PAD", padding) < 0 ||
                line_length(hdr, filler) != fill || vcf_write(out, hdr, filler) < 0 ||
                vcf_write(out, hdr, final) < 0) ok = 0;
            else count += 2;
            final_pad = 1;
        }
        if (filler) bcf_destroy(filler);
    }
    if (ok && adjust == 0 && (bgzf_tell(out->fp.bgzf) & 0xffff) != 0) ok = 0;
    if (ok && midflush && bgzf_flush(out->fp.bgzf) < 0) ok = 0;
    if (ok && append) {
        if (write_record(out, hdr, 400000, "Z") < 0) ok = 0;
        else count++;
    }
    if (ok && bcf_idx_save(out) < 0) ok = 0;
    if (hts_close(out) < 0) ok = 0;
    if (ok && verify(data, original, fresh, count, final_pos, final_pad, filler_pad, append) < 0)
        ok = 0;
    if (final) bcf_destroy(final);
    bcf_hdr_destroy(hdr); free(padding);
    int rd = remove(data), ro = remove(original), rf = remove(fresh);
    if (ok && (rd < 0 || ro < 0 || rf < 0)) ok = 0;
    printf("%s: %s\n", name, ok ? "PASS" : "FAIL");
    return ok ? 0 : -1;
}

int main(int argc, char **argv)
{
    if (argc != 2) { fprintf(stderr, "usage: %s scratch-prefix\n", argv[0]); return 2; }
    int fail = 0;
    fail |= run_case(argv[1], "large1", 2, 1, 0, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "large2", 2, 2, 0, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "small", 2, 0, 0, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "small-before", 2, 0, -1, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "small-after", 2, 0, 1, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "large-before", 2, 1, -1, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "large-after", 2, 1, 1, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "midflush", 2, 0, 0, 1, 1, 0) < 0;
    fail |= run_case(argv[1], "one-worker", 1, 0, 0, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "no-workers", 0, 0, 0, 0, 0, 0) < 0;
    fail |= run_case(argv[1], "level-zero", 2, 0, 0, 0, 0, 1) < 0;
    return fail ? 1 : 0;
}

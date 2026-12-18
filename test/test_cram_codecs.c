/*  test/test_cram_codecs.c -- Test CRAM codec decoders on malformed streams.

    Copyright (C) 2026 Mohammed Adib.

    Author: Mohammed Adib <adib@bugqore.com>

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
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.  */

#include <config.h>

#include <stdio.h>
#include <stdint.h>
#include <string.h>

// For the decoders themselves, which are not part of the public API.
#include "../cram/cram_codecs.c"

// Decode a single E_GAMMA value from a CORE block holding the given bits.
static int gamma_decode(unsigned char *data, size_t len, int32_t *val) {
    cram_block blk;
    cram_codec c;
    int out_size = 1;

    memset(&blk, 0, sizeof(blk));
    blk.data = data;
    blk.alloc = len;
    blk.uncomp_size = len;
    blk.bit = 7;

    memset(&c, 0, sizeof(c));
    c.u.gamma.offset = 0;

    return cram_gamma_decode(NULL, &c, &blk, (char *) val, &out_size);
}

static int test_gamma(void) {
    // 30 zero bits, a 1 bit, then 30 zero bits: the largest value the
    // int accumulator in cram_gamma_decode() can hold.
    unsigned char ok[8]  = { 0, 0, 0, 0x02, 0, 0, 0, 0 };
    // 31 zero bits, a 1 bit, then 32 further bits: one bit too long.
    unsigned char bad[8] = { 0, 0, 0, 0x01, 0, 0, 0, 0 };
    int32_t val = 0;

    if (gamma_decode(ok, sizeof(ok), &val) != 0 || val != (1 << 30)) {
        fprintf(stderr, "cram_gamma_decode() mis-decoded a 30 bit prefix, "
                "got %d\n", val);
        return 1;
    }

    if (gamma_decode(bad, sizeof(bad), &val) == 0) {
        fprintf(stderr, "cram_gamma_decode() accepted a 31 bit prefix, "
                "got %d\n", val);
        return 1;
    }

    return 0;
}

int main(void) {
    int fail = 0;
    enum htsLogLevel logging = hts_get_log_level();

    hts_set_log_level(HTS_LOG_OFF);
    fail |= test_gamma();
    hts_set_log_level(logging);

    return fail;
}

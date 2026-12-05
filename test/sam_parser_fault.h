#include <config.h>
#include <stdlib.h>

void *sam_parser_test_calloc(size_t count, size_t size, const char *function);
#define calloc(count, size) sam_parser_test_calloc(count, size, __func__)

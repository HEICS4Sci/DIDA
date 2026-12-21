/* Optional validation only. The digest is computed outside the SDK timer. */
#include <openssl/sha.h>
#include <stdio.h>
#include <stdlib.h>

void dida_trace_slice(int seq, int rank, int tx, int peer, const void *data, size_t bytes)
{
    unsigned char digest[SHA256_DIGEST_LENGTH];
    char text[2 * SHA256_DIGEST_LENGTH + 1];
    if (!SHA256(data, bytes, digest)) abort();
    for (int i = 0; i < SHA256_DIGEST_LENGTH; ++i)
        snprintf(text + 2*i, 3, "%02x", digest[i]);
    fprintf(stderr, "[fe-slice] %d %d %d %d %zu %s\n", seq, rank, tx, peer, bytes, text);
}

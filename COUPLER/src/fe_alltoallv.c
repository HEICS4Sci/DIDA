/* One private socket per native MPI rank, inherited from the DIDA launcher.
 * All integer fields are host-order int64. No data crosses nodes here. */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <sys/socket.h>

static int transfer(int fd, void *data, size_t n, int sending)
{
    unsigned char *ptr = data;
    while (n) {
        ssize_t done = sending ? send(fd, ptr, n, MSG_NOSIGNAL) : recv(fd, ptr, n, 0);
        if (done < 0 && errno == EINTR) continue;
        if (done <= 0) return -1;
        n -= (size_t)done;
        ptr += done;
    }
    return 0;
}

int dida_fe_alltoallv(int rank, int size, int sending, int width, int peers,
                     int64_t *counts, void *buf, int64_t elements)
{
    const char *value = getenv("DIDA_ALLTOALLV_FD");
    char *end;
    if (!value || !*value || (width != 4 && width != 8) || elements < 0 ||
        (uint64_t)elements > SIZE_MAX / width || peers < 1) return -1;
    long fd = strtol(value, &end, 10);
    if (*end || fd < 3 || fd > INT_MAX) return -1;
    int64_t header[] = {rank, size, sending, width, peers, elements};
    int64_t ack;
    if (transfer(fd, header, sizeof header, 1) ||
        transfer(fd, counts, peers * sizeof *counts, 1) ||
        (sending && transfer(fd, buf, elements * width, 1)) ||
        transfer(fd, &ack, sizeof ack, 0) || ack != elements) return -1;
    return sending ? 0 : transfer(fd, buf, elements * width, 0);
}

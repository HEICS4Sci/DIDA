#include <errno.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>

/*
 * mkdir_p_f - Fortran-callable recursive mkdir (equivalent to mkdir -p)
 *
 * Parameters:
 *   path    - null-terminated C string (Fortran side must append C_NULL_CHAR)
 *   pathlen - length of the string (unused, kept for potential future use)
 *
 * Returns: 0 on success, -1 on failure
 *
 * Safe under MPI concurrency: EEXIST from a racing mkdir() is silently ignored.
 */
int mkdir_p_f(const char *path, int pathlen)
{
    char buf[4096];
    const mode_t mode = 0755;
    size_t len;

    (void)pathlen;

    if (!path)
        return -1;

    len = strlen(path);
    if (len == 0 || len >= sizeof(buf))
        return -1;

    memcpy(buf, path, len + 1);

    for (char *p = buf + 1; *p; p++) {
        if (*p == '/') {
            *p = '\0';
            if (mkdir(buf, mode) != 0 && errno != EEXIST)
                return -1;
            *p = '/';
        }
    }

    if (mkdir(buf, mode) != 0 && errno != EEXIST)
        return -1;

    return 0;
}

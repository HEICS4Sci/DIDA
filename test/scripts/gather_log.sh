find . -maxdepth 2 -type f \( \
    -name "timing*" -o \
    -name "log*" -o \
    -name "dida.summary" -o \
    -name "namelists.input" \
\) ! -name "log.tar.gz" -print0 \
| tar --null -T - -cf - \
| pigz -p 32 > log.tar.gz
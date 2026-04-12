#!/bin/bash
# 在 test/ 下执行；需已 export DIDA_PLATFORM（如 source 仓库 sourceme）。
# 用法: cd test && ./batch_run.sh

# --- f ---
sh run.sh f2368-n2398 namelists/perf-test/f/f2368-n2398.input
sh run.sh f3328-n3958 namelists/perf-test/f/f3328-n3958.input
sh run.sh f4032-n5252 namelists/perf-test/f/f4032-n5252.input
sh run.sh f6912-n11682 namelists/perf-test/f/f6912-n11682.input
sh run.sh f8832-n16752 namelists/perf-test/f/f8832-n16752.input
sh run.sh f10240-n20890 namelists/perf-test/f/f10240-n20890.input
sh run.sh imbalance3328-n19333 namelists/perf-test/f/imbalance3328-n19333.input
sh run.sh imbalance6912-n19557 namelists/perf-test/f/imbalance6912-n19557.input
sh run.sh imbalance10240-n19765 namelists/perf-test/f/imbalance10240-n19765.input

# --- f-wobs ---
sh run.sh f2368-n2398-wobs namelists/perf-test/f-wobs/f2368-n2398.input
sh run.sh f3328-n3958-wobs namelists/perf-test/f-wobs/f3328-n3958.input
sh run.sh f4032-n5252-wobs namelists/perf-test/f-wobs/f4032-n5252.input
sh run.sh f6912-n11682-wobs namelists/perf-test/f-wobs/f6912-n11682.input
sh run.sh f8832-n16752-wobs namelists/perf-test/f-wobs/f8832-n16752.input
sh run.sh f10240-n20890-wobs namelists/perf-test/f-wobs/f10240-n20890.input
sh run.sh imbalance3328-n19333-wobs namelists/perf-test/f-wobs/imbalance3328-n19333.input
sh run.sh imbalance6912-n19557-wobs namelists/perf-test/f-wobs/imbalance6912-n19557.input
sh run.sh imbalance10240-n19765-wobs namelists/perf-test/f-wobs/imbalance10240-n19765.input

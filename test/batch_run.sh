#!/bin/bash
# 在 test/ 下执行；需已 export DIDA_PLATFORM（如 source 仓库 sourceme）。
# 用法: cd test && ./batch_run.sh

# --- f ---
sh run.sh f2368-n2398 namelists/perf-test/f/f2368-n2398.input
sh run.sh f3328-n3958 namelists/perf-test/f/f3328-n3958.input
sh run.sh f4032-n5252 namelists/perf-test/f/f4032-n5252.input
sh run.sh f6912-n11682 namelists/perf-test/f/f6912-n11682.input
sh run.sh f8832-n16752 namelists/perf-test/f/f8832-n16752.input
sh run.sh 3-4-10240-n16840 namelists/perf-test/f/3-4-10240-n16840.input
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
sh run.sh 3-4-10240-n16840-wobs namelists/perf-test/f-wobs/3-4-10240-n16840.input
sh run.sh f10240-n20890-wobs namelists/perf-test/f-wobs/f10240-n20890.input

sh run.sh imbalance3328-n19333-wobs namelists/perf-test/f-wobs/imbalance3328-n19333.input
sh run.sh imbalance6912-n19557-wobs namelists/perf-test/f-wobs/imbalance6912-n19557.input
sh run.sh imbalance10240-n19765-wobs namelists/perf-test/f-wobs/imbalance10240-n19765.input

# --- f-wobs-out (da_output_enabled = .true.) ---
sh run.sh f2368-n2398-wobs-out namelists/perf-test/f-wobs-out/f2368-n2398.input
sh run.sh f3328-n3958-wobs-out namelists/perf-test/f-wobs-out/f3328-n3958.input
sh run.sh f4032-n5252-wobs-out namelists/perf-test/f-wobs-out/f4032-n5252.input
sh run.sh f6912-n11682-wobs-out namelists/perf-test/f-wobs-out/f6912-n11682.input
sh run.sh f8832-n16752-wobs-out namelists/perf-test/f-wobs-out/f8832-n16752.input
sh run.sh 3-4-10240-n16840-wobs-out namelists/perf-test/f-wobs-out/3-4-10240-n16840.input
sh run.sh f10240-n20890-wobs-out namelists/perf-test/f-wobs-out/f10240-n20890.input
sh run.sh imbalance3328-n19333-wobs-out namelists/perf-test/f-wobs-out/imbalance3328-n19333.input
sh run.sh imbalance6912-n19557-wobs-out namelists/perf-test/f-wobs-out/imbalance6912-n19557.input
sh run.sh imbalance10240-n19765-wobs-out namelists/perf-test/f-wobs-out/imbalance10240-n19765.input

# --- f-wobs-collect (da_collect_matrix = .true.) ---
sh run.sh f2368-n2398-wobs-collect namelists/perf-test/f-wobs-collect/f2368-n2398.input
sh run.sh f3328-n3958-wobs-collect namelists/perf-test/f-wobs-collect/f3328-n3958.input
sh run.sh f4032-n5252-wobs-collect namelists/perf-test/f-wobs-collect/f4032-n5252.input
sh run.sh f6912-n11682-wobs-collect namelists/perf-test/f-wobs-collect/f6912-n11682.input
sh run.sh f8832-n16752-wobs-collect namelists/perf-test/f-wobs-collect/f8832-n16752.input
sh run.sh 3-4-10240-n16840-wobs-collect namelists/perf-test/f-wobs-collect/3-4-10240-n16840.input
sh run.sh f10240-n20890-wobs-collect namelists/perf-test/f-wobs-collect/f10240-n20890.input
sh run.sh imbalance3328-n19333-wobs-collect namelists/perf-test/f-wobs-collect/imbalance3328-n19333.input
sh run.sh imbalance6912-n19557-wobs-collect namelists/perf-test/f-wobs-collect/imbalance6912-n19557.input
sh run.sh imbalance10240-n19765-wobs-collect namelists/perf-test/f-wobs-collect/imbalance10240-n19765.input

# --- f-wobs-collect-output (da_collect_matrix = .true., da_output_enabled = .false.) ---
sh run.sh f2368-n2398-wobs-collect-output namelists/perf-test/f-wobs-collect-output/f2368-n2398.input
sh run.sh f3328-n3958-wobs-collect-output namelists/perf-test/f-wobs-collect-output/f3328-n3958.input
sh run.sh f4032-n5252-wobs-collect-output namelists/perf-test/f-wobs-collect-output/f4032-n5252.input
sh run.sh f6912-n11682-wobs-collect-output namelists/perf-test/f-wobs-collect-output/f6912-n11682.input
sh run.sh f8832-n16752-wobs-collect-output namelists/perf-test/f-wobs-collect-output/f8832-n16752.input
sh run.sh 3-4-10240-n16840-wobs-collect-output namelists/perf-test/f-wobs-collect-output/3-4-10240-n16840.input
sh run.sh f10240-n20890-wobs-collect-output namelists/perf-test/f-wobs-collect-output/f10240-n20890.input
sh run.sh imbalance3328-n19333-wobs-collect-output namelists/perf-test/f-wobs-collect-output/imbalance3328-n19333.input
sh run.sh imbalance6912-n19557-wobs-collect-output namelists/perf-test/f-wobs-collect-output/imbalance6912-n19557.input
sh run.sh imbalance10240-n19765-wobs-collect-output namelists/perf-test/f-wobs-collect-output/imbalance10240-n19765.input

sh run.sh strong-8832-n2802-wobs namelists/perf-test/strong-8832/strong-8832-n2802.input
sh run.sh strong-8832-n4302-wobs namelists/perf-test/strong-8832/strong-8832-n4302.input
sh run.sh strong-8832-n5552-wobs namelists/perf-test/strong-8832/strong-8832-n5552.input
sh run.sh strong-8832-n11802-wobs namelists/perf-test/strong-8832/strong-8832-n11802.input
sh run.sh strong-8832-n16752-wobs namelists/perf-test/strong-8832/strong-8832-n16752.input

sh run.sh strong-10240-n2890-wobs namelists/perf-test/strong-10240/strong-10240-n2890.input
sh run.sh strong-10240-n4390-wobs namelists/perf-test/strong-10240/strong-10240-n4390.input
sh run.sh strong-10240-n5640-wobs namelists/perf-test/strong-10240/strong-10240-n5640.input
sh run.sh strong-10240-n11890-wobs namelists/perf-test/strong-10240/strong-10240-n11890.input
sh run.sh strong-10240-n16840-wobs namelists/perf-test/strong-10240/strong-10240-n16840.input
sh run.sh strong-10240-n19765-wobs namelists/perf-test/strong-10240/strong-10240-n19765.input


# step1 
# sh run.sh f4032-n5252-wobs-collect namelists/perf-test/f-wobs-collect/f4032-n5252.input
# sh run.sh f6912-n11682-wobs-collect namelists/perf-test/f-wobs-collect/f6912-n11682.input
sh run.sh strong-10240-n2890-wobs namelists/perf-test/strong-10240/strong-10240-n2890.input

# step2
# sh run.sh f8832-n16752-wobs-collect namelists/perf-test/f-wobs-collect/f8832-n16752.input

# step3
sh run.sh strong-10240-n5640-wobs namelists/perf-test/strong-10240/strong-10240-n5640.input
sh run.sh strong-10240-n11890-wobs namelists/perf-test/strong-10240/strong-10240-n11890.input

# step4
sh run.sh strong-10240-n19765-wobs namelists/perf-test/strong-10240/strong-10240-n19765.input

# misc
# sh run.sh f2368-n2398-wobs namelists/perf-test/f-wobs/f2368-n2398.input
sh run.sh f3328-n3958-wobs namelists/perf-test/f-wobs/f3328-n3958.input

sh run.sh strong-10240-n16840-wobs namelists/perf-test/strong-10240/strong-10240-n16840.input
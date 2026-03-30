#!/bin/bash

# --- s210 ---
sh run.sh s210-200 namelists/perf-test/s210/200.input
sh run.sh s210-300 namelists/perf-test/s210/300.input
sh run.sh s210-500 namelists/perf-test/s210/500.input
sh run.sh s210-850 namelists/perf-test/s210/850.input
sh run.sh s210-1400 namelists/perf-test/s210/1400.input
sh run.sh s210-2200 namelists/perf-test/s210/2200.input
sh run.sh s210-3650 namelists/perf-test/s210/3650.input
sh run.sh s210-5300 namelists/perf-test/s210/5300.input
sh run.sh s210-7700 namelists/perf-test/s210/7700.input
sh run.sh s210-10250 namelists/perf-test/s210/10250.input

# --- s264 ---
sh run.sh s264-200 namelists/perf-test/s264/200.input
sh run.sh s264-300 namelists/perf-test/s264/300.input
sh run.sh s264-500 namelists/perf-test/s264/500.input
sh run.sh s264-850 namelists/perf-test/s264/850.input
sh run.sh s264-1400 namelists/perf-test/s264/1400.input
sh run.sh s264-2200 namelists/perf-test/s264/2200.input
sh run.sh s264-3650 namelists/perf-test/s264/3650.input
sh run.sh s264-5300 namelists/perf-test/s264/5300.input
sh run.sh s264-7700 namelists/perf-test/s264/7700.input
sh run.sh s264-10250 namelists/perf-test/s264/10250.input

sh run.sh s264-5300.1 namelists/perf-test/s264/5300.input
sh run.sh s264-5300.2 namelists/perf-test/s264/5300.input
sh run.sh s264-3650.lon-skip namelists/perf-test/s264/3650-lon-skip.input
sh run.sh s264-5300.lon-skip namelists/perf-test/s264/5300-lon-skip.input

# --- s312 ---
sh run.sh s312-200 namelists/perf-test/s312/200.input
sh run.sh s312-300 namelists/perf-test/s312/300.input
sh run.sh s312-500 namelists/perf-test/s312/500.input
sh run.sh s312-850 namelists/perf-test/s312/850.input
sh run.sh s312-1400 namelists/perf-test/s312/1400.input
sh run.sh s312-2200 namelists/perf-test/s312/2200.input
sh run.sh s312-3650 namelists/perf-test/s312/3650.input
sh run.sh s312-5300 namelists/perf-test/s312/5300.input
sh run.sh s312-7700 namelists/perf-test/s312/7700.input
sh run.sh s312-10250 namelists/perf-test/s312/10250.input

# --- strong-s264-2200 (strong scaling: fixed ens=2200, varying LETKF procs) ---
sh run.sh strong-s264-2200-l4224 namelists/perf-test/strong-s264-2200/l4224.input
sh run.sh strong-s264-2200-l6336 namelists/perf-test/strong-s264-2200/l6336.input
sh run.sh strong-s264-2200-l10560 namelists/perf-test/strong-s264-2200/l10560.input
sh run.sh strong-s264-2200-l18000 namelists/perf-test/strong-s264-2200/l18000.input
sh run.sh strong-s264-2200-l29664 namelists/perf-test/strong-s264-2200/l29664.input
sh run.sh strong-s264-2200-l46368 namelists/perf-test/strong-s264-2200/l46368.input

# --- strong-s264-3650 (strong scaling: fixed ens=3650, varying LETKF procs) ---
sh run.sh strong-s264-3650-l4224 namelists/perf-test/strong-s264-3650/l4224.input
sh run.sh strong-s264-3650-l6336 namelists/perf-test/strong-s264-3650/l6336.input
sh run.sh strong-s264-3650-l10560 namelists/perf-test/strong-s264-3650/l10560.input
sh run.sh strong-s264-3650-l18000 namelists/perf-test/strong-s264-3650/l18000.input
sh run.sh strong-s264-3650-l29664 namelists/perf-test/strong-s264-3650/l29664.input
sh run.sh strong-s264-3650-l46368 namelists/perf-test/strong-s264-3650/l46368.input
sh run.sh strong-s264-3650-l77040 namelists/perf-test/strong-s264-3650/l77040.input

# --- strong-s264-5300 (strong scaling: fixed ens=5300, varying LETKF procs) ---
sh run.sh strong-s264-5300-l4224 namelists/perf-test/strong-s264-5300/l4224.input
sh run.sh strong-s264-5300-l6336 namelists/perf-test/strong-s264-5300/l6336.input
sh run.sh strong-s264-5300-l10560 namelists/perf-test/strong-s264-5300/l10560.input
sh run.sh strong-s264-5300-l18000 namelists/perf-test/strong-s264-5300/l18000.input
sh run.sh strong-s264-5300-l29664 namelists/perf-test/strong-s264-5300/l29664.input
sh run.sh strong-s264-5300-l46368 namelists/perf-test/strong-s264-5300/l46368.input
sh run.sh strong-s264-5300-l77040 namelists/perf-test/strong-s264-5300/l77040.input
sh run.sh strong-s264-5300-l111840 namelists/perf-test/strong-s264-5300/l111840.input

# Native FE alltoallv in DIDA on LingSheng

This experiment runs two 100 km FengWu cycles with a 16-member ensemble.
DA and NN are two MPI executables within one CoupledTask. Each task has
16 ranks on its own node. The same DIDA binary and SHM backend serve all arms.

| Directory | DIDA_FE_EXCHANGE | DIDA_FE_ALGORITHM | Field exchange |
| --- | --- | --- | --- |
| direct | alltoallv | direct | Native FE direct transfers |
| gtc3 | alltoallv | gtc3 | Native FE three-stage forwarding |
| a2a | a2a | ignored | One FE put/get pair per nonempty intersection |

The gtc3 arm uses the FE routing algorithm. The separate DIDA switch
`DIDA_FE_EXCHANGE=gtc3` selects the GTC library and is outside this comparison.

## Data path

DIDA publishes the two decompositions using ordinary FE metadata keys and
computes intersections locally. For each direction the Fortran coupler packs
one flat buffer, supplies the element counts in peer rank order and invokes
`fe_client%alltoallv` once per rank. The SDK owns group discovery, offsets,
plan reuse and completion. Each rank retains its client until shutdown.
The rank wrapper directly execs dida.exe in all arms. Python launches FE,
samples process affinity and checks results. No Python adapter handles fields.

## Reproducing the run

1. Prepare a clean FE source export under `~/FE-native-01`. On a compute
   node with the KP toolchain, run the native SDK build script with
   `--output-dir "$HOME/FE-native-01/.runs/fe-sdk"` and
   `--hiredis-source "$HOME/gtc3-exp/hiredis"`. Use the same compiler
   family for this library and DIDA. Keep the existing gate venv and
   `gtc3-exp/probe.py` available to the job.
2. Locally run `python prepare_launch.py /path/to/FusionEngine launch.tar`.
   The coupled launcher comes from FE 97744ae. The script lowers NN's requested
   memory by 1 MiB to break the scheduler tie and place DA first. All runs have
   identical memory requests. Upload the archive and extract into
   `~/FE-native-01/launch`. Link its `src` to the current FE source tree.
3. Under `~/DIDA-master/build-fe-native01`, stage the committed DIDA
   COUPLER and test/fe_alltoallv directories with the same remaining source,
   libraries and test scripts as the KP installation. The namelist and fixed
   reference directory are specified in run.sh. Keep existing build trees
   separate. Build with `DIDA_FE_AUDIT=ON` for per-slice SHA-256 checks.
   This option links libcrypto and adds work outside the SDK timers.
4. Submit from the new test/fe_alltoallv directory. For the second command
   supply an idle pair of 608-core nodes verified with `dnode -l` to be in the
   same topology unit. Check that build.out contains BUILD_OK first.

```bash
cd ~/DIDA-master/build-fe-native01/test/fe_alltoallv
source ~/DIDA-master/kp.sourceme
dsub -q q_hpcapp -nn 1 --mpi hmpi -R 'cpu=36;mem=60G' --replica 1 \
  -n native-build -oo "$PWD/build.out" -eo "$PWD/build.err" bash "$PWD/build.sh"
```

```bash
source ~/DIDA-master/kp.sourceme
tag=$(date +%H%M%S)
dsub -x job -q q_hpcapp -nn 2 -nl "${PAIR:?set the two approved nodes}" \
  --mpi hmpi -R 'cpu=580;mem=200G' --replica 2 -n fe-native3 \
  -oo "$PWD/$tag.out" -eo "$PWD/$tag.err" "$PWD/run.sh"
```

## Acceptance

The allocation's SSH tree starts the coordinator on compute CPUs. HMPI is
restricted to the local host of each FE task. DA runs on the first sorted host,
NN on the second. Local rank r must have NUMA domain r and CPUs
38r through 38r+35. The wrapper rejects a mismatch before exec. The external
probe checks the sampled OpenMP thread placement in all nine trials.

The three serial rotations put each algorithm in each position once. Check
both Donau exit codes, all nine launch return codes, the job's audit.json and
each round's fields-JOBID.json. Each arm must have clean FE shutdown, 64
bitwise-matching output files, four exchanges of 144703488 bytes each, and
1024 matching send/receive SHA-256 pairs. Both collective methods must use
generations 1, 2, 1, 2. The per-rank [fe-native] and [fe-pairs] timers include
waiting for peers. A put may return before the peer consumes its key.
Compare complete DIDA phases as well as the measured SDK calls.

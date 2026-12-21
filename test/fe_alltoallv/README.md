# DIDA live alltoallv test on LingSheng

This experiment uses the 100 km, 16-member FengWu two-cycle case. DA and NN
are separate native MPI programs, each with 16 ranks. FE places one program
on each of two whole nodes. The programs keep the original FE native SDK
for layout metadata. Field transfers use one persistent Python adapter per
native rank when `DIDA_FE_EXCHANGE=alltoallv`. The default path is unchanged.

## Data path

1. DIDA obtains the peer decomposition from the same metadata as the
   per-pair path. It packs each peer's intersection in the existing Fortran
   element order. Counts are in elements, offsets are prefix sums.
2. The rank wrapper starts the adapter before entering MPI. The original
   process becomes `dida.exe` and keeps its CPU affinity and MPI identity.
   A private Unix socket carries six int64 fields (rank, size, TX flag,
   element width, peers, elements), int64 peer counts and the local field.
   The child acknowledges the element count and sends back a received field.
3. The adapter reconstructs the SHM connection and CoupledTask scope from
   the native environment. Program-mode ranks have no automatic collective
   binding in FE ffa934d. The adapter uses FE's internal task_data_clients
   with role sizes from the namelist launcher, validating them against MPI.
   It calls the public `client.alltoallv` with `direct` or `gtc3`. The test
   reads internal plan objects solely to check stage count and reuse.
4. Every rank logs the peer counts and SHA-256 of each slice. The test checks
   the counts, hashes and generation sequence 1, 2, 1, 2. The final cycle
   ends at DA to NN. The follower parks until FE stops it.

This is a Linux integration test, with SHM, a fixed two-task layout and a
32-peer limit inherited from the DIDA pair path. The adapter adds process
startup, socket copies and hash computation. Its timings cannot be used as
native collective SDK measurements. Only the call to alltoallv is timed by
the child. A receiver can spend much of it waiting for the producer.

## Pinned inputs

- DIDA base 3e05b7b under `~/DIDA-master`, including `kp.sourceme`,
  the two-cycle FE namelist and the available 100 km input/model files.
- The separate DIDA build root `~/DIDA-master/build-fe-a2av-ffa934d`
  contains the updated COUPLER tree. The unchanged source directories,
  compile script, configuration and test/scripts come from the base tree.
  Keep the normal DIDA build and original executable intact. Stage this
  test directory at `~/DIDA-master/test/fe_alltoallv`.
- Under `~/FusionEngine-a2av-ffa934d` the runtime subdirectory contains
  FE ffa934d. The launch subdirectory contains the coupled example
  `examples/dida_lingsheng` from 97744ae with `launch/src` linked to
  `runtime/src`. The native SDK under `~/gtc3-exp/.runs/fe-sdk` also comes
  from 97744ae. The native transport sources match the new runtime.
- The scripts use `~/fusionengine-gate-venv/bin/python`,
  `~/gtc3-exp/probe.py` and the original two-cycle native GTC output from
  `~/gtc3-exp/run-2626224-two/gtc-r1/letkf_output_nc_to_bin`.

## Running the staged case

Stage only committed files from the development checkout, preserving LF.
Run these commands on the login node. The build and tests execute in Donau
allocations. Wait for the build job to succeed before submitting the run.

```bash
cd ~/DIDA-master/test/fe_alltoallv
source ~/DIDA-master/kp.sourceme
dsub -q q_hpcapp -nn 1 --mpi hmpi -R 'cpu=36;mem=60G' --replica 1 \
  -n fe-a2av-build -oo "$PWD/build.out" -eo "$PWD/build.err" "$PWD/build.sh"
```

```bash
cd ~/DIDA-master/test/fe_alltoallv
source ~/DIDA-master/kp.sourceme
tag=$(date +%H%M%S)
dsub -x job -q q_hpcapp -nn 2 --mpi hmpi -R 'cpu=580;mem=200G' --replica 2 \
  -n fe-dida-a2av -oo "$PWD/$tag.out" -eo "$PWD/$tag.err" "$PWD/run.sh"
```

The launch script reads only the granted nodes. The batch shell may be on
the service CPUs, so both FE replicas start on the allocation's SSH tree.
The HMPI wrapper checks the FE hostfile against local interfaces before
using isolated launch. This only works when each MPI world fits one node.

Check `djob -l JOB_ID` for both exit codes, then read `run-JOB_ID/audit.json`
and `run-JOB_ID/exchanges.json`. Each arm must also have a successful FE
cleanup in `fe-diagnostics.json`. A placement mismatch invalidates timing
comparisons even if the files and all transmitted slices are correct.

# Paired P2P sweep on Lingsheng

Build with `test/dragonhpc/build.sh paired` inside a Donau allocation.
The example uses the same site paths, FE installation, Dragon 0.15.0 and
native four-cycle reference as `paired.sh`. Submit from the DIDA root with

```bash
source ~/DIDA-master/kp.sourceme
bash test/dragonhpc/paired_submit.sh --sweep
```

The default two serial orders are `LBEQD` and `DQEBL` in one allocation.
Explicit orders may follow `--sweep`. Specify `PAIR_LIMIT` in seconds if needed.

| Arm | Runtime policy |
|---|---|
| L | DDict, PUT selects the sender's local manager and POP selects the peer manager |
| D | DDict, normal key routing |
| B | Queue, flush disabled |
| Q | Queue, flush enabled |
| E | FE per-rank put_tensor and consuming get_tensor |

Each arm first runs the unchanged four-cycle DIDA workload. Its original
`[pair-time]` records contain only application blocks. Before closing the
clients, the two MPI groups exchange independent test data at 1, 2, 4, 8 and
16 active ranks per side. The second round uses descending widths. At width
K, ranks 0 through K-1 send one 552 KiB block per peer. Other ranks participate
only in local barriers. Round-trip volume is 2 × K² × 565248 bytes. Payloads
vary with direction, step, source, destination and array index. The receiver
compares all FP32 bit patterns before accepting a sample.

Each width uses trial 0 for warm-up and trials 1 and 2 for measurement.
NN rank 0 sends a readiness word before every trial and at the end.
`[p2p-probe]` fields are width, trial, local rank, bytes per block,
PUT start/end, GET start/end, and verification status. The two local clocks
have independent origins. Subtract the NN receive-to-reply interval from the
DA send-to-receive interval, always differencing timestamps on the same host.
In particular, include actual GET completion for buffered Queue.

The job's elapsed time and DIDA's program-wide elapsed timer include the extra
sweep. Avoid comparing these timers with runs without a sweep. Use the
application exchange records and the separate sweep records instead.
The default launcher without `--sweep` leaves the extra work disabled.

# CNC Industrial Intelligence

Jason Northrup · CNC field service and controls · AI assistance from Claude and ChatGPT

When an alarm appears three times, did the machine fail three times? When a probe reports zero deviation, did it touch the reference? These examples show how a technician can distinguish repeated observations, missing evidence and actual changes.

## Run offline with Python 3.10+

From this directory, run the demo followed by both test suites. Only the standard library is needed.

```sh
python3 replay.py
python3 cnc_checks.py
python3 -m unittest -v
```

The demo reports one observed alarm episode, an unknown state during a communications gap and a running state after replay. A valid zero passes the probe check. A +0.011 mm deviation exceeds the synthetic 0.010 mm limit before smoothing. The two suites cover 12 numerical and decision checks and five replay cases.

## Four engineering studies

| Study | Implementation and scope |
| --- | --- |
| [CNC DataBridge](replay.py) | Offline ingestion of synthetic state snapshots. Rejects extra fields and conflicting duplicate IDs. |
| [Probe compensation study](cnc_checks.py) | Preserves signed deviations and tests raw limits before updating a trend. No commands or offset writes. |
| [Multiscale physics](CNC_Design_Revision.pdf) | Pages 2-3 derive a reduced motor model and correct force, feed and uncertainty calculations. Selected formulas have numerical examples. |
| [Industrial IoT](CNC_Fleet_Monitoring.md) | Fleet design, data boundaries and pilot criteria. [Replay tests](test_replay.py) cover one simulated machine. |

## What remains open

The replay assumes a single device, one alarm category, a monotonic sequence and timestamps in seconds. Missing transitions can hide incidents. The timeout is illustrative. Observed episodes cannot determine MTBF or prove bearing wear. The service study would compare triage decisions against independent technician findings.

No hardware connection, cloud service, predictive model or production validation is included. All measurements here are synthetic. The proposed field study requires site-specific review. See also the [five-reading repeatability example](../cnc/).

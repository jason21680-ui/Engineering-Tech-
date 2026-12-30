# CNC fleet monitoring for field service

Concept by Jason Northrup, developed with assistance from Claude and ChatGPT.

**Design proposal | Single-machine offline replay included**  
Can an alarm history help a service engineer decide what to check before driving to the shop? The first test compares triage using a single alarm with triage using a timeline of events and recent maintenance. Record which recommendation matched the technician's eventual finding.

## Proposed data flow

1. A read-only collector accepts only approved status and alarm fields. Confirm available interfaces, licensing, operating system support, sampling load and event semantics for each controller and machine builder.
2. An edge queue buffers approved records during outages. Use a persistent event ID, bounded storage, retry after acknowledgement failure and duplicate suppression at ingestion. Report queue overflow and gaps explicitly.
3. A service dashboard groups related alarms, shows last contact and distinguishes a stale connection from an idle machine. A technician records the confirmed cause, action and outcome. Keep the feedback in the service record. There is no control path to the machine.

## Synthetic example

| Time (UTC) | Machine | Observation | Interpretation |
|---|---|---|---|
| 08:00 | DEMO-01 | Running | Fresh status |
| 08:02 | DEMO-01 | Alarm A17 | Open one incident |
| 08:03 | DEMO-01 | A17 still active | Same incident |
| 08:05 | DEMO-01 | Heartbeat overdue | State unknown |
| 08:08 | DEMO-01 | Buffered alarm clear at 08:06 | Backfill event history |
| 08:09 | DEMO-01 | Running | Fresh status restored |

A17 is fictional. Preserve observation time and receipt time separately. Do not infer production during the gap. A repeated sample of an active alarm counts once. A new activation after a confirmed clear counts again.

## Data boundary

Allow only a pseudonymous device ID, event ID, UTC times, state, enumerated alarm code and data-quality flag in the first demo. Reject unknown fields before storage or transmission, including debug logs. Exclude axis positions, part and program identifiers, free text, toolpaths, G-code and customer names. Even timing patterns can reveal utilization. Use synthetic data in public examples.

Before field use, agree on purpose, access, retention, deletion and revocation with the site. Require separate authorization for secondary uses. Use site-approved network segmentation, outbound authenticated TLS with managed device credentials and tenant isolation. Verify that access across tenants fails. Keep sales, benchmarking and data licensing outside the pilot.

## Pilot and acceptance tests

Start with five collectors for five simultaneous machines under a one-to-one design. Review installation, enclosure, power and network requirements with site engineering. Start with a simulated publisher and replay records before connecting equipment.

- Verify duplicate, delayed, out-of-order and missing records against a known event ledger.
- Inject a prohibited field and verify it never reaches disk, logs or the server.
- Disconnect the publisher and verify the dashboard reports unknown status. Replay the queue and compare unique counts and event times.
- Compare time to triage, incorrect recommendations and repeat visits with a documented baseline. Count outcomes for all eligible cases.
- Report data coverage separately from machine availability. Polling every 1-5 seconds can miss short transitions. Use controller event history where available and measure missed events.
- Defer OEE until good count, ideal cycle time by job and planned production time are available. Defer bearing-failure predictions until suitable measurements and independent failure records support evaluation.

## Sizing assumptions

At one envelope per machine per poll, 300 machines at five-second intervals generate 5,184,000 envelopes/day. At 400 machines and one-second intervals the figure is 34,560,000/day. Measure encoded size, index overhead, retries and retention before estimating hosting costs.

## Reference points

- [DN Solutions iDOO RMS+](https://dn-solutions.com/global/software/idoo-control.do) provides an existing monitoring baseline.
- [NIST SP 800-82 Rev. 3](https://doi.org/10.6028/NIST.SP.800-82r3) covers operational technology security.
- [OEE calculation](https://www.oee.com/calculating-oee/) defines production inputs.

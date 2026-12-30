"""Synthetic CNC events only. Times are whole seconds from the start of the run."""
from cnc_checks import evaluate, tooth_feed, sagitta

def replay(rows, now, timeout=60):
    """Single device, trusted monotonic sequence IDs, full snapshots."""
    seen = {}
    for row in rows:
        if set(row) != {"seq", "time", "state"}:
            raise ValueError("Unexpected fields")
        seq, stamp, state = row["seq"], row["time"], row["state"]
        if type(seq) is not int or seq < 1 or type(stamp) is not int or not 0 <= stamp <= now:
            raise ValueError("Invalid sequence or timestamp")
        if state not in ("running", "idle", "alarm"):
            raise ValueError("Unsupported status")
        if seq in seen and seen[seq] != (stamp, state):
            raise ValueError("Conflicting duplicate")
        seen[seq] = stamp, state
    last, status, starts = -1, "unknown", 0
    for seq in sorted(seen):
        stamp, current = seen[seq]
        if stamp < last:
            raise ValueError("Clock reversal")
        if current == "alarm" and status != "alarm":
            starts += 1
        last, status = stamp, current
    return ("unknown" if now-last > timeout else status), starts

if __name__ == "__main__":
    rows = [dict(seq=i+1,time=t,state=s) for i,(t,s) in enumerate(
        [(0,"running"), (120,"alarm"), (180,"alarm"), (360,"idle"), (540,"running")])]
    print("At 08:05", replay(rows[:3], 300))
    print("After backfill", replay(rows+[rows[1]], 540))
    for d in (0, -.005, .011):
        print("Deviation in mm", d, evaluate(d, .010, True))
    print("Feed per tooth in mm", tooth_feed(1200,6000,4))
    print("Chord error in micrometres", round(1000*sagitta(1200,10,100),6))

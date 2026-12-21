"""Validate the 16+16 two-cycle native SDK comparison from rank logs."""
import hashlib
import re


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(root, algo):
    events, slices = {}, {}
    native = algo != "a2a"
    for role in ("da", "nn"):
        for rank in range(16):
            path = root / algo / "ranklogs" / f"rank_{role}_{rank}.log"
            for line in path.read_text(errors="replace").splitlines():
                fields = line.split()
                if not fields or fields[0] not in ("[fe-native]", "[fe-pairs]", "[fe-slice]"):
                    continue
                seq = int(fields[1])
                key = role, rank, seq
                tx = int((role == "nn") == (seq % 2 == 1))
                require(1 <= seq <= 4, f"Unexpected event {path} {line}")
                if fields[0] == "[fe-slice]":
                    who, sending, peer, size = map(int, fields[2:6])
                    edge = key + (peer,)
                    require((who, sending) == (rank, tx) and 0 <= peer < 16 and edge not in slices
                            and size > 0 and re.fullmatch("[0-9a-f]{64}", fields[6]), line)
                    slices[edge] = size, fields[6]
                    continue
                require(key not in events and int(fields[2]) == tx, line)
                if native:
                    require(fields[0] == "[fe-native]" and len(fields) == 9
                            and list(map(int, fields[3:6])) == [
                                1 if seq % 2 else 2, 3 if algo == "gtc3" else 1, int(seq > 2)], line)
                else:
                    require(fields[0] == "[fe-pairs]" and len(fields) == 5 and int(fields[3]) == 16, line)
                events[key] = float(fields[-1])
                require(events[key] > 0, line)
    require((len(events), len(slices)) == (128, 2048), f"Incomplete {algo} logs")
    summary = []
    for seq in range(1, 5):
        src, dst = ("nn", "da") if seq % 2 else ("da", "nn")
        total = 0
        digest = hashlib.sha256()
        for i in range(16):
            for j in range(16):
                edge = slices[src, i, seq, j]
                require(edge == slices[dst, j, seq, i], f"Mismatch {algo} seq={seq} {src}{i}->{dst}{j}")
                total += edge[0]
                digest.update(f"{edge[0]}:{edge[1]}".encode())
        require(total == 16*69*128*256*4, f"Wrong field size {total}")
        summary.append(dict(seq=seq, direction=f"{src}->{dst}", bytes=total, digest=digest.hexdigest(),
                            send_max=max(events[src, i, seq] for i in range(16)),
                            recv_max=max(events[dst, i, seq] for i in range(16))))
    return summary

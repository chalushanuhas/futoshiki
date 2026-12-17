import os
import sys

# Futoshiki solver.  Each cell keeps a bitmask of its possible values
# (bit v-1 for value v).  Propagation is queue-driven: a cell whose
# mask shrank removes its value from its row and column when it is a
# singleton, and pushes inequality bounds to its neighbours (a < b
# trims b to values above a's smallest and the other side
# symmetrically), which is full arc consistency for "<".  The queue
# carries duplicates rather than paying for a membership array;
# reprocessing a cell is harmless because every push is idempotent
# at the cell's current mask, and appends happen only on a shrink.
#
# On top of that, hidden singles are enforced: in any row or column a
# value that fits in only one cell is placed there.  Only rows and
# columns touched since the last scan are rescanned (a dirty-unit
# bitmask is threaded through propagation), and the scan itself is
# bitwise: folding a unit's masks through once/twice accumulators
# leaves exactly the values occurring in one cell.  This cuts the
# search tree by an order of magnitude on minimal-clue puzzles
# compared with singleton elimination alone.
#
# At a fixed point the search branches on the cell with the fewest
# values left (ties broken by inequality degree), copying the mask
# list.  Near the root, values are tried least-constraining first
# (fewest row/column peers still allowing the value); deeper down
# plain ascending order is cheaper and just as good.

POP = [bin(i).count("1") for i in range(256)]
# GT[k]: bits of values > k; LT[k]: bits of values < k (k in 1..8).
GT = [0] + [0xFF << k & 0xFF for k in range(1, 9)]
LT = [0] + [(1 << (k - 1)) - 1 for k in range(1, 9)]
# GTMIN[m]: bits above m's smallest value; LTMAX[m]: bits below m's
# largest, so an inequality push is one table lookup by the mask.
GTMIN = [0] + [GT[(i & -i).bit_length()] for i in range(1, 256)]
LTMAX = [0] + [LT[i.bit_length()] for i in range(1, 256)]
# Solved masks are powers of two; this maps each to its digit byte.
MASK_DIGIT = bytes.maketrans(bytes([1, 2, 4, 8, 16, 32, 64, 128]),
                             b"12345678")

_tables = {}


def tables_for(n):
    tab = _tables.get(n)
    if tab is None:
        peers = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + j for j in range(n) if j != c]
                ps += [i * n + c for i in range(n) if i != r]
                peers.append(tuple(ps))
        # Dirty-unit bits: bit r for row r, bit 8+c for column c.
        units = [None] * 16
        for r in range(n):
            units[r] = tuple(r * n + c for c in range(n))
        for c in range(n):
            units[8 + c] = tuple(r * n + c for r in range(n))
        dbit = tuple((1 << (i // n)) | (1 << (8 + i % n)) for i in range(n * n))
        # Output template: digits sit at even byte indices, spaces
        # and newlines at odd ones, so one strided slice assignment
        # fills in every digit of a solved grid.
        template = (b"1 " * (n - 1) + b"1\n") * n
        tab = (peers, units, dbit, template)
        _tables[n] = tab
    return tab


def solve_puzzle(n, givens, ineqs):
    m_cells = n * n
    full = (1 << n) - 1
    peers, units, dbit, _ = tables_for(n)
    less = [[] for _ in range(m_cells)]     # less[a]: cells b with a < b
    greater = [[] for _ in range(m_cells)]  # greater[a]: cells c with c < a
    degree = [0] * m_cells
    for a, b in ineqs:
        less[a].append(b)
        greater[b].append(a)
        degree[a] += 1
        degree[b] += 1
    masks0 = [1 << (g - 1) if g else full for g in givens]

    def propagate(masks, queue, dirty):
        # Returns the updated dirty-unit mask, or -1 on contradiction.
        while queue:
            a = queue.pop()
            ma = masks[a]
            if not ma:
                return -1
            if ma & (ma - 1) == 0:
                for p in peers[a]:
                    mp = masks[p]
                    if mp & ma:
                        mp ^= ma
                        if not mp:
                            return -1
                        masks[p] = mp
                        dirty |= dbit[p]
                        queue.append(p)
            if less[a]:
                keep = GTMIN[ma]
                for b in less[a]:
                    nb = masks[b] & keep
                    if nb != masks[b]:
                        if not nb:
                            return -1
                        masks[b] = nb
                        dirty |= dbit[b]
                        queue.append(b)
            if greater[a]:
                keep = LTMAX[ma]
                for c in greater[a]:
                    nc = masks[c] & keep
                    if nc != masks[c]:
                        if not nc:
                            return -1
                        masks[c] = nc
                        dirty |= dbit[c]
                        queue.append(c)
        return dirty

    def strengthen(masks, dirty):
        # Hidden singles in dirty units, to a fixed point.
        while dirty:
            assigns = []
            d = dirty
            while d:
                bit = d & -d
                d ^= bit
                unit = units[bit.bit_length() - 1]
                once = 0
                twice = 0
                placed = 0
                for cell in unit:
                    m = masks[cell]
                    twice |= once & m
                    once |= m
                    if m & (m - 1) == 0:
                        placed |= m
                if once != full:
                    return False
                todo = once & ~twice & ~placed
                while todo:
                    b = todo & -todo
                    todo ^= b
                    for cell in unit:
                        if masks[cell] & b:
                            assigns.append((cell, b))
                            break
            if not assigns:
                return True
            queue = []
            dirty = 0
            for cell, b in assigns:
                nm = masks[cell] & b
                if not nm:
                    return False
                if nm != masks[cell]:
                    masks[cell] = nm
                    queue.append(cell)
                    dirty |= dbit[cell]
            if not queue:
                return True
            dirty = propagate(masks, queue, dirty)
            if dirty < 0:
                return False
        return True

    def search(masks, dirty, depth):
        if not strengthen(masks, dirty):
            return None
        best = -1
        best_cnt = 9
        best_deg = -1
        for i, mi in enumerate(masks):
            cnt = POP[mi]
            if cnt > 1 and (cnt < best_cnt
                            or (cnt == best_cnt and degree[i] > best_deg)):
                best = i
                best_cnt = cnt
                best_deg = degree[i]
                if cnt == 2 and best_deg >= 3:
                    break
        if best < 0:
            return masks
        bits = []
        rest = masks[best]
        while rest:
            bit = rest & -rest
            rest ^= bit
            bits.append(bit)
        if depth <= 3 and len(bits) > 1:
            peer_masks = [masks[p] for p in peers[best]]
            bits.sort(key=lambda bit: sum(1 for pm in peer_masks if pm & bit))
        for bit in bits:
            child = masks[:]
            child[best] = bit
            d = propagate(child, [best], dbit[best])
            if d >= 0:
                solved = search(child, d, depth + 1)
                if solved is not None:
                    return solved
        return None

    queue = [i for i in range(m_cells) if givens[i] or degree[i]]
    dirty = propagate(masks0, queue, ((1 << n) - 1) | (((1 << n) - 1) << 8))
    if dirty < 0:
        return masks0
    return search(masks0, dirty, 0)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    if names:
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    if not data:
        return
    nums = list(map(int, data.split()))
    templates = []
    digits = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        k = nums[i + 1]
        i += 2
        givens = nums[i:i + n * n]
        i += n * n
        quad = iter(nums[i:i + 4 * k])
        ineqs = [(r1 * n + c1, r2 * n + c2)
                 for r1, c1, r2, c2 in zip(quad, quad, quad, quad)]
        i += 4 * k
        masks = solve_puzzle(n, givens, ineqs)
        templates.append(tables_for(n)[3])
        digits.append(bytes(masks).translate(MASK_DIGIT))
    out = bytearray(b"".join(templates))
    out[0::2] = b"".join(digits)
    if names:
        os.makedirs(out_dir, exist_ok=True)
        name = names[0][:-3] + ".out" if names[0].endswith(".in") else names[0] + ".out"
        with open(os.path.join(out_dir, name), "wb") as fh:
            fh.write(out)
    else:
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()

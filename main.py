import os


_TABLE_CACHE = {}
_T1 = bytes.maketrans(b".", b"0")
_T0 = bytes.maketrans(b"01.", b"100")


def _get_table(n):
    tbl = _TABLE_CACHE.get(n)
    if tbl is not None:
        return tbl

    half = n >> 1
    sz = (half + 1) * 4
    cnts = [0] * sz
    omss = [None] * sz
    # Complement symmetry: fix bit 0 = 0 (first half of lines), then mirror for bit 0 = 1.
    cnts[0] = 1
    omss[0] = [0, 0]  # 00 -> ones=0, last2=0
    cnts[6] = 1
    omss[6] = [0, 1]  # 01 -> ones=1, last2=2

    for pos in range(2, n):
        rem_after = n - 1 - pos
        ncnts = [0] * sz
        nomss = [None] * sz
        min_ones = half - rem_after - 1
        if min_ones < 0:
            min_ones = 0
        max_ones = pos if pos < half else half
        for ones in range(min_ones, max_ones + 1):
            base = ones << 2
            zeros_cur = pos - ones
            can0 = (zeros_cur < half) and (ones + rem_after >= half)
            can1 = (ones < half) and (zeros_cur + rem_after >= half)
            for last2 in range(4):
                c = cnts[base | last2]
                if not c:
                    continue
                oms = omss[base | last2]
                if can0 and last2 != 0:
                    nk = base | (last2 >> 1)
                    pc = ncnts[nk]
                    if not pc:
                        ncnts[nk] = c
                        nomss[nk] = oms + [0]
                    else:
                        poms = nomss[nk]
                        for k in range(pos):
                            poms[k] |= oms[k] << pc
                        ncnts[nk] = pc + c
                if can1 and last2 != 3:
                    nk = ((ones + 1) << 2) | (last2 >> 1) | 2
                    all1 = (1 << c) - 1
                    pc = ncnts[nk]
                    if not pc:
                        ncnts[nk] = c
                        nomss[nk] = oms + [all1]
                    else:
                        poms = nomss[nk]
                        for k in range(pos):
                            poms[k] |= oms[k] << pc
                        poms[pos] |= all1 << pc
                        ncnts[nk] = pc + c
        cnts = ncnts
        omss = nomss

    tot = 0
    om = None
    base = half << 2
    for last2 in range(4):
        c = cnts[base | last2]
        if not c:
            continue
        oms = omss[base | last2]
        if om is None:
            om = oms
            tot = c
        else:
            for k in range(n):
                om[k] |= oms[k] << tot
            tot += c

    half_full = (1 << tot) - 1
    om = [x | ((half_full ^ x) << tot) for x in om]
    m = tot << 1
    full = (1 << m) - 1
    zm = [full ^ x for x in om]

    chunks = None
    if n == 6 or n == 8:
        mask = (1 << n) - 1
        vals = [0] * m
        for c in range(n):
            bit_c = 1 << c
            rem = om[c]
            while rem:
                b = rem & -rem
                rem ^= b
                vals[b.bit_length() - 1] |= bit_c
        packed = [(v << n) | (mask ^ v) for v in vals]
        ch_list = []
        for off in range(0, m, 7):
            sz_c = 7 if m - off >= 7 else (m - off)
            t = [0] * (1 << sz_c)
            for k in range(sz_c):
                pk = packed[off + k]
                st = 1 << k
                for j in range(st):
                    t[j | st] = t[j] | pk
            ch_list.append(tuple(t))
        chunks = tuple(ch_list)

    tbl = (full, tuple(om), tuple(zm), chunks)
    _TABLE_CACHE[n] = tbl
    return tbl


def _fast_prepass(n, mask, half, r1, r0, c1, c0):
    dr = 0
    for r in range(n):
        if (r1[r] | r0[r]) != mask:
            dr |= 1 << r
    dc = 0
    for c in range(n):
        if (c1[c] | c0[c]) != mask:
            dc |= 1 << c
    while dr or dc:
        while dr:
            rb = dr & -dr
            dr ^= rb
            r = rb.bit_length() - 1
            o = r1[r]
            z = r0[r]
            e = mask ^ o ^ z
            if not e:
                continue
            f0 = (((o << 1) & (o << 2)) | ((o >> 1) & (o >> 2)) | ((o << 1) & (o >> 1))) & e
            f1 = (((z << 1) & (z << 2)) | ((z >> 1) & (z >> 2)) | ((z << 1) & (z >> 1))) & e
            if o.bit_count() == half:
                f0 |= e
            elif z.bit_count() == half:
                f1 |= e
            if f1:
                r1[r] = o | f1
                rem = f1
                while rem:
                    b = rem & -rem
                    rem ^= b
                    c1[b.bit_length() - 1] |= rb
                    dc |= b
            if f0:
                r0[r] = z | f0
                rem = f0
                while rem:
                    b = rem & -rem
                    rem ^= b
                    c0[b.bit_length() - 1] |= rb
                    dc |= b
            if (f1 or f0) and (mask ^ r1[r] ^ r0[r]):
                dr |= rb
        while dc:
            cb = dc & -dc
            dc ^= cb
            c = cb.bit_length() - 1
            o = c1[c]
            z = c0[c]
            e = mask ^ o ^ z
            if not e:
                continue
            f0 = (((o << 1) & (o << 2)) | ((o >> 1) & (o >> 2)) | ((o << 1) & (o >> 1))) & e
            f1 = (((z << 1) & (z << 2)) | ((z >> 1) & (z >> 2)) | ((z << 1) & (z >> 1))) & e
            if o.bit_count() == half:
                f0 |= e
            elif z.bit_count() == half:
                f1 |= e
            if f1:
                c1[c] = o | f1
                rem = f1
                while rem:
                    b = rem & -rem
                    rem ^= b
                    r1[b.bit_length() - 1] |= cb
                    dr |= b
            if f0:
                c0[c] = z | f0
                rem = f0
                while rem:
                    b = rem & -rem
                    rem ^= b
                    r0[b.bit_length() - 1] |= cb
                    dr |= b
            if (f1 or f0) and (mask ^ c1[c] ^ c0[c]):
                dc |= cb

    for r in range(n):
        if (r1[r] | r0[r]) != mask:
            return False
    return len(set(r1)) == n and len(set(c1)) == n


def _propagate_small(n, mask, om, zm, chunks, r1, r0, c1, c0, rdom, cdom, wr, wc, done_r, done_c, ur, uc, dr, dc):
    is6 = n == 6
    ch0 = chunks[0]
    ch1 = chunks[1]
    if not is6:
        ch2 = chunks[2]
        ch3 = chunks[3]
        ch4 = chunks[4]
    while dr or dc:
        while dr:
            rb = dr & -dr
            dr ^= rb
            r = rb.bit_length() - 1
            d = rdom[r]
            if not d:
                wr[r] += 1
                return None
            o = r1[r]
            z = r0[r]
            empty = mask ^ o ^ z
            if empty:
                if is6:
                    u = ch0[d & 127] | ch1[d >> 7]
                else:
                    u = ch0[d & 127] | ch1[(d >> 7) & 127] | ch2[(d >> 14) & 127] | ch3[(d >> 21) & 127] | ch4[d >> 28]
                f0 = (~(u >> n)) & empty
                f1 = (~u) & empty
                if f1:
                    o |= f1
                    r1[r] = o
                    om_r = om[r]
                    rem = f1
                    while rem:
                        b = rem & -rem
                        rem ^= b
                        c = b.bit_length() - 1
                        c1[c] |= rb
                        nd = cdom[c] & om_r
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return None
                        if nd != cdom[c]:
                            cdom[c] = nd
                            dc |= b
                if f0:
                    z |= f0
                    r0[r] = z
                    zm_r = zm[r]
                    rem = f0
                    while rem:
                        b = rem & -rem
                        rem ^= b
                        c = b.bit_length() - 1
                        c0[c] |= rb
                        nd = cdom[c] & zm_r
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return None
                        if nd != cdom[c]:
                            cdom[c] = nd
                            dc |= b
                empty = mask ^ o ^ z
            if not empty and (ur & rb):
                ur ^= rb
                if done_r & d:
                    wr[r] += 1
                    return None
                done_r |= d
                rem2 = ur
                while rem2:
                    rb2 = rem2 & -rem2
                    rem2 ^= rb2
                    r2 = rb2.bit_length() - 1
                    if rdom[r2] & d:
                        nd = rdom[r2] ^ d
                        if not nd:
                            wr[r] += 1
                            wr[r2] += 1
                            return None
                        rdom[r2] = nd
                        dr |= rb2
        while dc:
            cb = dc & -dc
            dc ^= cb
            c = cb.bit_length() - 1
            d = cdom[c]
            if not d:
                wc[c] += 1
                return None
            o = c1[c]
            z = c0[c]
            empty = mask ^ o ^ z
            if empty:
                if is6:
                    u = ch0[d & 127] | ch1[d >> 7]
                else:
                    u = ch0[d & 127] | ch1[(d >> 7) & 127] | ch2[(d >> 14) & 127] | ch3[(d >> 21) & 127] | ch4[d >> 28]
                f0 = (~(u >> n)) & empty
                f1 = (~u) & empty
                if f1:
                    o |= f1
                    c1[c] = o
                    om_c = om[c]
                    rem = f1
                    while rem:
                        b = rem & -rem
                        rem ^= b
                        r = b.bit_length() - 1
                        r1[r] |= cb
                        nd = rdom[r] & om_c
                        if not nd:
                            wc[c] += 1
                            wr[r] += 1
                            return None
                        if nd != rdom[r]:
                            rdom[r] = nd
                            dr |= b
                if f0:
                    z |= f0
                    c0[c] = z
                    zm_c = zm[c]
                    rem = f0
                    while rem:
                        b = rem & -rem
                        rem ^= b
                        r = b.bit_length() - 1
                        r0[r] |= cb
                        nd = rdom[r] & zm_c
                        if not nd:
                            wc[c] += 1
                            wr[r] += 1
                            return None
                        if nd != rdom[r]:
                            rdom[r] = nd
                            dr |= b
                empty = mask ^ o ^ z
            if not empty and (uc & cb):
                uc ^= cb
                if done_c & d:
                    wc[c] += 1
                    return None
                done_c |= d
                rem2 = uc
                while rem2:
                    cb2 = rem2 & -rem2
                    rem2 ^= cb2
                    c2 = cb2.bit_length() - 1
                    if cdom[c2] & d:
                        nd = cdom[c2] ^ d
                        if not nd:
                            wc[c] += 1
                            wc[c2] += 1
                            return None
                        cdom[c2] = nd
                        dc |= cb2
    return done_r, done_c, ur, uc


def _propagate_general(mask, om, zm, r1, r0, c1, c0, rdom, cdom, wr, wc, done_r, done_c, ur, uc, dr, dc):
    while dr or dc:
        while dr:
            rb = dr & -dr
            dr ^= rb
            r = rb.bit_length() - 1
            d = rdom[r]
            if not d:
                wr[r] += 1
                return None
            o = r1[r]
            z = r0[r]
            empty = mask ^ o ^ z
            if empty:
                om_r = om[r]
                zm_r = zm[r]
                rem = empty
                while rem:
                    b = rem & -rem
                    rem ^= b
                    c = b.bit_length() - 1
                    if not (d & zm[c]):
                        o |= b
                        c1[c] |= rb
                        nd = cdom[c] & om_r
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return None
                        if nd != cdom[c]:
                            cdom[c] = nd
                            dc |= b
                    elif not (d & om[c]):
                        z |= b
                        c0[c] |= rb
                        nd = cdom[c] & zm_r
                        if not nd:
                            wr[r] += 1
                            wc[c] += 1
                            return None
                        if nd != cdom[c]:
                            cdom[c] = nd
                            dc |= b
                r1[r] = o
                r0[r] = z
                empty = mask ^ o ^ z
            if not empty and (ur & rb):
                ur ^= rb
                if done_r & d:
                    wr[r] += 1
                    return None
                done_r |= d
                rem2 = ur
                while rem2:
                    rb2 = rem2 & -rem2
                    rem2 ^= rb2
                    r2 = rb2.bit_length() - 1
                    if rdom[r2] & d:
                        nd = rdom[r2] ^ d
                        if not nd:
                            wr[r] += 1
                            wr[r2] += 1
                            return None
                        rdom[r2] = nd
                        dr |= rb2
        while dc:
            cb = dc & -dc
            dc ^= cb
            c = cb.bit_length() - 1
            d = cdom[c]
            if not d:
                wc[c] += 1
                return None
            o = c1[c]
            z = c0[c]
            empty = mask ^ o ^ z
            if empty:
                om_c = om[c]
                zm_c = zm[c]
                rem = empty
                while rem:
                    b = rem & -rem
                    rem ^= b
                    r = b.bit_length() - 1
                    if not (d & zm[r]):
                        o |= b
                        r1[r] |= cb
                        nd = rdom[r] & om_c
                        if not nd:
                            wc[c] += 1
                            wr[r] += 1
                            return None
                        if nd != rdom[r]:
                            rdom[r] = nd
                            dr |= b
                    elif not (d & om[r]):
                        z |= b
                        r0[r] |= cb
                        nd = rdom[r] & zm_c
                        if not nd:
                            wc[c] += 1
                            wr[r] += 1
                            return None
                        if nd != rdom[r]:
                            rdom[r] = nd
                            dr |= b
                c1[c] = o
                c0[c] = z
                empty = mask ^ o ^ z
            if not empty and (uc & cb):
                uc ^= cb
                if done_c & d:
                    wc[c] += 1
                    return None
                done_c |= d
                rem2 = uc
                while rem2:
                    cb2 = rem2 & -rem2
                    rem2 ^= cb2
                    c2 = cb2.bit_length() - 1
                    if cdom[c2] & d:
                        nd = cdom[c2] ^ d
                        if not nd:
                            wc[c] += 1
                            wc[c2] += 1
                            return None
                        cdom[c2] = nd
                        dc |= cb2
    return done_r, done_c, ur, uc


def _search(n, mask, om, zm, chunks, r1, r0, c1, c0, rdom, cdom, wr, wc, done_r, done_c, ur, uc, dr, dc):
    if chunks is not None:
        res = _propagate_small(n, mask, om, zm, chunks, r1, r0, c1, c0, rdom, cdom, wr, wc, done_r, done_c, ur, uc, dr, dc)
    else:
        res = _propagate_general(mask, om, zm, r1, r0, c1, c0, rdom, cdom, wr, wc, done_r, done_c, ur, uc, dr, dc)
    if res is None:
        return None
    done_r, done_c, ur, uc = res
    if not ur:
        if uc:
            rem = uc
            while rem:
                cb = rem & -rem
                rem ^= cb
                d = cdom[cb.bit_length() - 1]
                if not d or (done_c & d):
                    return None
                done_c |= d
        return r1

    rc_cnt = [0] * n
    cc_cnt = [0] * n
    r_sc = [0.0] * n
    c_sc = [0.0] * n
    rem = ur
    while rem:
        rb = rem & -rem
        rem ^= rb
        r = rb.bit_length() - 1
        cnt = rdom[r].bit_count()
        rc_cnt[r] = cnt
        r_sc[r] = cnt / ((mask ^ r1[r] ^ r0[r]).bit_count() * wr[r])
    rem = uc
    while rem:
        cb = rem & -rem
        rem ^= cb
        c = cb.bit_length() - 1
        cnt = cdom[c].bit_count()
        cc_cnt[c] = cnt
        c_sc[c] = cnt / ((mask ^ c1[c] ^ c0[c]).bit_count() * wc[c])

    best_sc = 1e18
    best_r = -1
    best_c = -1
    rem_r = ur
    while rem_r:
        rb = rem_r & -rem_r
        rem_r ^= rb
        r = rb.bit_length() - 1
        rv = r_sc[r]
        rem = mask ^ r1[r] ^ r0[r]
        while rem:
            b = rem & -rem
            rem ^= b
            c = b.bit_length() - 1
            sc = rv + c_sc[c]
            if sc < best_sc:
                best_sc = sc
                best_r = r
                best_c = c

    r = best_r
    c = best_c
    rcr = rc_cnt[r]
    ccc = cc_cnt[c]
    if rcr == 2:
        r1c = r0c = 1
    else:
        r1c = (rdom[r] & om[c]).bit_count()
        r0c = rcr - r1c
    if ccc == 2:
        c1c = c0c = 1
    else:
        c1c = (cdom[c] & om[r]).bit_count()
        c0c = ccc - c1c
    first_v = 0 if r1c * c1c >= r0c * c0c else 1

    rb = 1 << r
    cb = 1 << c
    for att in (0, 1):
        v = first_v if att == 0 else (1 - first_v)
        if att == 0:
            nr1 = r1.copy()
            nr0 = r0.copy()
            nc1 = c1.copy()
            nc0 = c0.copy()
            nrd = rdom.copy()
            ncd = cdom.copy()
        else:
            nr1, nr0, nc1, nc0, nrd, ncd = r1, r0, c1, c0, rdom, cdom
        if v == 1:
            nr1[r] |= cb
            nc1[c] |= rb
            nrd[r] &= om[c]
            ncd[c] &= om[r]
        else:
            nr0[r] |= cb
            nc0[c] |= rb
            nrd[r] &= zm[c]
            ncd[c] &= zm[r]
        if nrd[r] and ncd[c]:
            ans = _search(n, mask, om, zm, chunks, nr1, nr0, nc1, nc0, nrd, ncd, wr, wc, done_r, done_c, ur, uc, rb, cb)
            if ans is not None:
                return ans
    return None


def solve_puzzle(n, grid_lines):
    empty_cnt = 0
    for line in grid_lines:
        empty_cnt += line.count(46)
    if empty_cnt == 0:
        return [line.decode("ascii") for line in grid_lines]

    mask = (1 << n) - 1
    half = n >> 1
    r1 = [0] * n
    r0 = [0] * n
    c1 = [0] * n
    c0 = [0] * n

    if n >= 14 and empty_cnt * 8 <= n * n * 5:
        for r, line in enumerate(grid_lines):
            ro = int(line.translate(_T1), 2)
            rz = int(line.translate(_T0), 2)
            r1[r] = ro
            r0[r] = rz
            rb = 1 << r
            rem = ro
            while rem:
                b = rem & -rem
                rem ^= b
                c1[b.bit_length() - 1] |= rb
            rem = rz
            while rem:
                b = rem & -rem
                rem ^= b
                c0[b.bit_length() - 1] |= rb
        if _fast_prepass(n, mask, half, r1, r0, c1, c0):
            return [f"{row:0{n}b}" for row in r1]
        full, om, zm, chunks = _get_table(n)
        rdom = [full] * n
        cdom = [full] * n
        init_dr = 0
        for r in range(n):
            d = full
            ro = r1[r]
            rz = r0[r]
            rem = ro
            while rem:
                b = rem & -rem
                rem ^= b
                d &= om[b.bit_length() - 1]
            rem = rz
            while rem:
                b = rem & -rem
                rem ^= b
                d &= zm[b.bit_length() - 1]
            rdom[r] = d
            if (ro | rz) & ((ro | rz) - 1):
                init_dr |= 1 << r
        init_dc = 0
        for c in range(n):
            d = full
            co = c1[c]
            cz = c0[c]
            rem = co
            while rem:
                b = rem & -rem
                rem ^= b
                d &= om[b.bit_length() - 1]
            rem = cz
            while rem:
                b = rem & -rem
                rem ^= b
                d &= zm[b.bit_length() - 1]
            cdom[c] = d
            if (co | cz) & ((co | cz) - 1):
                init_dc |= 1 << c
    else:
        full, om, zm, chunks = _get_table(n)
        rdom = [full] * n
        cdom = [full] * n
        init_dr = 0
        for r, line in enumerate(grid_lines):
            ro = int(line.translate(_T1), 2)
            rz = int(line.translate(_T0), 2)
            r1[r] = ro
            r0[r] = rz
            rb = 1 << r
            d = full
            if ro:
                om_r = om[r]
                rem = ro
                while rem:
                    b = rem & -rem
                    rem ^= b
                    c = b.bit_length() - 1
                    d &= om[c]
                    c1[c] |= rb
                    cdom[c] &= om_r
            if rz:
                zm_r = zm[r]
                rem = rz
                while rem:
                    b = rem & -rem
                    rem ^= b
                    c = b.bit_length() - 1
                    d &= zm[c]
                    c0[c] |= rb
                    cdom[c] &= zm_r
            rdom[r] = d
            if (ro | rz) & ((ro | rz) - 1):
                init_dr |= rb
        init_dc = 0
        for c in range(n):
            k = c1[c] | c0[c]
            if k & (k - 1):
                init_dc |= 1 << c

    wr = [1] * n
    wc = [1] * n
    ans = _search(n, mask, om, zm, chunks, r1, r0, c1, c0, rdom, cdom, wr, wc, 0, 0, mask, mask, init_dr, init_dc)
    return [f"{row:0{n}b}" for row in ans]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if not files:
        return
    in_name = files[0]
    in_path = os.path.join(in_dir, in_name)
    out_path = os.path.join(out_dir, in_name[:-3] + ".out")

    with open(in_path, "rb") as f:
        lines = f.read().splitlines()

    out_lines = []
    idx = 0
    total = len(lines)
    while idx < total:
        line = lines[idx].strip()
        idx += 1
        if not line:
            continue
        n = int(line)
        grid = lines[idx : idx + n]
        idx += n
        out_lines.extend(solve_puzzle(n, grid))

    with open(out_path, "wb") as f:
        f.write(("\n".join(out_lines) + "\n").encode("ascii"))


if __name__ == "__main__":
    main()

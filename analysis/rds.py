"""Minimal reader for R .rds files (XDR, version 2/3) sufficient for lists,
data frames and atomic vectors written by saveRDS()."""
import gzip, struct
import numpy as np

NA_INT = -2147483648


class Reader:
    def __init__(self, data):
        self.b = data; self.i = 0; self.refs = []

    def int(self):
        v = struct.unpack(">i", self.b[self.i:self.i + 4])[0]; self.i += 4; return v

    def dbl(self, n):
        v = np.frombuffer(self.b, dtype=">f8", count=n, offset=self.i).astype(float); self.i += 8 * n; return v

    def ints(self, n):
        v = np.frombuffer(self.b, dtype=">i4", count=n, offset=self.i).astype(np.int64); self.i += 4 * n; return v

    def header(self):
        assert self.b[:2] == b"X\n", "only XDR format supported"
        self.i = 2
        ver = self.int(); self.int(); self.int()
        if ver == 3:
            n = self.int(); self.i += n

    def item(self):
        flags = self.int()
        t = flags & 0xFF
        has_attr = bool(flags & (1 << 9)); has_tag = bool(flags & (1 << 10))
        if t == 254: return None                      # NILVALUE
        if t in (242, 251, 252, 253): return None     # empty env / missing / base
        if t == 255:                                  # REFSXP
            idx = flags >> 8
            if idx == 0: idx = self.int()
            return self.refs[idx - 1]
        if t == 1:                                    # SYMSXP
            s = self.item(); self.refs.append(s); return s
        if t == 9:                                    # CHARSXP
            n = self.int()
            if n == -1: return None
            s = self.b[self.i:self.i + n].decode("utf-8", "replace"); self.i += n; return s
        if t in (2, 6):                               # LISTSXP / LANGSXP (pairlist)
            out = {}
            while True:
                attr = self.item() if has_attr else None
                tag = self.item() if has_tag else None
                val = self.item()
                out[tag if tag is not None else len(out)] = val
                nf = self.int(); t2 = nf & 0xFF
                if t2 == 254: break
                has_attr = bool(nf & (1 << 9)); has_tag = bool(nf & (1 << 10))
            return out
        if t in (10, 13, 14, 16, 19, 15):
            n = self.int()
            if t == 10:
                v = self.ints(n); v = np.where(v == NA_INT, np.nan, v).astype(float); val = v
            elif t == 13:
                v = self.ints(n); val = np.where(v == NA_INT, np.nan, v)
            elif t == 14: val = self.dbl(n)
            elif t == 15: val = self.dbl(2 * n)
            elif t == 16: val = [self.item() for _ in range(n)]
            else: val = [self.item() for _ in range(n)]
            attrs = self.item() if has_attr else {}
            return wrap(t, val, attrs or {})
        if t == 4:                                    # ENVSXP (skip contents)
            self.int(); self.refs.append(None)
            for _ in range(4): self.item()
            return None
        raise ValueError(f"unsupported SEXP type {t} at {self.i}")


def wrap(t, val, attrs):
    names = attrs.get("names"); cls = attrs.get("class")
    if t == 19:
        if cls is not None and "data.frame" in (cls if isinstance(cls, list) else [cls]):
            import pandas as pd
            cols = {}
            for k, v in zip(names, val):
                if isinstance(v, dict) and "levels" in v:
                    lv = v["levels"]; cols[k] = [lv[int(x) - 1] if x == x else None for x in v["values"]]
                else:
                    cols[k] = v
            return pd.DataFrame(cols)
        if names is not None: return dict(zip(names, val))
        return val
    if "levels" in attrs:
        return {"levels": attrs["levels"], "values": val}
    if "dim" in attrs and t in (10, 13, 14):
        d = [int(x) for x in attrs["dim"]]
        return np.asarray(val).reshape(d, order="F")
    return val


def read_rds(path):
    with open(path, "rb") as f: raw = f.read()
    if raw[:2] == b"\x1f\x8b": raw = gzip.decompress(raw)
    r = Reader(raw); r.header(); return r.item()

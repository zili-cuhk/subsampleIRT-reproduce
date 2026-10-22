"""Build item metadata for TIMSS 2023 digital dichotomous items from the
official item information and codebook files. Output: one row per item with
the response codes scored 1, scored 0 (incl. omitted), and coded not reached."""
import re, sys, pandas as pd
src = sys.argv[1]
rows = []
for g, pre in [("G4", "ASA"), ("G8", "BSA")]:
    it = pd.read_excel(f"{src}/T23_ItemInformation_{g}.xlsx", sheet_name=f"T23 {g}")
    it.columns = [c.strip() for c in it.columns]; it = it[it["Scaling Status"] == "Yes"]
    xl = pd.ExcelFile(f"{src}/T23_Codebook_{g}.xlsx")
    cb = xl.parse([s for s in xl.sheet_names if s.startswith(pre)][0]).set_index("Variable")
    for _, r in it.iterrows():
        v = r["Item ID"]; c = cb.loc[v]
        vals = [x.strip() for x in str(c["Value Scheme Detailed"]).split(";") if ":" in x]
        miss = [x.strip() for x in str(c["Missing Scheme Detailed: SPSS"]).split(";") if ":" in x]
        one, zero = [], []
        for x in vals:
            code, lab = x.split(":", 1); code = int(code); lab = lab.strip()
            if r["Item Type"] == "MC":
                (one if lab.endswith("*") else zero).append(code)
            elif lab.startswith("Correct"): one.append(code)
            elif lab.startswith("Partially"): one.append(code)   # only matters for 2-point items
            elif lab.startswith("Incorrect"): zero.append(code)
            else: raise ValueError((v, x))
        omit = [int(x.split(":")[0]) for x in miss if "Omitted" in x]
        nr = [int(x.split(":")[0]) for x in miss if "Not reached" in x]
        assert len(omit) == 1 and len(nr) == 1, (v, miss)
        assert not set(one + zero) & set(omit + nr), (v, vals, miss)
        if r["Item Type"] == "MC": assert len(one) == 1 and str(r["Key"]) in "ABCDEF", v
        rows.append(dict(grade=g, item=v, subject=r["Subject"], type=r["Item Type"],
                         max_points=int(r["Maximum Points"]), options=r["Response Options"],
                         key=r["Key"], block=r["Block"], cycle=int(r["Cycle"]),
                         score1=" ".join(map(str, one)), score0=" ".join(map(str, zero)),
                         omit=omit[0], not_reached=nr[0]))
out = pd.DataFrame(rows)
out.to_csv(sys.argv[2], index=False)
print(out.groupby(["grade", "subject", "type", "max_points"]).size().to_string())

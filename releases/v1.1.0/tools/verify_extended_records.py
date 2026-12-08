"""Check integrity, exact interval coverage, named pairs, and saved test outcomes.

This reads completed records. It does not integrate an ODE or run an evolution.
"""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]


def require(test, message):
    if not test:
        raise ValueError(message)


def check_coverage(record, a, b, count):
    rows = sorted((row for row in record["rows"] if row.get("passed", False) and row["zone"] != "thin"),
                  key=lambda row: F(row["A"][0]))
    intervals = [tuple(map(F,row["A"])) for row in rows]
    require(len(intervals)==count and intervals[0][0]==F(a) and intervals[-1][1]==F(b),
            "Incorrect number of slabs or wrong outer interval")
    require(all(hi==lo for (_, hi),(lo, _) in zip(intervals, intervals[1:])),
            "Gap or overlap in accepted slabs")


def main():
    with ZipFile(ROOT/"data"/"extended_evidence.zip") as z:
        def read(name):
            return json.loads(z.read(name))
        manifest = read("RECORD_SHA256.json")
        for member, digest in manifest.items():
            require(sha256(z.read(member)).hexdigest()==digest, "Hash mismatch: "+member)
        cls = "class/results/"
        check_coverage(read(cls+"E3_FULL_RESULT.json"), ".095", ".0982", 328)
        check_coverage(read(cls+"E11_FULL_RESULT.json"), ".0565", ".0605", 100)
        check_coverage(read(cls+"E12_FULL_RESULT.json"), ".0605", ".0755", 375)
        soft1, soft2 = read(cls+"E11_THIN.json"),read(cls+"E12_THIN.json")
        def between_images(triple, maximum):
            x,y,z = [tuple(map(F,row["v_exact"])) for row in triple]
            return y[0] > max(x[1],z[1]) if maximum else y[1] < min(x[0],z[0])
        require(between_images(soft1,True) and between_images(soft2,False), "Extremum point comparison")
        windows = read("pairs/results/AUDIT_X1.json")
        direct = read("pairs/results/AUDIT_X3.json")
        require(len(windows)==6 and len(direct)==12, "Unexpected number of pairs")
        outer = []
        for case,row in windows.items():
            choose=F(row["v"]["exact"])
            win=row["window_certified"]
            require(F(win["Vlo_exact"])<choose<=F(win["Vhi_exact"]) and row["all_gates"],
                    "Fixed action outside certified window: "+case)
            left=direct[case+"_root_left"]
            right=direct[case+"_root_right"]
            require(all(r[k] for r in (left,right) for k in ("D1","D2","D3")),
                    "Direct-root predicates: "+case)
            alo,ahi=map(F,row["Astar_bracket"])
            require(F(left["A_exact"][1])<alo<=ahi<F(right["A_exact"][0]), "Fold order: "+case)
            ends=[s for s in read("pairs/results/"+case+".json")["shots"]
                  if s["why"] in ("end_left","end_right")]
            require(len(ends)==2, "Missing endpoint image")
            outer.append((F(row["vstar_enclosure"][0]),min(F(s["upper_v"]["exact"][1]) for s in ends)))
        outer.sort()
        require(all(x[1]<y[0] for x,y in zip(outer,outer[1:])), "Full action windows overlap")
        chain=read("pairs/results/AUDIT_X4.json")
        require(chain["chain_pass"] and chain["passing_prefix"]==10,"Fold continuation")
        e=read("sectors/results/N1/N1_result.json")
        require(len(e["rows"])==80 and min(q["ratio_lo"] for q in e["rows"])>3496.18,
                "Tensor bound")
        odd=read("sectors/results/OS1/OS1_cert_result.json")
        require(len(odd["rows"])==80 and all(q["passed"] for q in odd["rows"]), "Odd count")
        d=read("evolution/stage2/RESULTS.json")
        require(d["completed"]==12 and len(d["gates"])==7 and all(d["gates"].values()),
                "Incomplete evolution record")
        print(f"{len(manifest)} member hashes verified. Launch slabs 328 + 100 + 375; "
              "six disjoint outer action windows, twelve ordered direct-root boxes, ten fold boxes, "
              "80 tensor and odd-count slabs, and all seven recorded evolution gates checked.")


if __name__=="__main__":
    main()

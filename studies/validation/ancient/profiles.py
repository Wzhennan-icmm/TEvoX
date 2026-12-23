"""Reproduce the Dfam 4.0 cross-check. No hit here is a tree character."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path

MANIFEST = Path(__file__).with_name("profiles_models.tsv")
API = ("https://www.dfam.org/api/families?format=hmm&clade=7215&"
       "clade_relatives=both&include_raw=false&limit=20&start={}")
PANEL = "df3198a134692678eb879a362c265c8410da9e63cd5f097da5933ed7e20d3475"
TE = {"LTR", "DNA", "LINE", "RC", "SINE"}
BLOCK = re.compile(r"DNA[._ -]*REP[._ -]*1(?![0-9])|(?:^|[^A-Z0-9])D?INE[._ -]*1(?![0-9])|TART", re.I)
RELAX = ["--F1", "0.3", "--F2", "0.03", "--F3", "0.003"]
ASSEMBLIES = {"Dyak.droYak2", "Dyak.GCA_047112585", "Dyak.GCF_016746365",
              "Dere.droEre1", "Dere.GCA_047116545", "Dere.GCF_003286155"}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, keys, rows):
    with path.open("w") as f:
        w = csv.DictWriter(f, fieldnames=keys.split(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check_models(body, expected):
    chunks = body.split(b"//\n")
    if chunks[-1] or len(chunks) - 1 != len(expected):
        raise ValueError("Incomplete model set")
    for data, row in zip(chunks, expected):
        if hashlib.sha256(data + b"//\n").hexdigest() != row["sha256"]:
            raise ValueError("Dfam profile changed at " + row["accession"])


def models(work, records, download):
    path = work / "models.hmm"
    if not path.exists() and download:
        tmp = work / "models.partial"
        with tmp.open("wb") as out:
            for start in range(0, len(records), 20):
                raw = subprocess.check_output(
                    ["curl", "-fsSL", "--retry", "3", "--max-time", "180", API.format(start)])
                data = json.loads(raw)["body"].encode()
                check_models(data, records[start:start+20])
                out.write(data)
        tmp.replace(path)
    check_models(path.read_bytes(), records)
    return path


def sequences(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != PANEL:
        raise ValueError("Expected the frozen alpha.9 queries.fa panel")
    with path.open() as f:
        return {line[1:].strip(): next(f).strip() for line in f}


def subset(work, panel):
    focus = {}
    with (work / "priority.fa").open("w") as out:
        for name, dna in panel.items():
            if re.match(r"^(SHUFFLE\.)?P\d+\.", name):
                out.write(f">{name}\n{dna}\n")
                if re.match(r"^(SHUFFLE\.)?P(09|10)\.", name):
                    focus.setdefault(dna, name)
    with (work / "both.fa").open("w") as out:
        for dna, name in focus.items():
            rc = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            out.write(f">{name}\n{dna}\n>{name}.rc\n{rc}\n")


def columns(path):
    lines = path.read_text().splitlines()
    if not lines or lines[-1].strip() != "# [ok]":
        raise ValueError("Incomplete HMMER file " + str(path))
    for line in lines:
        if line and not line.startswith("#"):
            yield line.split()


def collect(work, out, panel, model_map, previous):
    hits = []
    for scan in ("full", "priority"):
        for fields in columns(work / (scan + ".tbl")):
            target, _, name, acc, left, right, start, end, _, _, n, strand, e, score, bias = fields[:15]
            if name != model_map[acc]["name"] or len(panel[target]) != int(n):
                raise ValueError("Profile or target mismatch")
            hits.append(dict(scan=scan, target=target, accession=acc, name=name,
                             hmm_start=left, hmm_end=right, start=start, end=end,
                             length=n, strand=strand, e=e, bits=score, bias=bias))
    write(out / "targets.tsv", "target length",
          (dict(target=t, length=len(s)) for t, s in panel.items()))
    write(out / "hits.tsv",
          "scan target accession name hmm_start hmm_end start end length strand e bits bias", hits)
    rows = []
    for f in columns(work / "diag.tbl"):
        if model_map[f[3]]["name"] != f[2]:
            raise ValueError("Model mismatch")
        rows.append(dict(target=f[0], accession=f[3], best_domain_bits=f[8]))
    write(out / "scores.tsv", "target accession best_domain_bits", rows)
    legacy = {r["query"]: int(r["strong_subjects"]) > 0
              for r in read(previous / "queries.tsv")}
    write(out / "controls.tsv", "target label legacy_strong", (
        dict(target=r["query"], label=r["family"], legacy_strong=int(legacy[r["query"]]))
        for r in read(previous / "controls.tsv")))


def passes(h, models_by_id):
    ga = models_by_id[h["accession"]]["ga"]
    span = abs(int(h["start"]) - int(h["end"])) + 1
    return (ga != "-" and float(h["bits"]) >= float(ga) and
            span >= .6 * int(h["length"]) and
            float(h["e"]) * len(models_by_id) * 2 <= .05)


def overlap(group):
    left = max(int(h["hmm_start"]) for h in group)
    right = min(int(h["hmm_end"]) for h in group)
    shortest = min(int(h["hmm_end"]) - int(h["hmm_start"]) + 1 for h in group)
    return 2 * (right - left + 1) >= shortest


def controls(source, out, strict):
    """Exact name matching is a conservative diagnostic, not a truth set."""
    names = defaultdict(set)
    for h in strict:
        if h["scan"] == "full":
            names[h["target"]].add(h["name"].upper())
    labels, legacy = {}, set()
    for row in read(source / "controls.tsv"):
        labels[row["target"]] = row["label"].upper()
        if row["legacy_strong"] == "1":
            legacy.add(row["target"])
    rows = []
    for group in ("DNAREP1_DM", "TART_DV", "OTHER"):
        targets = {q for q in labels if q.startswith(group + ".")}
        if len(targets) != 100:
            raise ValueError("Missing controls in " + group)
        exact = {q for q in targets if labels[q] in names[q]}
        any_strict = {q for q in targets if names[q]}
        rows.append(dict(group=group, n=len(targets), legacy_strong=len(targets & legacy),
                         any_strict=len(any_strict), same_label=len(exact),
                         extra_any=len(any_strict - legacy), extra_same_label=len(exact - legacy),
                         legacy_or_same_label=len((targets & legacy) | exact)))
    write(out / "recovery.tsv", "group n legacy_strong any_strict same_label "
          "extra_any extra_same_label legacy_or_same_label", rows)


def summarize(source, out, index):
    targets = read(source / "targets.tsv")
    hits = read(source / "hits.tsv")
    strict = [h for h in hits if passes(h, index)]
    controls(source, out, strict)
    blocked = {a for a, r in index.items() if BLOCK.search(r["name"])}
    blocked.update(h["accession"] for h in strict
                   if h["target"].startswith(("DNAREP1_DM.", "TART_DV.")))
    eligible = [h for h in strict if h["accession"] not in blocked and
                index[h["accession"]]["type"] in TE]
    write(out / "blocked.tsv", "accession name",
          (dict(accession=a, name=index[a]["name"]) for a in sorted(blocked)))
    summary, loci = [], []
    for scan in ("full", "priority"):
        pools, by_locus = defaultdict(set), defaultdict(set)
        for row in targets:
            t = row["target"]
            label = t.split(".")[0]
            if re.fullmatch(r"[PC]\d+", label):
                pools[label[0]].add(t)
                by_locus[label].add(t)
            else:
                pools[label].add(t)
        def in_scan(rows):
            return {h["target"] for h in rows if h["scan"] == scan}
        for group, members in sorted(pools.items()):
            if scan == "priority" and group not in ("P", "SHUFFLE"):
                continue
            summary.append(dict(scan=scan, group=group, n=len(members),
                                reported=len(in_scan(hits) & members),
                                strict=len(in_scan(strict) & members),
                                allowed_TE=len(in_scan(eligible) & members)))
        for label, members in sorted(by_locus.items()):
            if scan == "priority" and not label.startswith("P"):
                continue
            by_model = defaultdict(dict)
            for h in eligible:
                if h["scan"] == scan and h["target"] in members:
                    assembly = h["target"].split(".", 1)[1]
                    best = by_model[h["accession"]].get(assembly)
                    if not best or float(h["bits"]) > float(best["bits"]):
                        by_model[h["accession"]][assembly] = h
            shared = [a for a, group in by_model.items() if
                      set(group) == ASSEMBLIES and overlap(group.values())]
            loci.append(dict(scan=scan, locus=label, n=len(members),
                             reported=len(in_scan(hits) & members),
                             strict=len(in_scan(strict) & members),
                             allowed_TE=len(in_scan(eligible) & members),
                             replicated=",".join(sorted(shared)) or "."))
    write(out / "summary.tsv", "scan group n reported strict allowed_TE", summary)
    write(out / "loci.tsv", "scan locus n reported strict allowed_TE replicated", loci)


def diagnostic(source, out, index):
    """Use scores only. DNA model E-values here are not a confirmation test."""
    scores = defaultdict(dict)
    for row in read(source / "scores.tsv"):
        t = row["target"].split(".rc")[0]
        a, bits = row["accession"], float(row["best_domain_bits"])
        scores[t][a] = max(bits, scores[t].get(a, -float("inf")))
    results = []
    for locus in ("P09", "P10"):
        for group in ("original", "shuffle"):
            pair = ([locus + ".Dyak.droYak2", locus + ".Dere.droEre1"] if group == "original"
                    else ["SHUFFLE." + locus + "." + sp for sp in ("Dyak", "Dere")])
            if any(not scores[t] for t in pair):
                raise ValueError("Missing focal target")
            for t in pair:
                best = max(sorted(scores[t]), key=scores[t].get)
                results.append(dict(locus=locus, group=group, unit=t, accession=best,
                                    name=index[best]["name"], bits=scores[t][best]))
            left, right = [scores[t] for t in pair]
            common = {a: min(left[a], right[a]) for a in left.keys() & right.keys()}
            best = max(sorted(common), key=common.get)
            results.append(dict(locus=locus, group=group, unit="pair_min", accession=best,
                                name=index[best]["name"], bits=common[best]))
    write(out / "diagnostic.tsv", "locus group unit accession name bits", results)


def scan(work, db, queries):
    for arm, targets, filters in [("priority", work / "priority.fa", RELAX),
                                  ("full", queries, [])]:
        subprocess.run(["nhmmer", "--cpu", "0", "-Z", "1", "-E", "0.01", *filters,
                        "--noali", "-o", work / (arm + ".out"), "--tblout",
                        work / (arm + ".tbl"), db, targets], check=True)
    subprocess.run(["hmmsearch", "--cpu", "0", "--max", "-Z", "32", "-E", "32",
                    "--domE", "32", "--domZ", "32", "--noali", "-o", work / "diag.out",
                    "--tblout", work / "diag.tbl", db, work / "both.fa"], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--queries", type=Path, help="alpha.9 queries.fa with queries.tsv and controls.tsv")
    modes.add_argument("--replay", type=Path, help="archived profile tables")
    parser.add_argument("--work", type=Path, help="scratch space for full run")
    parser.add_argument("--download", action="store_true", help="fetch pinned profiles if absent")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = read(MANIFEST)
    index = {r["accession"]: r for r in records}
    if len(index) != 394:
        raise ValueError("Incomplete Dfam manifest")
    args.output.mkdir(parents=True, exist_ok=True)
    if args.queries:
        if not args.work:
            parser.error("--queries requires --work")
        args.work.mkdir(parents=True, exist_ok=True)
        panel = sequences(args.queries)
        subset(args.work, panel)
        db = models(args.work, records, args.download)
        scan(args.work, db, args.queries)
        collect(args.work, args.output, panel, index, args.queries.parent)
    source = args.replay or args.output
    summarize(source, args.output, index)
    diagnostic(source, args.output, index)


if __name__ == "__main__":
    main()

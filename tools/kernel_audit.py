#!/usr/bin/env python3
"""Kernelization audit of src/Writer.jl (step 0b of the GPU plan).

Usage: kernel_audit.py [--profile PROFILE.csv] [--out REPORT.md] [SOURCE]

The script lists every function of the source that is not a computing
kernel and not part of the generator. For each function it gives:
  - the lines and the section of the source,
  - the violations of the skill-stade rules, counted by rule,
  - properties that decide if a function can become a kernel,
  - the share of run time, when a profile file is given,
  - the mark "derivative path", and
  - the group A, B or C, with a proposed kernel name.

The checks work on text. They are heuristics, not a parser. The group
is a first proposal. The user decides the targets of step 6.

The profile file is a CSV with the columns: function,share. The script
tools/kernel_profile.jl makes it.

Groups:
  A  Loops that read and write arrays by index, with few violations.
     Rewrite as a kernel.
  B  A kernel after a change of structure: allocation, push!, sorts or
     many violations. Split into kernels and a thin driver.
  C  Sequential by nature: a while loop, recursion, or a queue or a
     Dict that carries state. Keep on the CPU. Look for batches of
     independent tests inside.
  -  Not a candidate: no loop, or the function writes files or text.
"""
import csv
import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("check_style", os.path.join(HERE, "check_style.py"))
check_style = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check_style)

# The rules of check_style that need a function to be a kernel. The rules for
# the comment header, the final return and the stored Bool are style only.
STRUCT_RULES = [
    ("alloc", r"^allocation|^array comprehension"),
    ("bcast", r"^broadcast"),
    ("call", r"^call to non-whitelisted"),
    ("idx", r"^inline indexing"),
    ("kw", r"^keyword"),
    ("ifelse", r"^ifelse"),
    ("idiv", r"^integer division|^forbidden compound"),
    ("bool", r"^stored comparison|^Bool literal"),
    ("nest", r"^unfused"),
    ("kcall", r"^calls kernel"),
]


def strip_strings_and_comments(line):
    """Remove the comment and the text of the string literals of one line."""
    out = []
    in_str = False
    i = 0
    while i < len(line):
        c = line[i]
        if in_str:
            if c == "\\":
                i += 2
                continue
            if c == '"':
                in_str = False
        elif c == '"':
            in_str = True
        elif c == "#":
            break
        else:
            out.append(c)
        i += 1
    return "".join(out)


def find_functions(lines):
    """Return the top-level functions as dicts with name, first, last and header."""
    out = []
    i = 0
    while i < len(lines):
        m = re.match(r"^(?:@inline\s+)?function\s+([A-Za-z_][A-Za-z0-9_!]*)\s*\(", lines[i])
        if m:
            j = i
            while lines[j].rstrip() != "end":
                j += 1
            h = i
            while h > 0 and lines[h - 1].startswith("#"):
                h -= 1
            out.append({"name": m.group(1), "first": i + 1, "last": j + 1, "head_first": h + 1,
                        "long": True})
            i = j + 1
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_!]*)\s*\(.*\)\s*=[^=]", lines[i])
        if m:
            out.append({"name": m.group(1), "first": i + 1, "last": i + 1, "head_first": i + 1,
                        "long": False})
        i += 1
    return out


def section_of(lines, lineno):
    """Return the banner section and the last divider before a line."""
    section = ""
    divider = ""
    for k in range(lineno - 1, -1, -1):
        l = lines[k]
        if not divider and l.startswith("# ──"):
            divider = l.strip("# ─ ").strip()
        if l.startswith("# =") and k + 2 < len(lines) and lines[k + 2].startswith("# ="):
            section = lines[k + 1].lstrip("# ").strip()
            break
    return section, divider


def classify(info, code_text, body_lines, names):
    """Return the properties of one function."""
    props = {}
    nfor = len(re.findall(r"^\s*for\b", code_text, re.M))
    nwhile = len(re.findall(r"^\s*while\b", code_text, re.M))
    props["for"] = nfor
    props["while"] = nwhile
    props["index"] = len(re.findall(r"[A-Za-z_]\w*\[", code_text))
    props["alloc"] = bool(re.search(r"\b(zeros|ones|similar|collect|fill)\(|\b(Vector|Matrix|Array)\{|\b(Vector|Matrix)\(|\[[^\]\n]*\bfor\b[^\]\n]*\]|\bcopy\(", code_text))
    props["push"] = bool(re.search(r"\b(push!|pop!|append!|resize!|deleteat!|insert!|empty!)\(", code_text))
    props["sort"] = bool(re.search(r"\b(sort|sort!|sortperm|unique|issorted)\(", code_text))
    props["dict"] = bool(re.search(r"\b(Dict|Set|NamedTuple|IdDict)\b|\bhaskey\(|\bget!\(|\bkeys\(|\bvalues\(", code_text))
    props["io"] = bool(re.search(r"\b(println|print|write|open|read|close|h5open|create_group|IOBuffer)\(|\bHDF5\b", code_text))
    props["recursion"] = bool(re.search(r"(?<![\w.])" + re.escape(info["name"]) + r"\(", "\n".join(body_lines[1:]))) if info["long"] else False
    # a scalar that accumulates inside a loop carries a value between iterations
    props["carry"] = bool(re.search(r"^\s*([A-Za-z_]\w*)\s*(?:[+\-*/]=|=\s*(?:max|min)\(\1\b|=\s*\1\s*[+\-*/])", code_text, re.M)) and nfor > 0
    return props


def assign_group(info, props, counts):
    """Return the group of one function. counts holds the violations by rule."""
    name = info["name"]
    # an exact or fast predicate has no loop, but it is a test that a batch of
    # independent tests can run (the plan names the predicates of the Delaunay core)
    if re.match(r"^_(orient|incircle|insphere)", name) and not name.endswith("_exact"):
        return "C"
    if props["for"] + props["while"] == 0:
        return "-"
    if name.startswith(("_write", "_log", "_h5", "_read", "load_", "_print", "_report", "_check_config",
                        "_resolve", "_validate", "_parse", "_stats", "_summary")):
        return "-"
    if props["io"]:
        return "-"
    if props["while"] > 0 or props["recursion"]:
        return "C"
    if props["dict"]:
        return "C" if props["push"] or props["carry"] else "B"
    # calls of kernels are a normal part of a driver, so they do not count
    nstruct = len([k for k in counts if k != "kcall"])
    ncall = counts.get("call", 0)
    if props["alloc"] or props["push"] or props["sort"] or nstruct > 2 or ncall > 3:
        return "B"
    return "A"


def proposed_name(info, group):
    base = info["name"].lstrip("_")
    if group == "A":
        return base + "_kernel"
    if group == "B":
        return base + "_count_kernel, " + base + "_fill_kernel"
    if group == "C":
        return base + "_test_kernel (batch of tests)"
    return ""


def call_graph(funcs, lines):
    names = {f["name"] for f in funcs}
    graph = {}
    for f in funcs:
        text = "\n".join(strip_strings_and_comments(l) for l in lines[f["first"] - 1:f["last"]])
        graph[f["name"]] = {n for n in re.findall(r"(?<![\w.])([A-Za-z_][A-Za-z0-9_!]*)\s*\(", text) if n in names and n != f["name"]}
        # a function name used as a value also counts as a use
        graph[f["name"]] |= {n for n in re.findall(r"(?<![\w.])([A-Za-z_][A-Za-z0-9_!]*)\b(?!\s*\()", text) if n in names and n != f["name"]}
    return graph


def closure(graph, entries):
    seen = set()
    todo = list(entries)
    while todo:
        n = todo.pop()
        if n in seen or n not in graph:
            continue
        seen.add(n)
        todo.extend(graph[n])
    return seen


def load_profile(path):
    shares = {}
    if path:
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                shares[row["function"]] = float(row["share"])
    return shares


def main(argv):
    profile = None
    out = None
    source = os.path.join(HERE, "..", "src", "Writer.jl")
    it = iter(argv)
    for a in it:
        if a == "--profile":
            profile = next(it)
        elif a == "--out":
            out = next(it)
        else:
            source = a
    text = open(source, encoding="utf-8").read()
    lines = text.split("\n")
    funcs = find_functions(lines)
    shares = load_profile(profile)
    graph = call_graph(funcs, lines)
    # the function that the generator adds (writer_*) is not part of the audit
    structured = closure(graph, ["_build_gridsplit", "_build_equilateral", "_build_kuhn"])
    rows = []
    kernels = 0
    for f in funcs:
        name = f["name"]
        if name.startswith("writer_") or name == "writer_file":
            continue
        if name.endswith("_kernel") or name.startswith("root_"):
            kernels += 1
            continue
        if not f["long"]:
            continue
        seg = lines[f["head_first"] - 1:f["last"]]
        body = lines[f["first"] - 1:f["last"]]
        header = [l for l in seg[:f["first"] - f["head_first"]]]
        errs = check_style.check_function(name, header, body)
        counts = {}
        for e in errs:
            for key, pat in STRUCT_RULES:
                if re.match(pat, e):
                    counts[key] = counts.get(key, 0) + 1
                    break
        code = "\n".join(strip_strings_and_comments(l) for l in body)
        props = classify(f, code, body, {g["name"] for g in funcs})
        group = assign_group(f, props, counts)
        section, divider = section_of(lines, f["first"])
        rows.append({
            "name": name, "first": f["first"], "last": f["last"], "n": f["last"] - f["first"] + 1,
            "section": section, "divider": divider, "counts": counts, "props": props, "group": group,
            "share": shares.get(name), "deriv": name in structured, "kernel": proposed_name(f, group),
        })
    # ---- the report
    o = []
    o.append("# Kernelization audit of src/Writer.jl")
    o.append("")
    o.append("Made by `tools/kernel_audit.py`. The group is a first proposal from text checks. The user picks the targets of step 6.")
    o.append("")
    ngroup = {g: [r for r in rows if r["group"] == g] for g in "ABC-"}
    total = sum(r["n"] for r in rows)
    o.append(f"The source has {kernels} computing kernels and {len(rows)} other functions with {total} lines.")
    o.append("")
    o.append("| Group | Functions | Lines | Share of run time (inclusive) |")
    o.append("|---|---|---|---|")
    for g in "ABC-":
        rs = ngroup[g]
        sh = "" if not shares else f"largest: {100.0 * max([r['share'] or 0.0 for r in rs] or [0.0]):.1f} %"
        o.append(f"| {g} | {len(rs)} | {sum(r['n'] for r in rs)} | {sh} |")
    o.append("")
    o.append("Group A: loops that read and write by index. Group B: a kernel after a change of structure. Group C: sequential by nature. `-`: no candidate (no loop, or text and file output).")
    o.append("")
    o.append("Violation codes: alloc = allocation or comprehension, bcast = broadcast, call = call outside the skill-stade list, idx = inline `a[b[i]]`, kw = keyword argument, ifelse, idiv = integer division or compound operator, bool = stored comparison or Bool literal, nest = unfused nest, kcall = call of a kernel.")
    o.append("Properties: F = number of `for` loops, W = number of `while` loops, R = recursion, D = uses Dict, Set or NamedTuple, P = push! or similar, S = sort, K = a scalar carries a value in a loop, IO = text or file output.")
    o.append("`deriv` marks a function on the path from the mesh parameters to the coordinates of a structured mesh.")
    o.append("")
    if shares:
        top = sorted([r for r in rows if r["share"]], key=lambda r: -r["share"])[:15]
        o.append("## The 15 largest shares of run time")
        o.append("")
        o.append("| Function | Share (inclusive) | Group | Proposed kernel |")
        o.append("|---|---|---|---|")
        for r in top:
            o.append(f"| `{r['name']}` | {100.0 * r['share']:.1f} % | {r['group']} | {r['kernel']} |")
        o.append("")
    for g, title in (("A", "Group A: rewrite as a kernel"), ("B", "Group B: split into kernels and a thin driver"),
                     ("C", "Group C: keep on the CPU, look for batches"), ("-", "Not a candidate")):
        rs = sorted(ngroup[g], key=lambda r: (-(r["share"] or 0.0), r["first"]))
        o.append(f"## {title} ({len(rs)})")
        o.append("")
        o.append("| Function | Lines | N | Section | Violations | Properties | Share | deriv | Proposed kernel |")
        o.append("|---|---|---|---|---|---|---|---|---|")
        for r in rs:
            p = r["props"]
            prop = []
            if p["for"]:
                prop.append(f"F{p['for']}")
            if p["while"]:
                prop.append(f"W{p['while']}")
            for key, tag in (("recursion", "R"), ("dict", "D"), ("push", "P"), ("sort", "S"), ("carry", "K"), ("io", "IO")):
                if p[key]:
                    prop.append(tag)
            viol = ", ".join(f"{k} {v}" for k, v in sorted(r["counts"].items())) or "none"
            share = "" if r["share"] is None else f"{100.0 * r['share']:.1f} %"
            sect = r["section"].split(" -- ")[0] + (": " + r["divider"] if r["divider"] else "")
            o.append(f"| `{r['name']}` | {r['first']}-{r['last']} | {r['n']} | {sect} | {viol} | {' '.join(prop)} | {share} | {'yes' if r['deriv'] else ''} | {r['kernel']} |")
        o.append("")
    report = "\n".join(o)
    if out:
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(report + "\n")
        print(f"kernel_audit: {len(rows)} functions, {kernels} kernels, report in {out}")
        for g in "ABC-":
            print(f"  group {g}: {len(ngroup[g])} functions, {sum(r['n'] for r in ngroup[g])} lines")
    else:
        print(report)


if __name__ == "__main__":
    main(sys.argv[1:])
